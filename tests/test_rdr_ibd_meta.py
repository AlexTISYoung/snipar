"""Aggregate-only inference. No local labels, participant records or overlap assumptions in files."""
import csv
import json
import math

import numpy as np
import pytest

from snipar import rdr_ibd_meta as meta
from snipar.scripts.rdr import main
from snipar.rdr_power import sharing
from test_rdr_report import setup_case
from test_rdr_pooled_stream import design_at
from test_rdr_liability import write_binary


def test_separate_and_matched_use_the_correct_cohorts_and_covariances():
    x = [
        dict(
            cohort="A",
            common_h2=0.2,
            common_se=0.1,
            within_h2=0.3,
            within_se=0.2,
            between_h2=0.1,
            between_se=0.1,
            sampling_covariance=0.01,
            null_se=0.18,
        ),
        dict(
            cohort="B",
            common_h2=0.8,
            common_se=0.1,
            within_h2=0.9,
            within_se=0.1,
            between_h2=0.7,
            between_se=0.2,
            sampling_covariance=-0.01,
            null_se=0.24,
        ),
        dict(cohort="C", within_h2=-0.2, within_se=0.1),
        dict(cohort="D", common_h2=1.1, common_se=0.2),
    ]
    result = meta.combine(x)
    r = result["estimates"]
    assert [r[k]["studies"] for k in ("common", "within", "between", "paired_difference")] == [4, 3, 2, 2]
    assert r["common"]["estimate"] == pytest.approx((0.2 + 0.8 - 0.2 + 0.25 * 1.1) / 3.25)
    assert r["within"]["estimate"] == pytest.approx((0.3 + 4 * 0.9 - 4 * 0.2) / 9)
    assert r["between"]["estimate"] == pytest.approx(0.8 * 0.1 + 0.2 * 0.7)
    assert result["marginal_sampling_covariance"] == pytest.approx(0.01 * (0.8 / 9 - 0.2 * 4 / 9))
    d = r["paired_difference"]
    assert d["estimate"] == pytest.approx(0.2)
    assert d["q"] == pytest.approx(0)
    assert d["q_df"] == 1
    np.testing.assert_allclose([d["weights"]["A"], d["weights"]["B"]], [0.64, 0.36])
    assert d["null_se"] == pytest.approx(0.144)
    assert d["se"] ** 2 == pytest.approx(0.64**2 * 0.03 + 0.36**2 * 0.07)
    m = result["matched"]
    assert m["within_h2"] - m["between_h2"] == pytest.approx(0.2)
    assert d["se"] ** 2 == pytest.approx(
        m["within_se"] ** 2 + m["between_se"] ** 2 - 2 * m["sampling_covariance"]
    )
    # Different cohort mixtures confound the naive contrast even with equal true gaps.
    assert abs(r["within"]["estimate"] - r["between"]["estimate"] - 0.2) > 0.01


def test_combine_analytic_and_one_source():
    row = dict(
        cohort="A", within_h2=1.1, within_se=0.2, between_h2=-0.1, between_se=0.3, sampling_covariance=0.03
    )
    ans = meta.combine([row])["estimates"]
    v = np.array([[0.04, 0.03], [0.03, 0.09]])
    w = np.linalg.solve(v, np.ones(2))
    assert ans["common"]["se"] == pytest.approx(1 / math.sqrt(w.sum()))
    assert ans["common"]["estimate"] == pytest.approx(w @ [1.1, -0.1] / w.sum())
    assert ans["common"]["q_p"] is None
    for k in ("within", "between"):
        r = meta.combine([dict(cohort="A", **{k + "_h2": 0.3, k + "_se": 0.1})])
        assert set(r["estimates"]) == {"common", k}
    with pytest.raises(ValueError, match="duplicate"):
        meta.combine([row, row])
    for value in (None, 0.06, -0.09, float("nan")):
        with pytest.raises(ValueError):
            meta.combine([dict(row, sampling_covariance=value)])
    with pytest.raises(ValueError):
        meta.combine([dict(row, within_h2=None)])


def test_from_reviewed_reports_and_publications(tmp_path):
    cmd = setup_case(tmp_path)
    path = tmp_path / "h.qc.json"
    q = json.loads(path.read_text())
    labels = ["within", "sib_sib"]
    vt = np.diag([0.04, 0.01, 0.001])
    sharing_result = sharing.sharing_test(labels, [0.5, 0.4], vt, 0.3)
    q.update(components=dict(zip(labels, [0.5, 0.4])), sharing_test=sharing_result)
    path.write_text(json.dumps(q))
    main(cmd + ["--scope", "genome", "--ibd", str(tmp_path / "h")])
    summary = tmp_path / "private/out.json"
    text = summary.read_text()
    assert "local_" not in text and "trace_gram" not in text and "weights" not in text
    sh = json.loads(text)["ibd"]["sharing"]
    np.testing.assert_allclose([sh["within_h2"], sh["between_h2"]], [0.5, 0.4])
    sites = tmp_path / "manifest.tsv"
    sites.write_text("cohort\treport\nSIM\tprivate/out.json\n")
    old = tmp_path / "older.tsv"
    old.write_text("cohort\tanalysis\tscale\twithin_h2\twithin_se\nEXT\tea-v1\tobserved\t0.4\t.1\n")
    main(["ibd-meta", "--sites", str(sites), "--estimates", str(old), "--out", str(tmp_path / "pool")])
    res = json.loads((tmp_path / "pool.ibd_meta.json").read_text())["analysis"]["ea-v1"]
    assert res["estimates"]["common"]["estimate"] == pytest.approx((-0.06 + 4 * 0.4) / 5)
    assert res["estimates"]["paired_difference"]["estimate"] == pytest.approx(0.1)
    assert res["estimates"]["paired_difference"]["se"] == pytest.approx(sharing_result["working_se"])
    with (tmp_path / "pool.ibd_meta.tsv").open() as f:
        assert len(list(csv.DictReader(f, delimiter="\t"))) == 4
    with (tmp_path / "pool.ibd_meta_matched.tsv").open() as f:
        (matched,) = list(csv.DictReader(f, delimiter="\t"))
    assert matched["studies"] == "1"
    assert float(matched["difference"]) == pytest.approx(
        float(matched["within_h2"]) - float(matched["between_h2"])
    )
    assert float(matched["working_se"]) ** 2 == pytest.approx(
        float(matched["within_se"]) ** 2
        + float(matched["between_se"]) ** 2
        - 2 * float(matched["sampling_covariance"])
    )
    with pytest.raises(ValueError, match="liability"):
        meta.analyse(sites, scale="liability")
    with pytest.raises(ValueError, match="scale"):
        meta.analyse(estimates=old, scale="liability")
    with old.open("a") as f:
        f.write("EXT\tx-v1\tobserved\t.3\t.1\n")
    with pytest.raises(ValueError, match="analysis codes"):
        meta.analyse(sites, old)
    assert len(meta.analyse(sites, old, panel=True)["analysis"]) == 2
    summary.write_text(text.replace('"genome"', '"pilot"'))
    with pytest.raises(ValueError, match="genome"):
        meta.analyse(sites)


def test_full_binary_sharing_and_recovery(tmp_path):
    d = design_at(tmp_path)
    write_binary(tmp_path)
    results = []
    for name, opts in [
        ("stream", []),
        ("mat", ["--materialize-scores", "--grm", str(tmp_path / "king.npz")]),
    ]:
        main(
            [
                "joint12",
                "--design",
                str(d.out),
                "--phenotypes",
                str(tmp_path / "indicators"),
                "--covariates",
                "age",
                "--trait",
                "case",
                "--population-prevalence",
                ".15",
                "--out",
                str(tmp_path / name),
                *opts,
            ]
        )
        qc = json.loads((tmp_path / (name + ".qc.json")).read_text())
        r = sharing.from_qc(qc)
        a = r["liability"]
        assert a["scale"] == "liability" and a["model"] == "empirical_sibship_pairs"
        diff = a["pair_increment"] / a["response"]["between"] ** 2
        assert a["between_se"] ** 2 - a["sibship_only"]["between_se"] ** 2 == pytest.approx(diff)
        assert a["working_se"] ** 2 - a["sibship_only"]["working_se"] ** 2 == pytest.approx(diff)
        assert a["within_se"] == a["sibship_only"]["within_se"]
        assert a["sampling_covariance"] == a["sibship_only"]["sampling_covariance"]
        assert abs(a["response"]["within"] - a["response"]["between"]) > 1.0e-6
        for k in ("within", "between"):
            assert a[k + "_h2"] * a["response"][k] == pytest.approx(r[k + "_h2"])
        assert a["working_se"] ** 2 == pytest.approx(
            a["within_se"] ** 2 + a["between_se"] ** 2 - 2 * a["sampling_covariance"]
        )
        assert a["difference"] == pytest.approx(a["within_h2"] - a["between_h2"])
        results.append([a[k] for k in sharing.COLUMNS] + [a["pair_increment"]])
        with (tmp_path / (name + ".sharing.tsv")).open() as f:
            row = next(csv.DictReader(f, delimiter="\t"))
        assert float(row["liability_difference"]) == pytest.approx(a["difference"])
        qc["sharing_test"]["liability"]["difference"] += 0.1
        with pytest.raises(ValueError, match="liability comparison"):
            sharing.from_qc(qc)
    np.testing.assert_allclose(*results, rtol=1.0e-6, atol=1.0e-8)


def test_paired_heterogeneity_allows_nonzero_difference_and_uses_full_variance():
    x = [
        dict(
            cohort="a",
            within_h2=0.8,
            within_se=0.1,
            between_h2=0.1,
            between_se=0.2,
            sampling_covariance=0.005,
            null_se=0.4,
        ),
        dict(
            cohort="b",
            within_h2=0.3,
            within_se=0.1,
            between_h2=0.2,
            between_se=0.1,
            sampling_covariance=0.005,
            null_se=0.4,
        ),
    ]
    d = meta.combine(x)["estimates"]["paired_difference"]
    assert d["estimate"] == pytest.approx(0.4)
    assert d["q_center"] == pytest.approx(0.22)
    assert d["q"] == pytest.approx(0.6**2 / 0.05)
    assert d["q_df"] == 1
    x[1]["cohort"] = "A"
    with pytest.raises(ValueError, match="duplicate"):
        meta.combine(x)


def test_empirical_binary_pair_term_includes_implicit_pairs_and_cancellations():
    from scipy import sparse
    from snipar.rdr_power.quadratic import Quadratic
    from snipar.rdr_power.binary import squared_pair_sum

    rng = np.random.default_rng(192381)
    n = 46
    t = rng.normal(size=n) ** 2 - 1
    m = sparse.random(n, n, density=0.12, random_state=rng).toarray()
    m = m + m.T
    u = rng.normal(size=(n, 2))
    h = np.array([[0.04, -0.02], [-0.02, -0.05]])
    a = m + u @ h @ u.T
    i, j = np.triu_indices(n, 1)
    expected = (2 * a[i, j]) ** 2 @ (t[i] * t[j])
    np.fill_diagonal(m, m.diagonal() - a.diagonal())
    q = Quadratic(sparse.csr_matrix(m), u, h)
    assert squared_pair_sum(q, t) == pytest.approx(expected)
    np.fill_diagonal(a, 0.0)
    assert squared_pair_sum(Quadratic(sparse.csr_matrix(a)), t) == pytest.approx(expected)


def test_bernoulli_cross_product_variance():
    # All four outcomes for dependent indicators, exactly.
    p, q, r = 0.08, 0.27, 0.043
    y = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
    prob = np.array([1 - p - q + r, q - r, p - r, r])
    s = np.sqrt(np.array([p * (1 - p), q * (1 - q)]))
    z = (y - [p, q]) / s
    prod = z.prod(1)
    c = prob @ prod
    gamma = (1 - 2 * np.array([p, q])) / s
    assert prob @ ((z * z - 1.0).prod(1)) == pytest.approx(gamma.prod() * c)
    assert prob @ ((prod - c) ** 2) == pytest.approx(1 + gamma.prod() * c - c**2)


def test_squared_pair_sum_over_csr_chunk_boundary_and_empty_rows():
    from scipy import sparse
    from snipar.rdr_power.binary import squared_pair_sum
    from snipar.rdr_power.quadratic import Quadratic

    rng = np.random.default_rng(29)
    a = rng.normal(size=(670, 670))
    a += a.T
    np.fill_diagonal(a, 0.0)
    a[::18, :] = 0.0
    a[:, ::18] = 0.0
    t = rng.standard_normal(len(a))
    i, j = np.triu_indices(len(a), 1)
    op = Quadratic(sparse.csr_matrix(a))
    assert op.matrix.nnz > 262144
    assert squared_pair_sum(op, t) == pytest.approx((2 * a[i, j]) ** 2 @ (t[i] * t[j]))
