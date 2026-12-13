"""The streamed comparison must agree with C R C from a complete raw matrix."""
import csv
import json
import sqlite3

import numpy as np
import pytest
from scipy import sparse

from snipar import rdr
from snipar.rdr_power import cli, sharing, stream
from snipar.rdr_power.measured import MeasuredSiblings
from snipar.rdr_power.projected_gram import gram_terms
from snipar.rdr_power.quadratic import Quadratic
from snipar.rdr_reml_grm import load
from snipar.scripts.rdr import main
from test_rdr_pooled_stream import design_at


def test_matches_complete_ibd_with_projection(tmp_path, monkeypatch):
    d = design_at(tmp_path, complete_pairs=True)
    des = rdr.load_design(d.out, memory=False)
    yy, xx = rdr.phenotypes(des, tmp_path / "ph", "y", ["age"])
    edges, fam = cli.read_edges(d.out, des)
    lazy, _ = cli.read_edges(d.out, des, stream=True)
    trio = cli.read_trios(None, des)
    kin, key = load(tmp_path / "king.npz")
    pos = {k: j for j, k in enumerate(key)}
    signed = np.zeros((len(fam), len(fam)))
    signed[edges["i"], edges["j"]] = edges["q"]
    signed = signed + signed.T
    monkeypatch.setattr(stream, "BATCH", 3)
    for missing, stage in ((False, "qr"), (True, "q2")):
        sel = np.arange(len(yy)) % 7 != 2 if missing else np.ones(len(fam), bool)
        ids, f, x, y = des.ids[sel], fam[sel], xx[sel], yy[sel]
        idx = np.array([pos[v] for v in ids])
        R = kin[idx][:, idx].toarray()
        F = (f[:, None] == f[None, :]).astype(float)
        C = np.eye(len(f)) - F / F.sum(axis=0)
        mask = F.astype(bool)
        # A child of c0f0 is a parent of c0f5. Mask both rectangles.
        overlap = (f[:, None] == "c0f0") & (f[None, :] == "c0f5")
        mask |= overlap | overlap.T
        R[mask] = 0.0
        M = C @ R @ C
        np.testing.assert_allclose(M, C @ signed[sel][:, sel] @ C, atol=1e-13)
        np.testing.assert_allclose((M * R).sum(), (M * M).sum())
        labels, val, trace, stats = sharing.score_bank(
            d.out, lazy, f, trio, ids, y, x, sibling_differences=True, duo_trio_denominator=stage
        )
        assert labels[-1] == sharing.MEASURED
        # Direct evaluation of every action, including the fixed effects,
        # denominator, low-rank GLS term and complete-trio adjustment.
        k, _, _, (i, j) = cli.bank(edges, None, ids, strict=False, duo_trio_denominator=stage)
        a = cli.SibshipDesign.from_sqlite(d.out, ids).kernel([0.4, 0.1, 0.5])
        sib = cli.gls_mean_kernel(ids, ids, a.matrix, a.u)
        tt, _ = cli.adjusted_score(trio, ids, f, len(i))
        ops = [v for v in [*k, sib, tt] if v is not None]
        ops.append(Quadratic(sparse.csr_matrix(M / (M * M).sum())))
        X = np.column_stack((np.ones(len(y)), x))
        e = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
        vp = np.mean(e**2)
        expected = np.array([a.values(e) / vp for a in ops])
        g = gram_terms(ops, np.unique(f, return_inverse=True)[1], X)
        r = stats["rho"]
        cov = (1 - r)**2 * g[0] + 2 * r * (1 - r) * g[1] + r**2 * g[2]
        np.testing.assert_allclose(val, expected, atol=3.e-10)
        np.testing.assert_allclose(trace, cov, atol=3.e-10)
        direct = sharing.sharing_test(labels, expected, cov, 0.4)
        recovered = sharing._with_sibling_differences(labels, val, trace, 0.4)
        np.testing.assert_allclose([recovered[k] for k in sharing.COLUMNS],
                                   [direct[k] for k in sharing.COLUMNS], atol=2.e-9)


def test_nonidentification_and_unequal_sizes():
    rng = np.random.default_rng(4137)
    sizes = np.array([1, 2, 4, 3, 1])
    home = np.repeat(np.arange(len(sizes)), sizes)
    n = len(home)
    f = sparse.csr_matrix((np.ones(n), (np.arange(n), home)))
    C = np.eye(n) - (f @ sparse.diags(1/sizes) @ f.T).toarray()
    u = rng.normal(size=(n, 3))
    e = rng.normal(size=n)
    with pytest.raises(ValueError, match="at least two"):
        MeasuredSiblings(f, home, np.array([1, 2]), u, e, {})
    for simple in (True, False):
        Q = rng.normal(size=(n, n))
        Q = Q + Q.T
        if simple:
            vals = rng.normal(size=n)
            Q = vals[:, None] + vals[None, :]
        Q[home[:, None] == home[None, :]] = 0.0
        m = MeasuredSiblings(f, home, sizes, u, e, {})
        i, j = np.where(home[:, None] < home[None, :])
        sort = np.lexsort((home[j], home[i]))
        for k in np.array_split(sort, 13):
            m.add(i[k], j[k], np.ones(len(k), int), Q[i[k], j[k]])
        ab, nums, raw = {}, {}, np.zeros((3, 8, 8))
        if simple:
            with pytest.raises(ValueError, match="No informative between-family"):
                m.finish(raw, ab, nums, e, {}, [1], [0, 1], 6)
            continue
        M = C @ Q @ C
        den = (M * M).sum()
        m.finish(raw, ab, nums, e, {}, [1], [0, 1], 6)
        np.testing.assert_allclose(ab[6][:, :3], M @ u / den, atol=1e-12)
        np.testing.assert_allclose(nums[6], e @ M @ e / den)
        np.testing.assert_allclose(raw[0, 6, 1], 0.5)
        np.testing.assert_allclose(raw[0, 6, 6], 1 / den)


def test_replay_keeps_the_original_fit(tmp_path):
    d = design_at(tmp_path, complete_pairs=True)
    files = ["--design", str(d.out), "--phenotypes", str(tmp_path / "ph")]
    prefix = tmp_path / "original"
    cli.main([*files, "--covariates", "age", "--out", str(prefix), "--jackknife-groups", "0"], joint12=True)
    original = (tmp_path / "original.sharing.tsv").read_bytes()
    replay = ["sharing-test", "--ibd", str(prefix), "--sibling-differences"]
    out = ["--out", str(tmp_path / "alt")]
    with pytest.raises(SystemExit):
        main([*replay, *out])
    with pytest.raises(SystemExit):
        main([*replay, *files, "--out", str(prefix)])
    main([*replay, *files, *out])
    assert (tmp_path / "original.sharing.tsv").read_bytes() == original
    qc = json.loads((tmp_path / "original.qc.json").read_text())
    result = json.loads((tmp_path / "alt.sharing.json").read_text())["sharing_test"]
    old = qc["sharing_test"]
    assert set(result["weights"]["between"]) == set(sharing.BETWEEN) | {sharing.MEASURED}
    for field in ("within_h2", "within_se"):
        assert old[field] == pytest.approx(result[field])
    assert result["original_difference"] == pytest.approx(old["difference"])
    assert result["difference_change"] == pytest.approx(old["between_h2"] - result["between_h2"])
    direct = sharing.from_qc(dict(qc, sharing_test=result))
    assert direct["working_se"] == pytest.approx(result["working_se"])
    assert result["difference_change_se"] > 0
    with (tmp_path / "alt.sharing.tsv").open() as f:
        row = next(csv.DictReader(f, delimiter="\t"))
    assert float(row["measured_siblings_weight"]) == pytest.approx(result["measured_siblings_weight"])
    from snipar.rdr_report import _ibd
    report = _ibd(prefix, qc["trait"], tmp_path / "alt.sharing.json")[1]
    assert report["sharing"]["model"] == sharing.MEASURED_MODEL
    assert report["sharing"]["difference"] == pytest.approx(result["difference"])
    assert report["estimates"] == _ibd(prefix, qc["trait"])[1]["estimates"]
    assert "measured_siblings_h2" not in report["sharing"]
    bad = json.loads((tmp_path / "alt.sharing.json").read_text())
    bad["sharing_test"]["measured_siblings_h2"] += .5
    (tmp_path / "bad.json").write_text(json.dumps(bad))
    with pytest.raises(ValueError, match="disagree"):
        _ibd(prefix, qc["trait"], tmp_path / "bad.json")
    with pytest.raises(ValueError, match="quantitative"):
        sharing.recover(dict(qc, binary_outcome={"cases": 50}), d.out, tmp_path/"ph", sibling_differences=True)


@pytest.mark.parametrize("spill", [False, True])
def test_legacy_pair_order_matches_stream(tmp_path, monkeypatch, spill):
    """Older designs grouped by pedigree, interleaving pairs of sibships."""
    d = design_at(tmp_path, complete_pairs=True)

    def estimate():
        des = rdr.load_design(d.out, memory=False)
        yy, xx = rdr.phenotypes(des, tmp_path / "ph", "y", ["age"])
        edges, fam = cli.read_edges(d.out, des, stream=True)
        trio = cli.read_trios(None, des)
        labels, v, mat, _ = sharing.score_bank(
            d.out, edges, fam, trio, des.ids, yy, xx, sibling_differences=True
        )
        return sharing._with_sibling_differences(labels, v, mat, .4)

    expected = estimate()
    with sqlite3.connect(d.out) as db:
        meta = json.loads(db.execute("SELECT json FROM metadata").fetchone()[0])
        del meta["cross_order"]
        db.execute("UPDATE metadata SET json=?", (json.dumps(meta),))
        db.execute("""CREATE TABLE old_order AS SELECT
            CASE WHEN rowid%2 THEN i ELSE j END AS i,
            CASE WHEN rowid%2 THEN j ELSE i END AS j,
            channel,q,r,edge FROM cross_pairs ORDER BY edge,min(i,j),max(i,j)""")
        db.execute("DROP TABLE cross_pairs")
        db.execute("ALTER TABLE old_order RENAME TO cross_pairs")
    monkeypatch.setattr(stream, "BATCH", 4 if spill else 1000)
    actual = estimate()
    fields = (*sharing.COLUMNS, *sharing.MEASURED_FIELDS)
    np.testing.assert_allclose([actual[k] for k in fields], [expected[k] for k in fields], atol=1e-10)


def test_sibling_only_rank_reduction():
    # When M = Q for the sole between-family class, the extra equation
    # is a duplicate. It must not improve the precision of the test.
    g = np.array([[.12, 0., .002], [0., .3, .001], [.002, .001, .0005]])
    basic = sharing.sharing_test(["within", "sib_sib"], [.48, .29], g, .4)
    take = [0, 1, 1, 2]
    extended = sharing._with_sibling_differences(
        ["within", "sib_sib", sharing.MEASURED], [.48, .29, .29], g[np.ix_(take, take)], .4
    )
    assert extended["rank"]["between"] == 1
    np.testing.assert_allclose([extended[k] for k in sharing.COLUMNS], [basic[k] for k in sharing.COLUMNS])
    assert extended["difference_change_se"] < 1e-9
