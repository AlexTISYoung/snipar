"""End-to-end replay and independent algebra for the sharing comparison."""
import csv
import json

import numpy as np
import pytest
from scipy.stats import norm

from snipar.rdr_power import cli, sharing
from snipar.scripts.rdr import main
from test_rdr_pooled_stream import design_at


def test_ratio_contrast_uses_null_cancellation_and_covariance():
    labels = ["within", "sib_sib", "trio_rdr", "rdr_fisher", "contrast_reml", "trio_trio"]
    val = [0.6, 0.3, 8.0, -9.0, -1.0, -5.0]
    c = np.eye(7)
    c[np.ix_([0, 1, 6], [0, 1, 6])] = [[0.04, 0.017, 0.004], [0.017, 0.05, 0.005], [0.004, 0.005, 0.012]]
    r = sharing.sharing_test(labels, val, c / 2, 0.4)
    assert r["within_h2"] == 0.6 and r["between_h2"] == 0.3
    assert r["null_se"] ** 2 == pytest.approx(0.04 + 0.05 - 2 * 0.017)
    assert r["working_se"] ** 2 == pytest.approx(0.056 - 2 * 0.3 * (0.004 - 0.005) + 0.012 * 0.3**2)
    assert r["working_se"] ** 2 == pytest.approx(
        r["within_se"] ** 2 + r["between_se"] ** 2 - 2 * r["sampling_covariance"]
    )
    assert r["p_two_sided"] == pytest.approx(2 * norm.sf(0.3 / np.sqrt(0.056)))


def test_agreement_with_gls_on_each_subset():
    rng = np.random.default_rng(194)
    labels = [*sharing.WITHIN, *sharing.BETWEEN]
    scores = rng.normal(size=len(labels))
    a = rng.normal(size=(36, len(labels) + 1))
    c = a.T @ a
    model = sharing.sharing_test(labels, scores, c, 0.44)
    for name, ix in [("within", [0, 1, 2]), ("between", list(range(3, 9)))]:
        b = np.eye(len(labels) + 1)[ix]
        b[:, -1] = -0.44
        w = np.linalg.solve(b @ c @ b.T, np.ones(len(ix)))
        w /= w.sum()
        np.testing.assert_allclose(list(model["weights"][name].values()), w)
        assert model[name + "_h2"] == pytest.approx(w @ scores[ix])
    # Duplicate sibling kernels for a pure pair design are allowed.
    m = np.eye(4)
    m[1, :] = m[0, :]
    d = sharing.sharing_test(["within", "sibship_fisher", "sib_sib"], [0.3, 0.3, 0.5], m @ m.T, 0.4)
    assert d["rank"]["within"] == 1
    assert d["difference"] == pytest.approx(-0.2)


def test_absent_and_invalid_scores_do_not_break_heritability():
    result = sharing.diagnostic(["within", "trio_trio"], [0.3, 0.4], np.eye(3), 0.4)
    assert not result["available"] and "between-family" in result["reason"]
    with pytest.raises(ValueError, match="within-sibship"):
        sharing.sharing_test(["duo_duo"], [0.5], np.eye(2), 0.5)
    with pytest.raises(ValueError, match="Indefinite"):
        sharing.sharing_test(["within", "sib_sib"], [0.5, 0.5], [[1, 2, 0], [2, 1, 0], [0, 0, 1]], 0.5)
    with pytest.raises(ValueError, match="lacks component"):
        sharing.from_qc({"components": {"within": 0.2, "sib_sib": 0.4}})


@pytest.mark.parametrize("option", ["standard", "q2", "converged", "kernels", "fitted", "omit", "mixed"])
def test_sharing_replay_and_cache(tmp_path, option):
    d = design_at(tmp_path, complete_pairs=option == "mixed")
    args = [
        "--design",
        str(d.out),
        "--phenotypes",
        str(tmp_path / "ph"),
        "--covariates",
        "age",
        "--out",
        str(tmp_path / "input"),
        "--jackknife-groups",
        "0",
    ]
    if option == "fitted":
        args.extend(["--grm", str(tmp_path / "king.npz"), "--ibd-working-weights"])
    if option == "converged":
        args.append("--converged-components")
    if option == "kernels":
        args.append("--converged-kernels")
    if option == "q2":
        args.extend(["--duo-trio-denominator", "q2"])
    if option == "omit":
        args.extend(["--trio-score", "omit"])
    cli.main(args, joint12=True)
    qc = json.loads((tmp_path / "input.qc.json").read_text())
    assert qc["sharing_test"]["available"]
    with (tmp_path / "input.components.tsv").open() as f:
        parts = list(csv.DictReader(f, delimiter="\t"))
    with (tmp_path / "input.component_covariance.tsv").open() as f:
        cov = list(csv.DictReader(f, delimiter="\t"))
    assert [r["component"] for r in cov] == [r["component"] for r in parts]
    matrix = np.array([[float(row[p["component"]]) for p in parts] for row in cov])
    np.testing.assert_allclose(matrix, matrix.T)
    np.testing.assert_allclose(np.diag(matrix), [float(p["working_se"]) ** 2 for p in parts])
    with (tmp_path / "input.estimates.tsv").open() as f:
        joint = next(r for r in csv.DictReader(f, delimiter="\t") if r["method"] == "joint12")
    if option == "mixed":
        # The disjoint BPG--BPG score contributes to the saved contrast,
        # with zero weight in the main fit, even in a mixed design.
        score = next(row for row in parts if row["component"] == sharing.ADJUSTED_TT)
        assert float(score["joint12_weight"]) == float(score["within_weight"]) == 0
        assert float(score["between_weight"]) != 0
        omit_args = [*args, "--trio-score", "omit"]
        omit_args[omit_args.index("--out") + 1] = str(tmp_path / "omit")
        cli.main(omit_args, joint12=True)
        omit = json.loads((tmp_path / "omit.qc.json").read_text())
        assert qc["weights"]["joint12"] == pytest.approx(omit["weights"]["joint12"])
        assert sharing.ADJUSTED_TT not in omit["sharing_test"]["weights"]["between"]
        with (tmp_path / "omit.estimates.tsv").open() as f:
            omitted = next(row for row in csv.DictReader(f, delimiter="\t") if row["method"] == "joint12")
        for field in ("h2", "working_se"):
            assert float(joint[field]) == pytest.approx(float(omitted[field]), abs=1e-10)
    h = np.array([float(p["h2"]) for p in parts])
    w = np.array([float(p["joint12_weight"]) for p in parts])
    contrast = np.array([float(p["within_weight"]) - float(p["between_weight"]) for p in parts])
    np.testing.assert_allclose(
        [w @ h, w @ matrix @ w], [float(joint["h2"]), float(joint["working_se"]) ** 2]
    )
    np.testing.assert_allclose(
        [contrast @ h, contrast @ matrix @ contrast],
        [qc["sharing_test"]["difference"], qc["sharing_test"]["working_se"] ** 2],
    )
    qc.pop("component_summary")
    new = sharing.from_qc(qc)
    old = qc.pop("sharing_test")
    assert new == old
    assert set(new["weights"]["within"]) == set(sharing.WITHIN)
    assert set(new["weights"]["between"]).issubset((*sharing.BETWEEN, sharing.DISJOINT, sharing.MEASURED))
    assert (sharing.MEASURED in new["weights"]["between"]) == (option != "fitted")
    (tmp_path / "old.qc.json").write_text(json.dumps(qc))
    replay = ["sharing-test", "--ibd", str(tmp_path / "old"), "--out", str(tmp_path / "again")]
    if option != "fitted":
        replay.extend(args[:4])
    main(replay)

    def read(stem):
        with (tmp_path / (stem + ".sharing.tsv")).open() as f:
            return next(csv.DictReader(f, delimiter="\t"))

    row, base = read("again"), read("input")
    from snipar.rdr_report import _ibd

    (tmp_path / "old.estimates.tsv").write_bytes((tmp_path / "input.estimates.tsv").read_bytes())
    replay = tmp_path / "again.sharing.json"
    _, summary = _ibd(tmp_path / "old", qc["trait"], replay)
    assert summary["sharing"]["difference"] == pytest.approx(old["difference"])
    with pytest.raises(ValueError, match="different IBD fit"):
        _ibd(tmp_path / "input", qc["trait"], replay)
    for k in sharing.COLUMNS:
        assert float(row[k]) == pytest.approx(float(base[k]), abs=1e-8)
    assert old["model"] == ("fitted_ibd" if option == "fitted" else sharing.MEASURED_MODEL)
    if option == "standard":
        qc["components"]["within"] += 0.01
        with pytest.raises(ValueError, match="Cannot reproduce"):
            sharing.recover(qc, d.out, tmp_path / "ph")
        qc["sharing_test"] = old
        with pytest.raises(ValueError, match="disagrees"):
            sharing.from_qc(qc)


@pytest.mark.parametrize("keep", ["duos", "complete"])
def test_recovery_preserves_a_single_source_without_a_fictitious_test(tmp_path, keep):
    d = design_at(tmp_path, complete_pairs=True)
    ph = tmp_path / "ph"
    lines = ph.read_text().splitlines()
    # First child only in each selected family. Several other children and
    # parents still enter the design as references.
    end = ("f10", "f30") if keep == "duos" else ("f10", "f20", "f40")
    ph.write_text("\n".join([lines[0], *(x for x in lines[1:] if x.split()[0].endswith(end))]) + "\n")
    args = [
        "--design",
        str(d.out),
        "--phenotypes",
        str(ph),
        "--covariates",
        "age",
        "--out",
        str(tmp_path / "single"),
        "--jackknife-groups",
        "0",
    ]
    cli.main(args, joint12=True)
    qc = json.loads((tmp_path / "single.qc.json").read_text())
    saved = qc.pop("sharing_test")
    assert not saved["available"] and set(saved["weights"]) == {"between"}
    assert "difference" not in saved
    replay = sharing.recover(qc, d.out, ph)
    assert replay["between_h2"] == pytest.approx(saved["between_h2"])
    assert replay["between_se"] == pytest.approx(saved["between_se"])
    assert "within_se" not in replay
