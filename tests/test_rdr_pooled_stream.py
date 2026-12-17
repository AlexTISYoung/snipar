"""Exact equivalence of automatic pooled streaming and explicit score matrices."""
from types import SimpleNamespace
import csv
import json
import sqlite3

import numpy as np
import pytest
from scipy import sparse

from snipar import rdr
from snipar.rdr_power import cli, stream
from snipar.rdr_reml import grm_main
from snipar.rdr_reml_grm import build, load
from test_rdr import check
from test_rdr_phased_sibling_states import inputs


def design_at(folder, *, complete_pairs=False):
    check(folder, complete_pairs=complete_pairs)
    hbd = folder / "hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\nc0f00\t1\t2\t2.75\nc5f31\t1\t1\t1.25\n")
    a = SimpleNamespace(
        pedigree=folder / "ped",
        genotyped=folder / "gen",
        segments=folder / "seg",
        origins=folder / "orig",
        mask=folder / "mask",
        hbd=hbd,
        tmpdir=folder,
        out=folder / "new",
        origin_policy="fallback",
    )
    # Known direct lineage between two sibling groups. Its R belongs in
    # the sibling contrast likelihood, though all four Q entries are excluded.
    a.pedigree.write_text(a.pedigree.read_text().replace("c0f5m\tc0f5p", "c0f00\tc0f5p"))
    meta = rdr.build_design(a)
    assert meta["contrast_extra_pairs"] > 0
    build(a.genotyped, a.segments, a.mask, hbd, folder / "king.npz", grm_buffer_mib=0)
    return a


def fit(a, folder, stream_pairs, external, which, missing, *, anchor=False, native=False, action=False,
        sibling_differences=False):
    des = rdr.load_design(a.out)
    y, x = rdr.phenotypes(des, folder / "ph", "y", ["age"])
    ix = np.arange(len(y))
    sel = ix % 7 != 5 if missing else np.ones(len(ix), dtype=bool)
    data, families = cli.read_edges(a.out, des, stream=stream_pairs)
    if stream_pairs:
        assert data["q"].size == 0
    trio = cli.read_trios(None, des)
    if external:
        kin, labels = load(folder / "king.npz")
        grm = kin, {who: i for i, who in enumerate(labels)}
    else:
        grm = None
    x = np.column_stack((x, np.sin(ix * 0.43)))
    return cli.estimate(
        a.out,
        data,
        families[sel],
        trio,
        des.ids[sel],
        y[sel],
        x[sel],
        [0.4, 0.1, 0.5],
        [0.4, 0.0, 0.0, 0.6],
        grm=grm,
        joint12=True,
        duo_trio_denominator=which,
        return_fixed_anchor=anchor,
        native_anchor=native,
        matrix_free_anchor=action,
        sibling_differences=sibling_differences,
    )


def same_fit(got, expected):
    assert got[0].keys() == expected[0].keys()
    for key in got[0]:
        a, b = got[0][key], expected[0][key]
        np.testing.assert_allclose(
            [a["h2"], a["working_se"]], [b["h2"], b["working_se"]], atol=3.0e-9, rtol=1.0e-9
        )
        assert a["weights"].keys() == b["weights"].keys()
        np.testing.assert_allclose(
            list(a["weights"].values()), list(b["weights"].values()), atol=3.0e-9, rtol=1.0e-9
        )
    for field in ("components", "derivatives", "pair_counts"):
        assert got[1][field].keys() == expected[1][field].keys()
        np.testing.assert_allclose(
            list(got[1][field].values()), list(expected[1][field].values()), atol=3.0e-9, rtol=1.0e-9
        )


def test_streamed_component_weights_and_ses(tmp_path, monkeypatch):
    a = design_at(tmp_path)
    monkeypatch.setattr(stream, "BATCH", 3)
    for missing, stage in ((False, "qr"), (True, "q2")):
        baseline = fit(a, tmp_path, False, True, stage, missing)
        for external in (True, False):
            test = fit(a, tmp_path, True, external, stage, missing)
            same_fit(test, baseline)
            key = test[1]["working_component_diagnostics"]["pair_evaluation"]["source"]
            assert key == ("external_grm" if external else "design")
    with sqlite3.connect(a.out) as db:
        db.execute("delete from contrast_extra where rowid = 1")
    with pytest.raises(ValueError, match="Incomplete sibling contrast"):
        fit(a, tmp_path, True, False, "qr", False)


def test_cache_cli_and_old_design(tmp_path, monkeypatch):
    a = design_at(tmp_path)
    cmd = [
        "--design",
        str(a.out),
        "--phenotypes",
        str(tmp_path / "ph"),
        "--trait",
        "y",
        "--covariates",
        "age",
    ]
    grm = ["--grm", str(tmp_path / "king.npz")]
    monkeypatch.setattr(stream, "BATCH", 9)

    def run(flags, label):
        pref = tmp_path / label
        cli.main([*cmd, *flags, "--out", str(pref)], joint12=True)
        with pref.with_suffix(".estimates.tsv").open() as f:
            return {
                r["method"]: [float(r[k]) for k in ("h2", "working_se")]
                for r in csv.DictReader(f, delimiter="\t")
            }

    old = run([*grm, "--materialize-scores"], "old")
    new = run([], "default")
    lanczos = run(["--contrast-lanczos", "--contrast-seed", "1"], "slq")
    assert lanczos == new
    assert run(["--contrast-solver", "exact"], "exact") == new
    assert run(["--contrast-solver", "lanczos"], "alias") == new
    qc = json.loads((tmp_path / "default.qc.json").read_text())
    decision = qc["working_component_diagnostics"]["pair_evaluation"]["contrast_solver"]
    assert decision["requested"] == "auto" and decision["used"] == "exact"
    assert decision["reason"] == "small_contrast"
    with pytest.raises(SystemExit):
        run(["--contrast-solver", "exact", "--contrast-lanczos"], "conflict")
    with pytest.raises(SystemExit):
        run(["--contrast-lanczos", "--contrast-probes", "3"], "few")
    with pytest.raises(SystemExit):
        run(["--materialize-scores", "--contrast-lanczos"], "incompatible")
    with pytest.raises(SystemExit):
        run(["--contrast-depth", "32"], "missing")
    for name, val in old.items():
        np.testing.assert_allclose(val, new[name], atol=2.0e-9, rtol=2.0e-9)
    with sqlite3.connect(a.out) as db:
        m = json.loads(db.execute("SELECT json FROM metadata").fetchone()[0])
        del m["sibling_contrast_cache"], m["cross_order"]
        db.execute("UPDATE metadata SET json=?", (json.dumps(m),))
        db.execute("CREATE TABLE legacy AS SELECT * FROM cross_pairs ORDER BY edge,i,j")
        db.execute("DROP TABLE cross_pairs")
        db.execute("ALTER TABLE legacy RENAME TO cross_pairs")
    again = run(grm, "legacy")
    for name, val in old.items():
        np.testing.assert_allclose(val, again[name], atol=2.0e-9, rtol=2.0e-9)
    with pytest.raises(ValueError, match="previous design"):
        run([], "incomplete")


def test_grm_cli_defaults_and_parent_guard(tmp_path):
    a = inputs(tmp_path)
    rdr.build_design(a)
    args = [v for k in ["genotyped", "segments", "mask", "hbd"] for v in ("--" + k, str(getattr(a, k)))]
    for label, extra, ids in (("new", [], "abcde"), ("full", ["--all-genotyped"], "abcdeuv")):
        path = tmp_path / (label + ".npz")
        grm_main([*args, "--sibling-design", str(a.out), "--out", str(path), *extra])
        k, names = load(path)
        assert sparse.isspmatrix_csr(k) and "".join(names) == ids
        if label == "new":
            with pytest.raises(ValueError, match="--all-genotyped"):
                load(path, require_parents=True)
        else:
            assert len(load(path, require_parents=True)[1]) == 7


@pytest.mark.parametrize("missing", [True, False])
@pytest.mark.parametrize("native", [True, False])
def test_packed_joint_ibd_anchor(tmp_path, missing, native):
    a = design_at(tmp_path)
    full = fit(a, tmp_path, False, True, "qr", missing, anchor=True, native=native)
    for external in (False, True):
        stream_fit = fit(a, tmp_path, True, external, "qr", missing, anchor=True, native=native)
        same_fit(stream_fit, full)
        x, y = stream_fit[1], full[1]
        assert x["fixed_weights"] == pytest.approx(y["fixed_weights"], abs=3.0e-10)
        np.testing.assert_allclose(x["fixed_anchor"], y["fixed_anchor"], atol=3.0e-10, rtol=1.0e-10)
        if native:
            observed, cov = rdr.phenotypes(rdr.load_design(a.out), tmp_path / "ph", "y", ["age"])
            ix = np.arange(len(observed))
            keep = ix % 7 != 5 if missing else np.ones(len(ix), bool)
            fixed = np.column_stack((np.ones(len(ix)), cov, np.sin(ix * 0.43)))[keep]
            row = observed[keep]
            e = row - fixed @ np.linalg.lstsq(fixed, row, rcond=None)[0]
            np.testing.assert_allclose(x["fixed_anchor"] @ fixed, 0.0, atol=1.0e-9)
            assert x["fixed_weights"] == stream_fit[0]["joint12"]["weights"]
            assert row @ x["fixed_anchor"] @ row / np.mean(e * e) == pytest.approx(
                stream_fit[0]["joint12"]["h2"], abs=2.0e-6
            )


def test_design_only_native_score_and_measured_comparison(tmp_path):
    a = design_at(tmp_path)
    opts = dict(sibling_differences=True)
    args = (a, tmp_path, True, False, "qr", True)
    regular = fit(*args, **opts)
    actual = fit(*args, anchor=True, native=True, action=True, **opts)
    same_fit(actual, regular)
    result, qc = actual
    assert "measured_siblings_h2" in qc["sharing_test"]
    assert qc["sharing_test"] == regular[1]["sharing_test"]
    assert qc["component_summary"] == regular[1]["component_summary"]
    assert qc["fixed_weights"] == result["joint12"]["weights"]
    op = qc["fixed_anchor"]
    assert op.source is None
    dense = fit(a, tmp_path, False, True, "qr", True, anchor=True, native=True)[1]["fixed_anchor"]
    y, x = rdr.phenotypes(rdr.load_design(a.out), tmp_path / "ph", "y", ["age"])
    ix = np.arange(len(y))
    z = np.random.default_rng(123).normal(size=(len(y), 2))
    rhs = np.column_stack((y, np.ones(len(y)), x, np.sin(ix * .43), z))[ix % 7 != 5]
    projected = op.matmat(rhs)
    np.testing.assert_allclose(projected, dense @ rhs, atol=1.e-9)
    np.testing.assert_allclose(projected[:, 1:4], 0., atol=1.e-9)
    assert rhs[:, 0] @ projected[:, 0] == pytest.approx(result["joint12"]["additive_variance"], abs=2.e-6)
    with pytest.raises(ValueError, match="external diploid IBD"):
        op.products(rhs, np.array([0]), np.array([1]), qc["rho"])
    with pytest.raises(ValueError, match="observed diploid IBD"):
        fit(*args, anchor=True, action=True)


@pytest.mark.parametrize("native", [True, False])
@pytest.mark.parametrize("which", ["qr", "q2"])
def test_matrix_free_marker_score(tmp_path, native, which):
    a = design_at(tmp_path)
    actual = fit(a, tmp_path, True, True, which, True, anchor=True, native=native, action=True)
    reference = fit(a, tmp_path, False, True, which, True, anchor=True, native=native)
    same_fit(actual, reference)
    op = actual[1]["fixed_anchor"]
    dense = reference[1]["fixed_anchor"]
    rng = np.random.default_rng(123)
    v = rng.normal(size=(len(dense), 37))
    # All pairs including the diagonal. Shuffle the order and orientation.
    i, j = np.triu_indices(len(dense))
    order = rng.permutation(len(dense))
    rows, cols = order[i], order[j]
    rho = 0.31
    kin = op.source[op.order][:, op.order].toarray()
    records = rdr.load_design(a.out)
    f = cli.read_edges(a.out, records, stream=True)[1]
    f = f[np.arange(len(f)) % 7 != 5]
    w = rho * (f[:, None] == f[None, :]) + (1 - rho) * np.eye(len(dense))
    y, support, tr, norm = op.products(v, rows, cols, rho)
    np.testing.assert_allclose(y, dense @ v, atol=1.0e-9)
    np.testing.assert_allclose(support, dense[rows, cols], atol=1.0e-9)
    np.testing.assert_allclose(tr, np.sum(kin * dense), atol=1.0e-9)
    np.testing.assert_allclose(norm, np.sum(dense * (w @ dense @ w)), rtol=1.0e-9)
    np.testing.assert_allclose(op.matmat(v), dense @ v, atol=1.0e-9)


def test_large_legacy_pedigree_joint_fit(tmp_path, monkeypatch):
    a = design_at(tmp_path)
    explicit = fit(a, tmp_path, False, True, "qr", True)
    monkeypatch.setattr(stream, "BATCH", 5)
    with sqlite3.connect(a.out) as db:
        m = json.loads(db.execute("SELECT json FROM metadata").fetchone()[0])
        del m["cross_order"]
        db.execute("UPDATE metadata SET json=?", (json.dumps(m),))
        # Simulate a single very large block with child rather than family
        # ordering. Family pairs must not be split into independent totals.
        db.execute("CREATE TABLE legacy AS SELECT i,j,channel,q,r,0 AS edge FROM cross_pairs ORDER BY j,i")
        db.execute("DROP TABLE cross_pairs")
        db.execute("ALTER TABLE legacy RENAME TO cross_pairs")
        groups = list(stream._ordered(db, False))
        assert len(groups) > 2 and all(ordered for _, ordered in groups)
        assert all(columns.shape[1] <= 5 for columns, _ in groups)
    same_fit(fit(a, tmp_path, True, True, "qr", True), explicit)


def test_child_major_cache_with_interleaved_pedigrees(tmp_path, monkeypatch):
    """Upper-triangle writer used by the original independent array cache."""
    a = design_at(tmp_path)
    expected = fit(a, tmp_path, False, True, "qr", True, anchor=True, native=True)
    monkeypatch.setattr(stream, "BATCH", 7)
    with sqlite3.connect(a.out) as db:
        m = json.loads(db.execute("SELECT json FROM metadata").fetchone()[0])
        del m["cross_order"]
        db.execute("UPDATE metadata SET json=?", (json.dumps(m),))
        db.execute(
            """CREATE TABLE legacy AS
            SELECT CASE WHEN rowid%2=0 THEN i ELSE j END AS i,
                   CASE WHEN rowid%2=0 THEN j ELSE i END AS j,channel,q,r,edge
            FROM cross_pairs ORDER BY max(i,j),min(i,j)"""
        )
        db.execute("DROP TABLE cross_pairs")
        db.execute("ALTER TABLE legacy RENAME TO cross_pairs")
        assert not stream._monotone(db)
    result = fit(a, tmp_path, True, True, "qr", True, anchor=True, native=True)
    same_fit(result, expected)
    np.testing.assert_allclose(result[1]["fixed_anchor"], expected[1]["fixed_anchor"], atol=1.0e-9)


def test_old_dyad_ends_in_middle_of_batch(monkeypatch):
    monkeypatch.setattr(stream, "BATCH", 4)
    with sqlite3.connect(":memory:") as db:
        db.execute("CREATE TABLE people(person INTEGER PRIMARY KEY,family INTEGER)")
        db.executemany("INSERT INTO people VALUES (?,?)", [(i, i % 8) for i in range(24)])
        db.execute("CREATE TABLE cross_pairs(i,j,channel,q,r,edge)")
        seq = [(i, 23 - i, 2, i + 0.01, 0.0, int(i >= 2) + int(i >= 19)) for i in range(22)]
        db.executemany("INSERT INTO cross_pairs VALUES(?,?,?,?,?,?)", seq)
        groups = list(stream._ordered(db, False))
        assert {flag for _, flag in groups} == {True, False}
        rows = np.hstack([v for v, _ in groups]).T
        np.testing.assert_allclose(rows[np.argsort(rows[:, 0])], np.asarray(seq)[:, :5])


def test_disjoint_trio_regression_and_marker_anchor(tmp_path):
    a = design_at(tmp_path, complete_pairs=True)
    ref, qr = fit(a, tmp_path, False, True, "qr", True, anchor=True, native=True)
    info = qr["working_component_diagnostics"]["between_trios"]
    assert info["used"]
    assert qr["pair_counts"]["trio_trio_adjusted"] == info["pairs"] > 0
    assert qr["derivatives"]["trio_trio_adjusted"] == info["sum_squares"] > 0
    w = ref["joint12"]["weights"]
    # The adjusted disjoint pairs enter only the between-family comparison.
    # The native anchor uses the primary converged pool, including the sum.
    assert qr["joint12_estimator"] == "converged9"
    assert {"rdr_fisher", "sibship_fisher", "within_sum"} <= w.keys()
    assert not {"trio_rdr", "within"}.intersection(w)
    assert not {"trio_trio", "trio_trio_adjusted", "trio_trio_disjoint"}.intersection(w)
    assert qr["sharing_test"]["available"]
    between = qr["sharing_test"]["weights"]["between"]
    assert between["trio_trio_adjusted"] != 0
    assert not {"trio_rdr", "rdr_fisher", "trio_trio"}.intersection(between)
    assert ref["joint12_no_raw_tt"]["weights"] == pytest.approx(w)
    for use_external in (False, True):
        row = fit(a, tmp_path, True, use_external, "qr", True, anchor=True, native=True)
        same_fit(row, (ref, qr))
        assert row[1]["sharing_test"]["weights"]["between"] == pytest.approx(between)
        np.testing.assert_allclose(row[1]["fixed_anchor"], qr["fixed_anchor"], atol=1.e-10)
    direct = fit(a, tmp_path, True, True, "qr", True, anchor=True, native=True, action=True)
    same_fit(direct, (ref, qr))
    x = np.random.default_rng(91).normal(size=(len(qr["fixed_anchor"]),5))
    np.testing.assert_allclose(direct[1]["fixed_anchor"].matmat(x), qr["fixed_anchor"] @ x, atol=1.e-10)


@pytest.mark.parametrize("stream_pairs", [True, False])
def test_no_raw_fallback_if_trio_matrices_unavailable(tmp_path, monkeypatch, stream_pairs):
    a = design_at(tmp_path, complete_pairs=True)
    monkeypatch.setattr(cli, "read_trios", lambda *args: None)
    fit_rows, qc = fit(a, tmp_path, stream_pairs, True, "qr", False)
    # The archived pair data still contain a raw moment, but the partially
    # observed regression is unavailable. Do not put raw sharing into the fit.
    assert "trio_trio" in qc["components"]
    assert qc["joint12_strategy"] == "no_informative_adjusted_trio_score"
    assert "trio_trio" not in fit_rows["joint12"]["weights"]
    assert "trio_trio" not in fit_rows["joint"]["weights"]
