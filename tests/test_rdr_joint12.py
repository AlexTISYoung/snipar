"""Check the added sibling likelihood, its covariance with other scores and the VP scale."""
import numpy as np
from scipy import linalg, sparse

from snipar.rdr_power.contrast import error_modes, extend_gram, fit_contrast, sibling_basis
from snipar.rdr_power.quadratic import Quadratic, gram_terms


def test_contrast_working_covariance_with_varying_covariates():
    rng = np.random.default_rng(12049)
    family = np.repeat(np.arange(37), [2, 3, 4, 2, 1] * 7 + [2, 3])
    family = family[rng.permutation(len(family))]
    n = len(family)
    f = np.eye(37)[family]
    x = np.column_stack((np.ones(n), rng.normal(size=n), f @ rng.normal(size=37)))
    full = rng.normal(size=(n, n))
    kin = sparse.csr_matrix(full @ full.T / n)
    y = rng.multivariate_normal(np.zeros(n), .4 * kin.toarray() + .6 * np.eye(n))
    p = np.eye(n) - x @ np.linalg.pinv(x)
    e = p @ y
    old = [Quadratic(sparse.diags(rng.normal(size=n), format="csr"))]
    contrast = fit_contrast(kin, family, e, x, old)
    t = sibling_basis(family)
    lam, vectors, rank = error_modes(kin, t, x - x.mean(axis=0))
    assert rank == contrast["rank"] == 1
    u = t.T @ vectors
    np.testing.assert_allclose(u.T @ f, 0, atol=1e-12)
    np.testing.assert_allclose(u.T @ x, 0, atol=1e-12)
    v = contrast["a"] * lam + contrast["e"]
    w = 1/v**2
    lc = lam - np.average(lam, weights=w)
    local = (u * (w*lc / (w @ (lc**2)))) @ u.T
    np.testing.assert_allclose([np.trace(local), np.sum(local * kin.toarray())], [0, 1], atol=1e-10)
    np.testing.assert_allclose(e @ local @ e, contrast["a"], atol=2e-5)
    a = [p @ old[0].matrix.toarray() @ p, local, p/n]
    rho = .43
    working = (1-rho)*np.eye(n) + rho*f@f.T
    dense = [[np.trace(i @ working @ j @ working) for j in a] for i in a]
    grams = extend_gram(gram_terms(old, family, x), contrast)
    np.testing.assert_allclose((1-rho)**2*grams[0]+2*rho*(1-rho)*grams[1]+rho**2*grams[2],
                               dense, rtol=1e-10, atol=1e-10)


def test_no_available_sibling_contrast():
    x = np.ones((8, 1))
    k = sparse.eye(8, format="csr")
    for family in [np.arange(8), np.repeat(np.arange(4), 2)]:
        assert fit_contrast(k, family, np.arange(8), x, []) is None


def test_singleton_parent_scores_and_typed_family_detection(tmp_path):
    import sqlite3
    from types import SimpleNamespace
    from snipar.rdr_power.cli import estimate, read_edges
    rng = np.random.default_rng(31191)
    n = 80
    ids = np.array([str(i) for i in range(n)])
    family = np.array(["f"+s for s in ids])
    child = rng.normal(size=(n, 150))
    mid = .45*child + .57*rng.normal(size=child.shape)
    R = child@child.T / 150
    B = mid@mid.T / 150
    C = (child@mid.T + mid@child.T) / 150
    Q = R-C+B
    is_trio = np.arange(n) >= n//2
    y = rng.normal(size=n)
    ix = np.ix_(is_trio, is_trio)
    trio = dict(ids=ids[is_trio], R=R[ix], B=B[ix], C=C[ix])
    db = tmp_path / "test.sqlite"
    with sqlite3.connect(db) as con:
        con.execute("create table people(person integer, family text, mode text)")
        con.executemany("insert into people values(?,?,?)",
                        [(i, family[i], "trio" if is_trio[i] else "duo") for i in range(n)])
        con.execute("create table sib_pairs(i integer,j integer,r real,r_self real)")
        con.execute("create table cross_pairs(i integer,j integer,channel integer,q real,r real)")
        con.executemany("insert into cross_pairs values (?,?,?,?,?)",
                        [(i, j, 4+int(is_trio[i])+int(is_trio[j]), Q[i,j], R[i,j])
                         for i in range(n) for j in range(i)])
    data, families = read_edges(db, SimpleNamespace(ids=ids))
    assert data["singleton_parent_design"]
    result, qc = estimate(db, data, families, trio, ids, y, np.empty((n,0)),
                          [.4,.1,.5], [.4,0,0,.6], joint12=True)
    compressed, compressed_qc = estimate(db, data, families, trio, ids, y, np.empty((n,0)),
                                         [.4,.1,.5], [.4,0,0,.6], joint12=True, compressed_working_gram=True)
    for name, fitted in result.items():
        np.testing.assert_allclose(compressed[name]["h2"], fitted["h2"], atol=1e-10)
        np.testing.assert_allclose(compressed[name]["working_se"], fitted["working_se"], atol=1e-10)
    assert compressed_qc["working_component_diagnostics"]["working_gram_evaluation"] == "compressed_projection"
    assert qc["joint12_strategy"] == "singleton_duos_and_adjusted_trios"
    for name, expected in [("joint12", {"duo_duo","duo_trio","rdr_fisher"}),
                           ("joint12_four", {"duo_duo","duo_trio","rdr_fisher","trio_rdr"}),
                           ("joint12_raw", {"duo_duo","duo_trio","rdr_fisher","trio_rdr","trio_trio"})]:
        assert set(result[name]["weights"]) == expected
        assert abs(sum(result[name]["weights"].values()) - 1) < 1e-10
        assert result[name]["working_se"] > 0
    assert abs(result["joint"]["h2"] - result["joint12_raw"]["h2"]) < 1e-12
    converged, details = estimate(db, data, families, trio, ids, y, np.empty((n,0)),
                                  [.4,.1,.5], [.4,0,0,.6], joint12=True,
                                  converged_components=True)
    audit = details["working_component_diagnostics"]["converged_components"]
    assert set(audit["fits"]) == {"rdr_fisher"}
    assert audit["fits"]["rdr_fisher"]["people"] == int(is_trio.sum())
    assert converged["joint12"]["weights"] == result["joint12"]["weights"]
    assert abs(converged["joint12"]["one_step_h2_at_same_weights"] - result["joint12"]["h2"]) < 1e-10
    assert abs(converged["existing_no_simple_he"]["h2"] - audit["fits"]["rdr_fisher"]["converged_h2"]) < 1e-10
    # An unphenotyped typed sibling still distinguishes a mixed-family
    # design from the one-typed-child experiment.
    with sqlite3.connect(db) as con:
        con.execute("update people set family=? where person=1",(family[0],))
    data, _ = read_edges(db, SimpleNamespace(ids=ids))
    assert not data["singleton_parent_design"]


def test_mixed_no_raw_trio_score_matches_separate_fit(tmp_path):
    import csv
    import json
    import sqlite3
    from snipar.rdr_power.cli import main
    from snipar.rdr_reml_grm import build
    from test_rdr import check

    # Existing generated founder-IBD fixture has siblings, duos and trios.
    check(tmp_path)
    hbd=tmp_path/"hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    grm=tmp_path/"diploid.npz"
    build(tmp_path/"gen",tmp_path/"seg",tmp_path/"mask",hbd,grm)
    base=tmp_path/"out"
    trimmed=tmp_path/"no-tt.sqlite"
    with sqlite3.connect(base) as src, sqlite3.connect(trimmed) as dest:
        src.backup(dest)
        dest.execute("delete from cross_pairs where channel=6")
    def run(database, name, *options):
        prefix=tmp_path/name
        main(["--one-step",*options,"--design",str(database),"--grm",str(grm),"--phenotypes",str(tmp_path/"ph"),
              "--trait","y","--covariates","age","--jackknife-groups","3","--out",str(prefix)],joint12=True)
        with prefix.with_suffix(".estimates.tsv").open() as stream:
            fits={r["method"]:r for r in csv.DictReader(stream,delimiter="\t")}
        qc=json.loads(prefix.with_suffix(".qc.json").read_text())
        return fits,qc
    full,qc=run(base,"full")
    reduced,other=run(trimmed,"reduced","--trio-score","omit")
    legacy,previous=run(base,"legacy","--trio-score","raw")
    alternative,alternative_qc=run(trimmed,"still_adjusted")
    w=qc["weights"]
    assert "trio_trio" not in w["joint12"]
    # This fixture has no measured sibling pair of complete trios.
    assert "trio_trio_adjusted" not in w["joint12"]
    assert "trio_trio" in previous["weights"]["joint12"]
    assert not {"trio_trio","trio_trio_adjusted"}.intersection(w["joint12_no_raw_tt"])
    assert "contrast_reml" in w["joint12_no_raw_tt"] and "joint12_raw" not in full
    assert not qc["working_component_diagnostics"]["between_trios"]["used"]
    assert qc["joint12_strategy"] == "adjusted_rdr_without_extra_trio_score"
    for field in ["h2","working_se","jackknife_se"]:
        np.testing.assert_allclose(float(full["joint12"][field]),float(alternative["joint12"][field]),atol=1e-8)
        np.testing.assert_allclose(float(full["joint12_no_raw_tt"][field]),
                                   float(legacy["joint12_no_raw_tt"][field]),atol=1e-8)
    for field in ["h2","working_se","jackknife_se","lower_95","upper_95"]:
        np.testing.assert_allclose(float(full["joint12_no_raw_tt"][field]),
                                   float(reduced["joint12"][field]),atol=2e-9,rtol=2e-9)
    assert qc["working_pilots"]["joint12"] == qc["working_pilots"]["joint12_no_raw_tt"]
    np.testing.assert_allclose(qc["jackknife_h2"]["joint12_no_raw_tt"],
                               other["jackknife_h2"]["joint12"],atol=2e-9)


def test_fixed_and_adaptive_dense_pilot_traces_and_projected_anchor(monkeypatch):
    from snipar.rdr_power import contrast as module
    from snipar.rdr_snp_ibd import fixed_operator

    rng = np.random.default_rng(12049)
    family = np.repeat(np.arange(37), [2, 3, 4, 2, 1] * 7 + [2, 3])
    family = family[rng.permutation(len(family))]
    n = len(family)
    home = np.eye(37)[family]
    x = np.column_stack((np.ones(n), rng.normal(size=n), home @ rng.normal(size=37)))
    full = rng.normal(size=(n, n))
    kin = sparse.csr_matrix(full @ full.T / n)
    y = rng.multivariate_normal(np.zeros(n), .4 * kin.toarray() + .6 * np.eye(n))
    projection = np.eye(n) - x @ np.linalg.pinv(x)
    residuals = projection @ y
    score = rng.normal(size=(n, n))
    score = (score + score.T) / n
    basis = rng.normal(size=(n, 3))
    low_rank = np.array([[.1, -.1, .2], [-.1, .03, -.2], [.2, -.2, .1]]) / n
    diagonal = sparse.diags(rng.normal(size=n), format="csr")
    scores = [Quadratic(sparse.csr_matrix(score), basis, low_rank), Quadratic(diagonal)]
    labels = ["between", "sibling"]
    weights = {"between": .15, "sibling": .23, "contrast_reml": .62}
    contrast_basis = sibling_basis(family)
    lam, modes, _ = error_modes(kin, contrast_basis, x - x.mean(axis=0))
    assert module.use_dense_pilot_traces(contrast_basis, modes, scores)
    assert not module.use_dense_pilot_traces(contrast_basis, modes, [scores[1]])

    budget = module.single_pilot_workspace(contrast_basis, modes, scores)
    modal = fit_contrast(kin, family, residuals, x, scores)
    with monkeypatch.context() as patched:
        original = module.dense_contrast_operator
        calls = []
        def lifted(*args):
            calls.append(1)
            return original(*args)
        patched.setattr(module, "dense_contrast_operator", lifted)
        fallback = fit_contrast(kin, family, residuals, x, scores, dense_budget_bytes=budget-1)
        np.testing.assert_array_equal(fallback["traces"], modal["traces"])
        assert not calls
        single = fit_contrast(kin, family, residuals, x, scores, dense_budget_bytes=budget)
        assert len(calls) == 1
        np.testing.assert_allclose(single["traces"], modal["traces"], atol=1e-11)
        np.testing.assert_allclose(single["a"], modal["a"], atol=1e-12)
        assert "fixed_pilot" not in single

    dense = fit_contrast(kin, family, residuals, x, scores, fixed_pilot=(.4, .6))
    dense_fixed = dense["fixed_pilot"]
    local = dense_fixed["dense_operator"]
    np.testing.assert_allclose(np.trace(local), 0., atol=1e-12)
    np.testing.assert_allclose(np.sum(local * kin.toarray()), 1., atol=1e-12)
    np.testing.assert_allclose(local @ x, 0., atol=1e-12)
    np.testing.assert_allclose(local @ home, 0., atol=1e-12)
    sparse_score = score + basis @ low_rank @ basis.T
    reference = projection @ (.62 * local + .15 * sparse_score + .23 * diagonal.toarray()) @ projection
    anchor = fixed_operator(x, labels, scores, weights, dense_fixed["influence"], dense_operator=local)
    assert anchor is local
    np.testing.assert_allclose(anchor, reference, rtol=1e-11, atol=1e-12)

    monkeypatch.setattr(module, "use_dense_pilot_traces", lambda *args: False)
    spectral = fit_contrast(kin, family, residuals, x, scores, fixed_pilot=(.4, .6))
    spectral_fixed = spectral["fixed_pilot"]
    for direct, modal in [(dense, spectral), (dense_fixed, spectral_fixed)]:
        np.testing.assert_allclose(direct["traces"], modal["traces"], atol=1e-11)
        np.testing.assert_allclose(direct["trace_self"], modal["trace_self"], atol=1e-13)
    np.testing.assert_allclose(spectral["a"], dense["a"], atol=1e-12)
    spectral_anchor = fixed_operator(x, labels, scores, weights, spectral_fixed["influence"])
    np.testing.assert_allclose(spectral_anchor, anchor, rtol=1e-11, atol=1e-12)

    # Force multiple stripes and a pooled identity alongside the low-rank score.
    pooled_scores = scores + [Quadratic(diagonal)]
    combinations = {2: [(0, -.75), (1, .3)]}
    slopes = spectral_fixed["influence"].weights
    unweighted = module.dense_contrast_operator(contrast_basis, modes, slopes)
    traces = module.dense_contrast_traces(unweighted, pooled_scores, combinations, stripe=8)
    modal_scores = module.mode_quadratics(contrast_basis, modes, pooled_scores, combinations)
    np.testing.assert_allclose(traces, modal_scores @ slopes, atol=1e-11)
