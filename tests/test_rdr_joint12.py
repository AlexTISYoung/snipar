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
    assert qc["joint12_strategy"] == "singleton_duos_and_adjusted_trios"
    for name, expected in [("joint12", {"duo_duo","duo_trio","rdr_fisher"}),
                           ("joint12_four", {"duo_duo","duo_trio","rdr_fisher","trio_rdr"}),
                           ("joint12_raw", {"duo_duo","duo_trio","rdr_fisher","trio_rdr","trio_trio"})]:
        assert set(result[name]["weights"]) == expected
        assert abs(sum(result[name]["weights"].values()) - 1) < 1e-10
        assert result[name]["working_se"] > 0
    assert abs(result["joint"]["h2"] - result["joint12_raw"]["h2"]) < 1e-12
    # An unphenotyped typed sibling still distinguishes a mixed-family
    # design from the one-typed-child experiment.
    with sqlite3.connect(db) as con:
        con.execute("update people set family=? where person=1",(family[0],))
    data, _ = read_edges(db, SimpleNamespace(ids=ids))
    assert not data["singleton_parent_design"]
