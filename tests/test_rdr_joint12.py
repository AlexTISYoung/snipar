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
