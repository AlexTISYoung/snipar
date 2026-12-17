"""Controlled traces for the genomic likelihood of sibling contrasts."""
import numpy as np
import pytest
from scipy import sparse

from snipar.rdr_power import contrast, lanczos, stream
from snipar.rdr_power.quadratic import Quadratic


def sample(seed, n=720, covar=True):
    """One measured pair per family. Sparse and dense paths share entries."""
    rng = np.random.default_rng(seed)
    t = contrast.sibling_basis(np.repeat(np.arange(n), 2))
    x = np.ones((2 * n, 1))
    if covar:
        x = np.column_stack((x, rng.normal(size=(2 * n, 2))))
    a = rng.uniform(0.38, 0.62, size=n)
    shared = rng.normal(0.0, 0.008, size=n - 1)
    k = sparse.diags((shared, a, shared), (-1, 0, 1)).tocsr()
    z = np.linalg.cholesky((0.65 * k + 0.35 * sparse.eye(n)).toarray()) @ rng.normal(size=n)
    y = t.T @ z
    i = np.arange(n - 1) * 2
    j = i + 2
    c = np.arange(n - 1, dtype=np.int64) % 6 + 1
    v = rng.normal(size=n - 1) * 0.6 + shared
    den = np.ones(7)
    den[1:] = np.arange(1, 7) * 2.0
    basis = rng.standard_normal((n * 2, 3)) * 0.1
    other = {0: Quadratic((t.T @ sparse.diags(a - a.mean()) @ t).tocsr(), basis, np.eye(3) * 0.05)}
    return t, x, y, k, i, j, c, v, den, other


def both(seed=5, covar=True):
    t, x, y, k, i, j, c, v, den, other = sample(seed, covar=covar)
    n = len(y) // 2
    channels = [1, 2, 3, 4, 5, 6]
    available = [0] + channels
    a = np.zeros((n, n))
    ct = t.T.tocsr()
    stream._add_signed(i, j, c, v, ct.indptr, ct.indices, ct.data, a)
    parts = lanczos.SparseContrasts(t)
    for flag in channels:
        use = c == flag
        for sl in np.array_split(np.flatnonzero(use), 7):
            parts.add(i[sl], j[sl], v[sl], flag)
    exact = stream._contrast_result(t, x, y, a, k.toarray(order="F"), other, channels, available, den)
    results = []
    for packed, matrix in [(a, k.toarray(order="F")), (parts, k.copy())]:
        out = lanczos.evaluate(t, x, y, packed, matrix, other, channels, available, den, lanczos.Settings())
        results.append(out)
    return exact, results


@pytest.mark.parametrize("covar", [True, False])
def test_projected_solver(covar):
    exact, results = both(covar=covar)
    for name in ("a", "e", "traces", "trace_self", "curvature_se"):
        np.testing.assert_allclose(results[0][name], results[1][name], atol=2.0e-9)
    for got in results:
        assert got["rank"] == (2 if covar else 0)
        assert got["score_norm"] < 1.0e-7
        assert abs(got["a"] - exact["a"]) < 0.03 * got["curvature_se"]
        assert abs(got["trace_self"] / exact["trace_self"] - 1) < 0.005
        np.testing.assert_allclose(got["traces"], exact["traces"], atol=0.008, rtol=0.02)


def test_sparse_projection():
    t, x, y, _, i, j, _, v, _, _ = sample(959, n=147)
    parts = lanczos.SparseContrasts(t)
    for ix in np.array_split(np.arange(len(v)), 14):
        parts.add(i[ix], j[ix], v[ix])
    k = sparse.csr_matrix((v, (i, j)), shape=(len(y), len(y)))
    np.testing.assert_allclose(parts.release(0).toarray(), (t @ (k + k.T) @ t.T).toarray(), atol=1.0e-13)
    assert not parts.release(0).nnz



@pytest.mark.parametrize("lo,hi", [(1., 2.), (.01, .8), (-.2, .3)])
@pytest.mark.parametrize("v0,v1", [(1., 1.e-10), (1.e-10, 1.), (.5, .5)])
def test_exact_contrast_slope_and_curvature_at_both_spectral_endpoints(lo, hi, v0, v1):
    # For two eigenvalues the endpoint variances are the two mean squares.
    # This is also an independent closed-form check of the REML covariance.
    sizes = np.array([37, 41])
    lam = np.repeat([lo, hi], sizes)
    var = np.array([v0, v1])
    z = np.sqrt(np.repeat(var, sizes))
    transform = np.array([[-1., 1.], [hi, -lo]]) / (hi - lo)
    expected = transform @ np.diag(2. * var**2 / sizes) @ transform.T
    fit, w = contrast.fit_rotated(lam, z)
    assert fit["converged"] and fit["score_norm"] < 1.e-8
    np.testing.assert_allclose(fit["theta"], transform @ var, atol=1.e-12, rtol=1.e-12)
    np.testing.assert_allclose(fit["covariance"], expected, rtol=1.e-10, atol=1.e-19)
    np.testing.assert_allclose(fit["se_a"], np.sqrt(expected[0, 0]), rtol=1.e-10)
    np.testing.assert_allclose(w, np.repeat(transform[0] / sizes, sizes), rtol=1.e-10)
    np.testing.assert_allclose([w.sum(), w @ lam, w @ (z*z)], [0., 1., fit["theta"][0]], atol=1.e-11)


@pytest.mark.parametrize("zero", [0., 1.])
def test_contrast_does_not_accept_a_genuinely_singular_endpoint(zero):
    lam = np.repeat([0., .4, 1.], [6, 9, 8])
    with pytest.raises(ValueError, match="singular covariance boundary"):
        contrast.fit_rotated(lam, (lam != zero).astype(float))


def test_exact_contrast_rejects_nonfinite_data():
    with pytest.raises(ValueError, match="Non-finite"):
        contrast.fit_rotated(np.array([0., .1, .2]), np.array([1., np.nan, 0.]))


def test_contrast_weights_and_curvature_agree_with_direct_likelihood():
    rng = np.random.default_rng(1004145)
    lam = rng.uniform(-.05, 1., 180)
    z = rng.normal(size=len(lam)) * np.sqrt(.58 * lam + .45)
    fit, w = contrast.fit_rotated(lam, z)
    k = np.stack((lam, np.ones_like(lam)))
    v = fit["theta"] @ k
    assert v.min() > .1
    observed = .5 * (k * ((2 * z**2 / v - 1) / v**2)) @ k.T
    np.testing.assert_allclose(fit["covariance"], np.linalg.inv(observed), rtol=1.e-10)
    np.testing.assert_allclose([w @ lam, w.sum(), w @ (z*z)], [1., 0., fit["theta"][0]], atol=1.e-11)
    np.testing.assert_allclose(fit["nll"], .5 * np.log(v).sum(), atol=1.e-11)


def test_curvature_profile_against_diagonal():
    from snipar.rdr_reml_subsets import _diagonal

    rng = np.random.default_rng(314)
    lam = rng.uniform(0.3, 0.7, size=400)
    y = np.sqrt(0.45 * lam + 0.55) * rng.normal(size=len(lam))
    v = _diagonal(lam, y, np.empty((len(y), 0)), False)
    z = lam - lam.mean()
    t, scale, se, grad = lanczos._profile(
        np.stack([z, z]), np.stack([y * y, np.ones(len(y))]), (-1.0 / max(z), -1.0 / min(z)), z @ z, len(y)
    )
    assert v["converged"]
    assert grad < 1.0e-6
    np.testing.assert_allclose([t * scale, se], [v["theta"][0], v["se_a"]], atol=2.0e-8)


@pytest.mark.parametrize("permanent", [False, True])
def test_lanczos_retry_does_not_truncate_the_profile(monkeypatch, permanent):
    normal = lanczos.eigsh
    calls = []

    def fail_small(*args, **kwargs):
        assert lanczos._arpack_lock.locked()
        if kwargs["which"] == "SA":
            calls.append(kwargs.get("maxiter"))
            if permanent or kwargs.get("maxiter") is None:
                raise lanczos.ArpackNoConvergence("forced for test", np.empty(0), np.empty((0, 0)))
        return normal(*args, **kwargs)

    monkeypatch.setattr(lanczos, "eigsh", fail_small)
    exact, estimates = both(seed=5)
    assert len(calls) == 4 and calls[0] is None and calls[1] > 0
    for result in estimates:
        assert result["spectral_solver"] == ("small_exact_after_retry" if permanent else "arpack_retry")
        np.testing.assert_allclose(result["a"], exact["a"], atol=0.002)


def test_spectrum_retry_never_densifies_large_contrasts(monkeypatch):
    def fail(*args, **kwargs):
        raise lanczos.ArpackNoConvergence("forced for test", np.empty(0), np.empty((0, 0)))

    n = 1025
    t = contrast.sibling_basis(np.repeat(np.arange(n), 2))
    x = np.ones((2*n, 1))
    y = np.ones(2*n)
    reduced = sparse.diags(np.linspace(0.4, 0.6, n), format="csr")
    monkeypatch.setattr(lanczos, "eigsh", fail)
    with pytest.raises(ArithmeticError, match="after retry"):
        lanczos.evaluate(t, x, y, None, reduced, {}, [], [], [], lanczos.Settings())


@pytest.mark.parametrize("dense", [False, True])
def test_explicit_origin_contrast_same_probes_and_overlapping_scores(dense):
    """A separate parental-origin score can share entries with the pooled score."""
    t, x, y, k, i, j, _, v, _, other = sample(5, n=384)
    family = np.repeat(np.arange(k.shape[0]), 2)
    kin = (t.T @ k @ t).tocsr()
    z = sparse.csr_matrix((v, (i, j)), shape=kin.shape)
    signed = Quadratic((z + z.T).tocsr())
    mix = Quadratic(signed.matrix - .3 * other[0].matrix,
                    other[0].basis, -.3 * other[0].correction)
    scores = [other[0], signed, mix]
    settings = lanczos.Settings()
    if dense:
        kin = kin.toarray()
    result, note = contrast.fit_origin_contrast(kin, family, y, x, scores, {}, settings)
    expected = lanczos.evaluate(t, x, y, None, k.copy(), dict(enumerate(scores)),
                                (), [0, 1, 2], {}, settings)
    assert note["used"] == "controlled_lanczos"
    assert note["storage"] == ("dense" if dense else "csr")
    for field in ("a", "e", "traces", "trace_self"):
        np.testing.assert_allclose(result[field], expected[field], atol=1e-8)
    np.testing.assert_allclose(result["traces"][2],
                               result["traces"][1] - .3 * result["traces"][0], atol=1e-9)
