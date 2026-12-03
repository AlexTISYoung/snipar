"""Compare the fitted Schur likelihood and every component SE to full dense REML."""
import numpy as np
from scipy import linalg

from snipar.rdr_mixed_likelihood import MixedLikelihood


def derivative(fn, theta, step=2e-5):
    delta = np.diag(step * (1 + abs(theta)))
    return np.stack(
        [(fn(theta + d) - fn(theta - d)) / (2 * d[j]) for j, d in enumerate(delta)], axis=-1
    )


def dense_score(theta, kernels, x, y):
    v = np.einsum("k,kij->ij", theta, kernels)
    vi = np.linalg.inv(v)
    vx = vi @ x
    p = vi - vx @ np.linalg.solve(x.T @ vx, vx.T)
    py = p @ y
    return 0.5 * (np.einsum("ij,kji->k", p, kernels) - np.einsum("i,kij,j->k", py, kernels, py))


def dense_nll(theta, kernels, x, y):
    v = np.einsum("k,kij->ij", theta, kernels)
    L = linalg.cho_factor(v)
    solved = linalg.cho_solve(L, np.column_stack([y, x]))
    g = x.T @ solved[:, 1:]
    h = x.T @ solved[:, 0]
    return 0.5 * (
        2 * np.log(L[0].diagonal()).sum()
        + np.linalg.slogdet(g)[1]
        + y @ solved[:, 0]
        - h @ np.linalg.solve(g, h)
    )


def test_mixed_restricted_likelihood():
    rng = np.random.default_rng(7114)
    d, m, p = 140, 48, 2
    lam = np.linspace(0.2, 0.83, d)
    child = rng.normal(size=(m, d + m + 5)) / np.sqrt(d + m + 5)
    parent = 0.4 * child + 0.6 * rng.normal(size=child.shape) / np.sqrt(child.shape[1])
    contrasts = np.zeros((d, d + m + 5))
    contrasts[:, :d] = np.diag(np.sqrt(lam))
    dr = contrasts @ child.T
    dc = contrasts @ parent.T
    rm = child @ child.T
    bm = parent @ parent.T
    cm = child @ parent.T + parent @ child.T
    R = np.block([[np.diag(lam), dr], [dr.T, rm]])
    B = np.pad(bm, ((d, 0), (d, 0)))
    C = np.block([[np.zeros((d, d)), dc], [dc.T, cm]])
    kernels = np.array([R, B, C, np.eye(d + m)])
    truth = np.array([0.45, 0.20, 0.13, 0.55])
    traits = rng.multivariate_normal(
        np.zeros(m + d), np.einsum("k,kij->ij", truth, kernels), size=4
    )
    for j, y in enumerate(traits):
        home = j >= 2
        hm = np.diag(rng.uniform(0.5, 3, size=m))
        k = np.concatenate([kernels, np.pad(hm, ((d, 0), (d, 0)))[None, :, :]]) if home else kernels
        xc = np.zeros((d, p)) if j % 2 == 0 else rng.normal(size=(d, p))
        xm = np.column_stack([np.ones(m), rng.normal(size=m)])
        x = np.vstack([xc, xm])
        inputs = dict(
            lam=lam, DR=dr, DC=dc, Rm=rm, Bm=bm, Cm=cm, Xc=xc, Xm=xm, Hm=hm if home else None
        )
        fit = MixedLikelihood(**inputs)
        exact = MixedLikelihood(**inputs, series_order=0)
        shape = np.array([0.6, 0.05, 0.1] + ([0.02] if home else []))
        args = y[:d], y[d:]
        result = fit.evaluate(shape, *args)
        direct = exact.evaluate(shape, *args)
        for value, reference in zip(result, direct):
            np.testing.assert_allclose(value, reference, atol=2e-10)
        numerical = derivative(lambda t: fit.evaluate(t, *args)[0], shape)
        np.testing.assert_allclose(result[1], numerical, atol=1e-7)
        second = shape * np.array([1.7, 0.2, -0.3] + ([1.2] if home else []))
        other = fit.evaluate(second, *args)

        def original(s, est):
            return est[2] * np.r_[s[:3], 1 - fit.center * s[0], s[3:]]

        observed = other[0] - result[0]
        expected = dense_nll(original(second, other), k, x, y) - dense_nll(
            original(shape, result), k, x, y
        )
        np.testing.assert_allclose(observed, expected, atol=1e-9)
        out = fit.fit(*args)
        assert out["converged"]
        raw_hessian = derivative(lambda t: dense_score(t, k, x, y), out["theta"])
        np.testing.assert_allclose(
            out["covariance"], np.linalg.inv(raw_hessian), rtol=3e-6, atol=1e-7
        )
        # Duplicated home/parent kernel must not produce a finite reported fit.
        if home:
            from numpy.testing import assert_raises_regex

            with assert_raises_regex(ValueError, "cannot identify"):
                MixedLikelihood(**dict(inputs, Hm=bm.copy()))
