"""Sibling-difference likelihood and its covariance with observed segregation scores."""
import numpy as np
from scipy import linalg, sparse
from scipy.linalg import lapack

from snipar.rdr_reml_subsets import _diagonal


def sibling_basis(family):
    """One orthonormal Helmert basis per home, with columns in phenotype order."""
    order = np.argsort(family, kind="stable")
    _, sizes = np.unique(family[order], return_counts=True)
    blocks = [sparse.csr_matrix(linalg.helmert(int(n))) for n in sizes]
    return sparse.block_diag(blocks, format="csr")[:, np.argsort(order)]


def _rotate(a, qr, tau, side, trans):
    _, work, err = lapack.dormqr(side, trans, qr, tau, a, -1)
    if err:
        raise ArithmeticError(f"Invalid Householder workspace ({err})")
    out, _, err = lapack.dormqr(side, trans, qr, tau, a, int(work[0]))
    if err:
        raise ArithmeticError(f"Householder rotation failed ({err})")
    return out


def error_modes(kernel, contrasts, fixed):
    """Project out estimable within-home covariates before diagonalizing IBD."""
    diag = (contrasts @ kernel @ contrasts.T).toarray(order="F")
    norms = np.linalg.norm(fixed, axis=0)
    standardized = fixed / np.where(norms > 0, norms, 1)
    u, s, _ = linalg.svd(contrasts @ standardized, full_matrices=False)
    rank = int(np.count_nonzero(s > 1e-10))
    if len(diag) - rank < 2:
        return None
    if rank:
        (qr, tau), _ = linalg.qr(u[:, :rank], mode="raw")
        diag = _rotate(_rotate(diag, qr, tau, "L", "T"), qr, tau, "R", "N")[rank:, rank:]
    lam, modes = linalg.eigh(diag, driver="evd", overwrite_a=True, check_finite=False)
    if np.ptp(lam) < 1e-12 * max(1., np.max(np.abs(lam))):
        return None
    if rank:
        modes = _rotate(np.vstack((np.zeros((rank, len(lam))), modes)), qr, tau, "L", "N")
    return lam, modes, rank


def fit_contrast(kernel, family, residuals, x, scores):
    """Return additive variance and local cross traces with each old quadratic."""
    t = sibling_basis(family)
    if t.shape[0] < 2:
        return None
    # Center before scaling so rank is insensitive to arbitrary covariate origins.
    modes = error_modes(kernel, t, x - x.mean(axis=0))
    if modes is None:
        return None
    lam, basis, rank = modes
    z = basis.T @ (t @ residuals)
    fit = _diagonal(lam, z, np.empty((len(z), 0)), False)
    if not fit["converged"]:
        raise ValueError("Sibling-contrast REML has no verified interior solution")
    a, e = fit["theta"]
    v = a * lam + e
    weights = 1 / v**2
    centered = lam - np.average(lam, weights=weights)
    c = weights * centered / np.dot(weights, centered**2)
    # Averaged Fisher linearization at the REML solution. The normalization
    # gives c'1=0 and c'lambda=1. The modes annihilate X and home indicators.
    cross = np.zeros(len(scores))
    for start in range(0, len(c), 128):
        sl = slice(start, min(start + 128, len(c)))
        directions = t.T @ basis[:, sl]
        for j, score in enumerate(scores):
            cross[j] += score.values(directions) @ c[sl]
    return dict(a=float(a), e=float(e), traces=cross, trace_self=float(c @ c),
                rank=rank, dim=len(c), score_norm=fit["score_norm"])


def extend_gram(old, contrast):
    """Insert the fitted contrast slope before the common variance denominator."""
    n = old.shape[1] - 1
    result = np.zeros((3, n+2, n+2))
    take = [*range(n), n+1]
    for i, gram in enumerate(old):
        result[i][np.ix_(take, take)] = gram
    result[0, n, :n] = result[0, :n, n] = contrast["traces"]
    result[0, n, n] = contrast["trace_self"]
    return result
