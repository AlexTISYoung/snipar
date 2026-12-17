"""Sibling-difference likelihood and its covariance with observed segregation scores."""
import numpy as np
from scipy import linalg, sparse
from scipy.linalg import lapack

from snipar.rdr_reml_subsets import _diagonal_modes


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
    return projected_error_modes(diag, contrasts, fixed)


def fixed_space(contrasts, fixed):
    """Orthonormal span of estimable contrasts of centered covariates."""
    norms = np.linalg.norm(fixed, axis=0)
    standardized = fixed / np.where(norms > 0, norms, 1)
    u, s, _ = linalg.svd(contrasts @ standardized, full_matrices=False)
    return u[:, s > 1e-10]


def projected_error_modes(diag, contrasts, fixed, *, fixed_basis=None):
    """Diagonalize a precomputed T K T' on the residual contrast space."""
    u = fixed_space(contrasts, fixed) if fixed_basis is None else fixed_basis
    rank = u.shape[1]
    if len(diag) - rank < 2:
        return None
    if rank:
        (qr, tau), _ = linalg.qr(u[:, :rank], mode="raw")
        diag = _rotate(_rotate(diag, qr, tau, "L", "T"), qr, tau, "R", "N")[rank:, rank:]
    # Divide-and-conquer requires > INT32_MAX workspace entries at
    # about 32k contrasts on LP64 LAPACK. Use the low-workspace driver.
    driver = "evd" if 2 * len(diag)**2 + 6 * len(diag) + 1 <= np.iinfo(np.int32).max else "evr"
    lam, modes = linalg.eigh(diag, driver=driver, overwrite_a=True, check_finite=False)
    if np.ptp(lam) < 1e-12 * max(1., np.max(np.abs(lam))):
        return None
    if rank:
        modes = _rotate(np.vstack((np.zeros((rank, len(lam))), modes)), qr, tau, "L", "N")
    return lam, modes, rank


def mode_quadratics(contrasts, vectors, scores, combinations=None, *, block_size=64):
    """Diagonal of each projected score in the IBD eigenbasis.

    Work on one triangle of sparse symmetric forms. Complete-trio scores with
    dense support on a small subcohort use dense multiplication on that
    subcohort. Optional pooled-score identities map an output index to a list
    of (source index, coefficient) pairs. They must reference directly
    evaluated scores.
    """
    combinations = {} if combinations is None else combinations
    prepared = []
    for j, score in enumerate(scores):
        if j in combinations:
            continue
        a = score.matrix.tocsr()
        active = np.flatnonzero(np.diff(a.indptr))
        if 64 <= len(active) <= 2400 and a.nnz > .25 * len(active)**2:
            matrix = a[active][:, active].toarray()
        else:
            active = None
            matrix = sparse.triu(a + a.T, k=1, format="csr")
            matrix.setdiag(a.diagonal())
            matrix.eliminate_zeros()
        prepared.append((j, active, matrix, score))
    result = np.empty((len(scores), vectors.shape[1]))
    for start in range(0, vectors.shape[1], block_size):
        sl = slice(start, min(start + block_size, vectors.shape[1]))
        directions = np.ascontiguousarray(contrasts.T @ vectors[:, sl])
        for j, active, matrix, score in prepared:
            z = directions if active is None else directions[active]
            result[j, sl] = np.einsum("ij,ij->j", z, matrix @ z)
            if score.basis is not None:
                b = score.basis.T @ directions
                result[j, sl] += np.einsum("ij,ij->j", b, score.correction @ b)
    for j, pieces in combinations.items():
        if any(i in combinations for i, _ in pieces):
            raise ValueError("Pooled score identities must reference directly evaluated scores")
        result[j] = sum(factor * result[i] for i, factor in pieces)
    return result


def use_dense_pilot_traces(contrasts, modes, scores, combinations=None):
    """Choose exact roster traces for dense score banks in a two-pilot fit.

    Mode application visits each stored score entry once per mode. The dense
    route incurs one extra contrast-space matrix product, since the fixed
    operator is needed for the joint fit either way. Allow four sparse
    multiply/add pairs per dense BLAS workload unit and account for writing
    both roster matrices. This crossover affects runtime only.
    """
    n_contrasts, n_people = contrasts.shape
    n_modes = modes.shape[1]
    omitted = combinations or {}
    nonzeros = sum(score.matrix.nnz for j, score in enumerate(scores) if j not in omitted)
    return 4 * nonzeros * n_modes >= n_contrasts**2 * n_modes + 2 * n_people**2


def single_pilot_workspace(contrasts, modes, scores):
    """Conservative extra bytes to lift one fitted slope and scan its score bank."""
    k, n = contrasts.shape
    width = min(192, n)
    rank = max((s.basis.shape[1] for s in scores if s.basis is not None), default=0)
    # Spectral core, transpose temporaries, roster operator, CSR/COO scan stripe,
    # and the largest low-rank correction. Existing bank and modes are excluded.
    elements = k * modes.shape[1] + k*k + 2*n*k + n*n
    elements += 8*width*n + 2*n*rank + 2*rank*rank
    return 8 * elements


def dense_contrast_operator(contrasts, modes, weights):
    """Lift the spectral slope into measured-offspring coordinates."""
    core = (modes * weights) @ modes.T
    half = contrasts.T @ core
    del core
    # The core is symmetric, so this orientation produces the same operator
    # while keeping the result row-contiguous for the subsequent score scan.
    return contrasts.T @ half.T


def dense_contrast_traces(operator, scores, combinations=None, *, stripe=192):
    """Frobenius products with the sparse and low-rank parts of each score."""
    combinations = combinations or {}
    traces = np.empty(len(scores))
    for j, score in enumerate(scores):
        if j in combinations:
            continue
        value = 0.0
        for start in range(0, len(operator), stripe):
            block = score.matrix[start:start + stripe].tocoo()
            value += block.data @ operator[start + block.row, block.col]
        if score.basis is not None:
            cross = score.basis.T @ (operator @ score.basis)
            value += np.sum(score.correction * cross)
        traces[j] = value
    for j, pieces in combinations.items():
        if any(i in combinations for i, _ in pieces):
            raise ValueError("Pooled score identities must reference directly evaluated scores")
        traces[j] = sum(factor * traces[i] for i, factor in pieces)
    return traces


def fit_modes(t, residuals, lam, basis):
    """REML and Fisher derivative on the residual contrast space."""
    z = basis.T @ (t @ residuals)
    return fit_rotated(lam, z)


def _mode_slope(lam, v):
    """Fisher slope with zero intercept response and unit additive response."""
    # If one mode has almost all the precision, subtract its eigenvalue
    # before centering. Centering the raw values can erase its contribution.
    j = np.argmin(v)
    precision = (v[j] / v)**2
    delta = lam - lam[j]
    centered = delta - np.average(delta, weights=precision)
    return (precision * centered) / np.dot(precision, centered**2)


def fit_rotated(lam, z):
    """Fit the diagonal likelihood in already rotated coordinates."""
    fit, v = _diagonal_modes(lam, z)
    if not fit["converged"]:
        raise ValueError("Sibling-contrast REML has no verified interior solution")
    return fit, _mode_slope(lam, v)


def pilot_slope(lam, fixed_pilot):
    pilot_a, pilot_e = fixed_pilot
    pilot_v = pilot_a * lam + pilot_e
    if np.any(pilot_v <= 0):
        raise ValueError("Fixed sibling-contrast pilot has nonpositive covariance")
    return _mode_slope(lam, pilot_v)


def fit_contrast(kernel, family, residuals, x, scores, combinations=None, *, accelerated=False, retain_influence=False,
                 fixed_pilot=None, dense_budget_bytes=0):
    """Return additive variance and local cross traces with each old quadratic."""
    t = sibling_basis(family)
    if t.shape[0] < 2:
        return None
    # Center before scaling so rank is insensitive to arbitrary covariate origins.
    modes = error_modes(kernel, t, x - x.mean(axis=0))
    if modes is None:
        return None
    lam, basis, rank = modes
    fit, c = fit_modes(t, residuals, lam, basis)
    a, e = fit["theta"]
    # Averaged Fisher linearization at the REML solution. The normalization
    # gives c'1=0 and c'lambda=1. The modes annihilate X and home indicators.
    dense_pilots = fixed_pilot is not None and use_dense_pilot_traces(t, basis, scores, combinations)
    cross = None
    if dense_pilots:
        # Release this pilot's roster matrix before allocating the fixed one.
        cross = dense_contrast_traces(dense_contrast_operator(t, basis, c), scores, combinations)
    elif (fixed_pilot is None and dense_budget_bytes > 0
          and use_dense_pilot_traces(t, basis, scores, combinations)):
        from snipar.resources import reserve_dense_workspace
        with reserve_dense_workspace(single_pilot_workspace(t, basis, scores), dense_budget_bytes) as granted:
            if granted:
                try:
                    cross = dense_contrast_traces(dense_contrast_operator(t, basis, c), scores, combinations)
                except MemoryError:
                    pass
    if cross is None and (accelerated or combinations is not None or fixed_pilot is not None):
        mode_scores = mode_quadratics(t, basis, scores, combinations)
        cross = mode_scores @ c
    elif cross is None:
        # Keep the original evaluation and accumulation order for pooled-only fits.
        cross = np.zeros(len(scores))
        for start in range(0, len(c), 128):
            sl = slice(start, min(start + 128, len(c)))
            directions = t.T @ basis[:, sl]
            for j, score in enumerate(scores):
                cross[j] += score.values(directions) @ c[sl]
    result = dict(a=float(a), e=float(e), traces=cross, trace_self=float(c @ c),
                  rank=rank, dim=len(c), score_norm=fit["score_norm"])
    if fixed_pilot is not None:
        from .working_ibd import ContrastInfluence
        slope = pilot_slope(lam, fixed_pilot)
        pilot = dict(trace_self=float(slope @ slope), influence=ContrastInfluence(t, basis, slope))
        if dense_pilots:
            operator = dense_contrast_operator(t, basis, slope)
            pilot["traces"] = dense_contrast_traces(operator, scores, combinations)
            # The caller will add the remaining weighted scores to this matrix in place.
            pilot["dense_operator"] = operator
        else:
            pilot["traces"] = mode_scores @ slope
        result["fixed_pilot"] = pilot
    if retain_influence:
        from .working_ibd import ContrastInfluence
        result["influence"] = ContrastInfluence(t, basis, c)
    return result


def fit_origin_contrast(kernel, family, residuals, x, scores, combinations, request, **options):
    """Apply the pooled solver policy to explicit parental-origin scores.

    Unlike packed channels, several origin matrices may contribute on one
    pair. Evaluate their individual cross-traces with the same probes.
    """
    from . import contrast_plan, lanczos

    t = sibling_basis(family)
    u = fixed_space(t, x - x.mean(axis=0))
    pairs = sum(score.matrix.nnz for score in scores) // 2
    nnz = kernel.nnz if sparse.issparse(kernel) else kernel.size
    plan = contrast_plan.choose(t.shape[0], u.shape[1], pairs, nnz, request=request)

    def exact():
        return fit_contrast(kernel, family, residuals, x, scores, combinations,
                            accelerated=True, **options)

    def iterative(settings):
        reduced = t @ kernel @ t.T
        if plan.sparse:
            reduced = sparse.csr_matrix(reduced)
        elif sparse.issparse(reduced):
            reduced = reduced.toarray(order="F")
        else:
            reduced = np.asfortranarray(reduced)
        other = dict(enumerate(scores))
        return lanczos.evaluate(t, x, residuals, None, reduced, other, (), list(other), {},
                                settings, fixed_basis=u)

    return contrast_plan.solve(plan, exact, iterative)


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
