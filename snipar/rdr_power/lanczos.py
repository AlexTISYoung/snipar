"""Controlled Lanczos products for the pooled sibling-contrast likelihood.

Use the same variance parameters as the exact fit. Approximate only the
likelihood and cross-traces of its fitted derivative. These functions do
not operate on a sample of families or a truncated IBD graph.
"""
from dataclasses import dataclass

import numpy as np
from scipy import linalg, sparse
from scipy.optimize import brentq
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh

from .working_ibd import _arpack_lock


@dataclass(frozen=True)
class Settings:
    depth: int = 16
    probes: int = 64
    seed: int = 781

    def __post_init__(self):
        if self.depth < 8 or self.probes < 16 or self.seed < 0:
            raise ValueError("Use at least 8 Lanczos steps, 16 probes and a nonnegative seed")


class DiagnosticError(ArithmeticError):
    """A split-probe or half-depth check requires more numerical work."""

    def __init__(self, depth, probes):
        self.issue = "both" if depth and probes else ("depth" if depth else "probes")
        super().__init__(f"Lanczos diagnostic too large ({self.issue}). "
                         "Increase depth and probes or use the exact fit")


class SparseContrasts:
    """Accumulate projected upper-triangle observations on a sparse roster.

    Keep at most one partial sum at each level. The symmetric sum after
    projection is valid also when the observed order differs from that of
    the sibling contrasts. The IBD entries use channel 0.
    """

    def __init__(self, t):
        self.t = t
        self.use = np.diff(t.tocsc().indptr) > 0
        self.levels = [[] for _ in range(7)]

    def add(self, i, j, value, channel=0):
        selected = self.use[i] & self.use[j] & (value != 0)
        if not selected.any():
            return
        n = len(self.use)
        row, col = i[selected], j[selected]
        z = sparse.csr_matrix((value[selected], (row, col)), shape=(n, n))
        a = (self.t @ z @ self.t.T).tocsr()
        if not a.nnz:
            return
        levels = self.levels[channel]
        for pos, part in enumerate(levels):
            if part is None:
                levels[pos] = a
                return
            a = a + part
            levels[pos] = None
        levels.append(a)

    def release(self, channel):
        result = self.matrix(channel)
        self.levels[channel] = []
        return result

    def matrix(self, channel):
        """Combine one channel without consuming it, allowing exact recovery."""
        n = self.t.shape[0]
        out = sparse.csr_matrix((n, n))
        for part in self.levels[channel]:
            if part is not None:
                out = out + part
        out = (out + out.T).tocsr()
        out.eliminate_zeros()
        return out


def _inner(a, b):
    if sparse.issparse(a):
        if sparse.issparse(b):
            return float(a.multiply(b).sum())
        v = a.tocoo()
        return float(v.data @ b[v.row, v.col])
    return float(np.einsum("ij,ij->", a, b))


def _nodes(alpha, beta, norms):
    p, depth = alpha.shape
    nodes = np.empty_like(alpha)
    mass = np.empty_like(alpha)
    coeff = np.empty((p, depth, depth))
    for j in range(p):
        x, v = linalg.eigh_tridiagonal(alpha[j], beta[j])
        nodes[j] = x
        mass[j] = (v[0] * norms[j]) ** 2
        coeff[j] = v * (v[0] * norms[j])
    return nodes, mass, coeff


def _quadrature(operator, initial, depth):
    """Each column generates its own recurrence. Share matrix products."""
    norm = np.linalg.norm(initial, axis=0)
    if not np.all(norm > 0):
        raise ArithmeticError("Zero residual direction in Lanczos calculation. Use the exact fit")
    q = initial / norm
    previous = np.zeros_like(q)
    n = initial.shape[1]
    beta = np.zeros(n)
    steps = []
    alpha = np.empty((n, depth))
    off = np.empty((n, depth - 1))
    for j in range(depth):
        steps.append(q)
        a = operator @ q - previous * beta
        alpha[:, j] = np.einsum("ij,ij->j", a, q)
        if j == depth - 1:
            break
        a -= q * alpha[:, j]
        beta = np.linalg.norm(a, axis=0)
        finished = beta <= 32 * np.finfo(float).eps * np.maximum(1.0, abs(alpha[:, j]))
        beta[finished] = 0.0
        a[:, finished] = 0.0
        off[:, j] = beta
        previous, q = q, a / np.where(finished, 1.0, beta)
    m = depth // 2
    return (steps, _nodes(alpha, off, norm), _nodes(alpha[:, :m], off[:, : m - 1], norm)[:2])


def _profile(nodes, masses, bounds, second, df):
    """Profile the scale at each signed shape. Control tr(B) and tr(B^2)."""
    yz, y2 = nodes[0], masses[0]
    x = nodes[1:].ravel()
    w = masses[1:].ravel() / (len(nodes) - 1)
    lo, hi = bounds
    grid = np.unique(
        np.r_[np.linspace(0.001, 0.999, 41), np.logspace(-7, -2, 9), 1.0 - np.logspace(-7, -2, 9)]
    )
    grid = np.unique(np.r_[lo + (hi - lo) * grid, 0.0])

    def terms(t):
        h = 1.0 / (1.0 + t * yz)
        y0 = y2 @ h
        slope = (y2 @ (yz * h * h)) / y0
        r = t * x
        loss = w @ (np.log1p(r) - r + 0.5 * r * r) - 0.5 * t * t * second + df * np.log(y0 / df)
        grad = w @ (x * r * r / (1.0 + r)) - t * second - df * slope
        return 0.5 * loss, 0.5 * grad, y0 / df, slope

    vals, grad, _, _ = np.array([terms(t) for t in grid]).T
    if not np.isfinite(vals + grad).all():
        raise ArithmeticError("Unstable Lanczos spectral limits. Use the exact sibling contrast")
    idx = np.flatnonzero((grad[:-1] <= 0) & (grad[1:] >= 0))
    if not len(idx):
        raise ArithmeticError("No verified interior Lanczos solution. Use the exact sibling contrast")
    roots = [brentq(lambda t: terms(t)[1], grid[j], grid[j + 1]) for j in idx]
    t = min(roots, key=lambda a: terms(a)[0])
    val, gradient, scale, slope = terms(t)
    if val >= min(vals[0], vals[-1]) or min(1.0 - t / lo, 1.0 - t / hi) < 1.0e-5:
        raise ArithmeticError("Contrast solution near a singular boundary. Use the exact fit")
    h = 1.0 / (1.0 + t * yz)
    curvature = 0.5 * (
        w @ (x * x * (1.0 - 1.0 / (1.0 + t * x) ** 2))
        - second
        + df * (2.0 * (y2 @ (yz * yz * h**3)) / (df * scale) - slope**2)
    )
    if not curvature > 0:
        raise ArithmeticError("Nonpositive contrast curvature. Use the exact fit")
    se = scale * np.sqrt(2.0 * t * t / df + (1.0 - t * slope) ** 2 / curvature)
    return t, scale, se, abs(gradient) / np.sqrt(curvature)


class _Derivative:
    """Matrix function of centered projected IBD, with two exact controls."""

    def __init__(self, kin, u, x, w, steps, vectors, probes, second, t):
        n = len(u) - u.shape[1]
        self.kin = kin
        self.u = u
        self.ku = kin @ u
        self.uku = u.T @ self.ku
        d = 1.0 / (1.0 + t * x) ** 2
        mean = lambda a: np.sum(w * a) / len(w)
        i0 = mean(d - (1.0 - 2.0 * t * x + 3.0 * t * t * x * x)) + n + 3.0 * t * t * second
        i1 = mean(x * d - (x - 2.0 * t * x * x)) - 2.0 * t * second
        i2 = mean(x * x * (d - 1.0)) + second
        if i0 <= 0 or i0 * i2 <= i1 * i1:
            raise ArithmeticError("Unidentified contrast slope. Check IBD variation or use the exact fit")
        mu = i1 / i0
        scale = i2 - i1 * mu
        c = (x - mu) * d / scale
        self.c0 = a = -mu / scale
        self.c1 = b = (1.0 + 2.0 * t * mu) / scale
        quadratic = b * b + 2.0 * a * (-2.0 * t - 3.0 * mu * t * t) / scale
        self.norm = (
            mean(c * c - (a * a + 2 * a * b * x + quadratic * x * x)) + n * a * a + quadratic * second
        )
        if not self.norm > 0:
            raise ArithmeticError(
                "Nonpositive contrast norm. Increase the probe count or use the exact fit"
            )
        # Multiply each small matrix function by its starting vector,
        # then recover the residual actions in the original coordinates.
        coeff = np.einsum("pkj,pj->kp", vectors, c - a - b * x)
        residual = np.zeros_like(probes)
        for row, step in zip(coeff, steps):
            residual += step[:, 1:] * row
        residual -= u @ (u.T @ residual)
        self.z = probes
        self.residual = residual / probes.shape[1]

    def trace(self, m, basis=None, correction=None):
        """tr(C M) for a sparse projected score with a low-rank correction."""
        u, a, ku = self.u, self.kin, self.ku
        mu = m @ u
        tr = m.diagonal().sum() - _inner(mu, u)
        prod = _inner(m, a) - 2.0 * _inner(mu, ku) + _inner(u.T @ mu, self.uku)
        value = self.c0 * tr + self.c1 * prod + _inner(m @ self.z, self.residual)
        if basis is not None:
            v = basis - u @ (u.T @ basis)
            small = self.c0 * (v.T @ v) + self.c1 * (v.T @ (a @ v))
            small += (v.T @ self.z) @ (self.residual.T @ v)
            value += _inner(small, correction)
        return value

    def channel_traces(self, packed):
        """Lift all six cross-family products a strip at a time."""
        from .stream import _contrast_traces

        u = self.u
        j = self.c0 * 0.5 * u + self.c1 * (self.ku - 0.5 * u @ self.uku)
        left = np.column_stack((u, -j, self.residual, 0.5 * self.z))
        right = np.column_stack((-j, u, 0.5 * self.z, self.residual))
        raw = np.zeros(7)
        for start in range(0, len(packed), 192):
            sl = slice(start, start + 192)
            slab = self.c1 * self.kin[sl] + left[sl] @ right.T
            # The c0 I term has no cross-family entries.
            _contrast_traces(start, np.ascontiguousarray(slab), packed, raw)
        return raw


def evaluate(t, fixed, y, packed, reduced, other, channels, available, denominators, settings,
             *, fixed_basis=None, blocks=None):
    """Return the same joint-fit inputs as the spectral reference.

    Restore the uncentered diagonal even on a failed diagnostic. The caller
    may repeat the fit with more work or switch to the exact likelihood.
    """
    from .contrast import fixed_space

    u = fixed_space(t, fixed - fixed.mean(axis=0)) if fixed_basis is None else fixed_basis
    original = reduced.diagonal().copy()
    try:
        return _evaluate(t, y, packed, reduced, other, channels, available, denominators, settings, u, blocks)
    finally:
        if sparse.issparse(reduced):
            reduced.setdiag(original)
            reduced.eliminate_zeros()
        else:
            np.fill_diagonal(reduced, original)


def _evaluate(t, y, packed, reduced, other, channels, available, denominators, settings, u, blocks=None):
    n = reduced.shape[0]
    df = n - u.shape[1]
    if df < 2:
        return None

    def project(a):
        return a - u @ (u.T @ a) if u.shape[1] else a

    def apply(a):
        return project(reduced @ project(a))

    center = (reduced.diagonal().sum() - _inner(u, reduced @ u)) / df
    if sparse.issparse(reduced):
        reduced.setdiag(reduced.diagonal() - center)
        reduced.eliminate_zeros()
    else:
        reduced.flat[:: n + 1] -= center
    ku = reduced @ u
    second = _inner(reduced, reduced) - 2.0 * _inner(ku, ku) + _inner(u.T @ ku, u.T @ ku)
    if second <= 1.0e-14 * max(1.0, df * center**2):
        return None
    op = LinearOperator(reduced.shape, matvec=apply, matmat=apply, dtype=float)
    v0 = np.random.default_rng(8173).standard_normal(n)
    spectral_solver = "arpack"
    extremes = []
    for side in ("SA", "LA"):
        try:
            with _arpack_lock:
                val = float(eigsh(op, k=1, which=side, v0=v0, tol=1.0e-9, return_eigenvectors=False)[0])
        except ArpackNoConvergence:
            spectral_solver = "arpack_retry"
            try:
                with _arpack_lock:
                    val = float(
                        eigsh(
                            op,
                            k=1,
                            which=side,
                            v0=v0,
                            ncv=min(n, 48),
                            maxiter=max(1000, 20 * n),
                            tol=1.0e-7,
                            return_eigenvectors=False,
                        )[0]
                    )
            except ArpackNoConvergence as err:
                # ||B||_F can greatly exceed either spectral extreme. Using
                # it here would silently narrow the profile search interval.
                # Keep a hard ceiling on this exceptional dense calculation.
                if n > 1024:
                    raise ArithmeticError(
                        "ARPACK failed to bound the contrast spectrum after retry. "
                        "Check memory and use the exact sibling contrast if feasible."
                    ) from err
                spectrum = linalg.eigvalsh(apply(np.eye(n)), overwrite_a=True)
                extremes = [float(spectrum[0]), float(spectrum[-1])]
                spectral_solver = "small_exact_after_retry"
                break
        extremes.append(val)
    lo, hi = extremes
    if not (lo < 0 < hi):
        raise ArithmeticError("Invalid contrast spectral limits. Use the exact fit")
    bounds = -1.0 / hi, -1.0 / lo
    cfg = settings
    z = 2.0 * np.random.default_rng(cfg.seed).integers(2, size=(cfg.probes, n), dtype=np.int8).T - 1.0
    initial = project(np.column_stack((t @ y, z)))
    steps, (x, w, v), half = _quadrature(op, initial, min(df, cfg.depth))
    shape, total, se, score = _profile(x, w, bounds, second, df)
    estimate = shape * total
    # Neither diagnostic includes error in the other score equations.
    errors = []
    mid = 1 + cfg.probes // 2
    for nodes, masses in [
        half,
        (x[:mid], w[:mid]),
        (np.vstack((x[0], x[mid:])), np.vstack((w[0], w[mid:]))),
    ]:
        r, scale, _, _ = _profile(nodes, masses, bounds, second, df)
        errors.append(r * scale)
    diag = dict(
        half_depth_change=float(errors[0] - estimate), split_probe_difference=float(errors[1] - errors[2])
    )
    depth_error = abs(diag["half_depth_change"]) > 0.05 * se
    probe_error = abs(diag["split_probe_difference"]) > 0.2 * se
    if depth_error or probe_error:
        raise DiagnosticError(depth_error, probe_error)
    c = _Derivative(reduced, u, x[1:], w[1:], steps, v[1:], initial[:, 1:], second, shape)
    if blocks is not None:
        blocks.lanczos(t,c)
    tr = {}
    if isinstance(packed, SparseContrasts):
        for chan in channels:
            tr[chan] = c.trace(packed.matrix(chan)) / (2.0 * denominators[chan])
    elif channels:
        raw = c.channel_traces(packed)
        tr.update({chan: raw[chan] / denominators[chan] for chan in channels})
    for j, a in other.items():
        b = t @ a.basis if a.basis is not None else None
        tr[j] = c.trace((t @ a.matrix @ t.T).tocsr(), b, a.correction)
    return dict(
        a=float(estimate),
        e=float(total - center * estimate),
        traces=np.array([tr[k] for k in available]),
        trace_self=float(c.norm),
        rank=u.shape[1],
        dim=df,
        score_norm=float(score),
        curvature_se=float(se),
        method="controlled_lanczos",
        spectral_solver=spectral_solver,
        depth=cfg.depth,
        probes=cfg.probes,
        seed=cfg.seed,
        sparse=sparse.issparse(reduced),
        **diag,
    )
