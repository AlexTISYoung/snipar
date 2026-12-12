"""Segregation covariance and correlation from a common, fixed GRDR score.

For each measured roster we construct the same genetic quadratic form A for
every trait. The off-diagonal of Y.T @ A @ Y is the cross-trait estimate.
All traces, including the two marginal phenotype denominators, are shared.
The fitted bivariate covariance is used for inference only. It never clips
the estimated genetic variances, covariance, or correlation.
"""
from dataclasses import dataclass

import numpy as np
from scipy.stats import norm

from .rdr_snp_fit import solve_gmm
from .rdr_snp_stream import SlabFit

# The order is var 1, covariance, var 2, observed phenotypic var 1, var 2.
_LEFT = np.array([0, 0, 1, 0, 1])
_RIGHT = np.array([0, 1, 1, 0, 1])
_TYPE = np.array([0, 0, 0, 1, 1])
_Z = norm.ppf(0.975)
_BOX = norm.ppf(1.0 - 0.05 / 6.0)


def _sym(a):
    return 0.5 * (a + a.swapaxes(-1, -2))


def _positive_part(a):
    val, v = np.linalg.eigh(_sym(a))
    return (v * np.maximum(0.0, val)[..., None, :]) @ v.swapaxes(-1, -2)


def fit_covariance(gram, products, tolerance=2.0e-9, maxiter=5000):
    """Least-squares projection onto one PSD two-trait block per kernel.

    gram[i,j] = tr(P K_i P K_j), products[i] = Y' P K_i P Y.
    The objective is the squared Frobenius loss on all four residual
    product matrices. Updating one standardized block has identity Hessian.
    A single solve handles all pairs sharing these kernel products.
    """
    sd = np.sqrt(np.diag(gram))
    if not np.all(np.isfinite(sd) & (sd > 0)):
        raise ArithmeticError("Empty working covariance kernel")
    g = gram / np.outer(sd, sd)
    eig = np.linalg.eigvalsh(g)
    if eig[0] <= 1.0e-10 * eig[-1]:
        raise ArithmeticError("Working covariance kernels are linearly dependent")
    k = len(sd)
    scale = sd.reshape((k,) + (1,) * (products.ndim - 1))
    b = _sym(products) / scale
    theta = _positive_part(np.linalg.solve(g, b.reshape(k, -1)).reshape(b.shape))
    # Coordinate descent with an explicit projected-gradient/KKT check.
    for it in range(1, maxiter + 1):
        for j in range(k):
            other = np.einsum("k,k...->...", g[j], theta) - theta[j]
            theta[j] = _positive_part(b[j] - other)
        if it == 1 or it % 3 == 0:
            mapping = _positive_part(theta + b - np.einsum("ij,j...->i...", g, theta))
            err = float(np.max(np.abs(mapping - theta)))
            if err <= tolerance * max(1.0, float(np.max(np.abs(theta)))):
                return theta / scale, it
    raise ArithmeticError("Bivariate working covariance did not converge")


def product_covariance(trace, theta):
    """Gaussian covariance of (G11,G12,G22,P11,P22) by the two Wick pairings.

    trace[i,j,a,b] = tr(A_i K_a A_j K_b), where A_1 is P/n.
    theta[a] is the 2-by-2 trait covariance multiplying K_a.
    """
    l, r, z = _LEFT, _RIGHT, _TYPE
    t = trace[z[:, None], z[None, :]]

    def entry(i, j):
        return theta[:, i[:, None], j[None, :]].transpose(1, 2, 0)

    v = np.einsum("ijab,ija,ijb->ij", t, entry(l, l), entry(r, r)) + np.einsum(
        "ijab,ija,ijb->ij", t, entry(l, r), entry(r, l)
    )
    return _sym(v)


def _valid_variances(v):
    if not np.isfinite(v).all():
        raise ArithmeticError("Invalid fitted cross-trait sampling covariance")
    d = np.diag(v)
    if d.min() < -1.0e-10 * max(1.0e-8, d.max()):
        raise ArithmeticError(
            "Negative fitted sampling variance. Increase trace probes or use exact traces"
        )
    return np.sqrt(np.maximum(0.0, d))


def joint_bounds(g, se):
    """Conservative 95% simultaneous box projected onto feasible correlations.

    A rectangular Bonferroni region for the three Gaussian coefficients
    accounts for denominator uncertainty, even at weak positive variances.
    Intersect with the correlation parameter space. An empty intersection
    flags a model/data conflict instead of manufacturing a boundary estimate.
    """
    lo, hi = g - _BOX * se, g + _BOX * se
    if hi[0] <= 0 or hi[2] <= 0:
        return None, None
    top = np.sqrt(hi[0] * hi[2])
    bottom = np.sqrt(max(lo[0], 0.0) * max(lo[2], 0.0))
    lower = lo[1] / top if lo[1] >= 0 else (lo[1] / bottom if bottom > 0 else -1.0)
    upper = hi[1] / top if hi[1] <= 0 else (hi[1] / bottom if bottom > 0 else 1.0)
    lower, upper = max(-1.0, float(lower)), min(1.0, float(upper))
    return (lower, upper) if lower <= upper else (None, None)


def inference(g, cov):
    """g is on the two sample SD scales. cov includes both random scales."""
    a, c, b = g
    se = _valid_variances(cov)
    # Residual phenotypic variances equal one on the observed scale.
    j = np.array([[1.0, 0.0, 0.0, -a, 0.0], [0.0, 1.0, 0.0, -0.5 * c, -0.5 * c], [0.0, 0.0, 1.0, 0.0, -b]])
    standard_cov = _sym(j @ cov @ j.T)
    s = _valid_variances(standard_cov)
    low, high = joint_bounds(g, se[:3])
    weak = bool(a <= _Z * se[0] or b <= _Z * se[2])
    out = dict(
        h2_1=float(a),
        c12=float(c),
        h2_2=float(b),
        se_h2_1=float(s[0]),
        se_c12=float(s[1]),
        se_h2_2=float(s[2]),
        cov_h1_c=float(standard_cov[0, 1]),
        cov_h1_h2=float(standard_cov[0, 2]),
        cov_c_h2=float(standard_cov[1, 2]),
        rg=None,
        se_rg=None,
        delta_low=None,
        delta_high=None,
        joint_low=low,
        joint_high=high,
        weak=weak,
        status="nonpositive_variance",
    )
    if a > 0 and b > 0:
        den = np.sqrt(a * b)
        rg = c / den
        grad = np.array([-0.5 * rg / a, 1.0 / den, -0.5 * rg / b])
        var = grad @ cov[:3, :3] @ grad
        # The phenotype scales cancel algebraically. Check against the full
        # transformation to catch missing numerator-denominator terms.
        check = grad @ standard_cov @ grad
        if not np.isclose(var, check, rtol=1.0e-7, atol=1.0e-11):
            raise ArithmeticError("Inconsistent genetic-correlation scale")
        if var < -1.0e-10:
            raise ArithmeticError("Negative delta variance. Increase trace probes or use exact traces")
        sr = float(np.sqrt(max(0.0, var)))
        out.update(
            rg=float(rg),
            se_rg=sr,
            delta_low=float(rg - _Z * sr),
            delta_high=float(rg + _Z * sr),
            status="weak" if weak else "ok",
        )
        if abs(rg) > 1.0:
            out["status"] = "outside_unit_interval"
    if low is None:
        out["status"] = "empty_joint_set"
    return out


def _target(session, target):
    names = session.kernel_names[: session.ngen]
    if target == "snp_sum":
        answer = [float(k.startswith("snp:")) for k in names]
    elif target == "total":
        if "residual_ibd" not in names:
            raise ValueError("Total requires a fixed IBD equation")
        answer = [1.0] * session.ngen
    elif target in names:
        answer = [float(k == target) for k in names]
    else:
        raise ValueError("Choose snp_sum, total, residual_ibd or an existing snp:BIN")
    return np.r_[answer, np.zeros(len(session.kernel_names) - session.ngen)]


def _score(session, d, gram, target):
    active = np.flatnonzero(np.diag(gram) > 0)
    if target in ("ibd_only", "marker_only"):
        if session.kin is None:
            raise ValueError("Matched reduced analyses require both IBD and marker matrices")
        if target == "ibd_only":
            keep = np.r_[0, np.arange(session.ngen, d.shape[1])]
            active = np.array(
                [
                    i
                    for i in active
                    if i == 0 or not session.score_names[i].startswith(("sibling:", "between:"))
                ]
            )
            target_row = np.eye(len(keep))[0]
        else:
            keep = np.arange(1, d.shape[1])
            active = active[active != 0]
            target_row = _target(session, "snp_sum")[keep]
        solve, qc = solve_gmm(gram[np.ix_(active, active)], d[np.ix_(active, keep)], np.eye(len(active)))
        return active, target_row @ solve, qc
    if not len(active):
        raise ArithmeticError("No eligible score directions")
    solve, qc = solve_gmm(gram[np.ix_(active, active)], d[active], np.eye(len(active)))
    return active, _target(session, target) @ solve, qc


def _kernel_actions(fit, v):
    """Return all K_i V, with the same centered *scale* as the point fit."""
    m = len(fit.kernel_names)
    out = np.empty((m, *v.shape), dtype=float)
    for j, a in enumerate(fit.block_kernels, fit.ngen):
        out[j] = a @ v
    for sl in fit.slices:
        for j, a in enumerate(fit.kernels(sl)[: fit.ngen]):
            out[j, sl] = (a @ v) / fit.scales[j]
    return out


def _projections(fit, v):
    return (v - fit.u @ (fit.u.T @ v)) / fit.n


def _trace_chunk(fit, active, weights, z):
    # For z with E zz' = I, estimate tr(A_i K_a A_j K_b) by the inner
    # product of A_i K_a z with K_b A_j z. The same z serves both traits.
    # All matrices are symmetric. Trace reversal and cyclic shifts give
    # separate symmetry in a,b and in i,j.
    k, n, p = len(fit.kernel_names), fit.n, z.shape[1]
    kz = _kernel_actions(fit, z)
    left = np.concatenate([z, kz.transpose(1, 0, 2).reshape(n, k * p)], axis=1)
    actions = fit.scores_times(left, active, weights[None, :])[0]
    del left
    az = actions[:, :p]
    akz = actions[:, p:].reshape(n, k, p).transpose(1, 0, 2)
    kaz = _kernel_actions(fit, az)
    tr = np.zeros((2, 2, k, k, p))
    tr[0, 0] = np.einsum("aip,bip->abp", akz, kaz)
    del kaz
    pkz = (kz - fit.u @ (fit.u.T @ kz)) / n
    # (P K_a z)'(K_b A z) has trace K_a P K_b A. Equivalently,
    # (A K_a z)'(K_b P z) has trace K_a A K_b P.
    # Using P K_b z in the second factor would omit a projection.
    kpz = _kernel_actions(fit, _projections(fit, z))
    tr[0, 1] = np.einsum("aip,bip->abp", akz, kpz)
    tr[1, 0] = tr[0, 1]
    tr[1, 1] = np.einsum("aip,bip->abp", pkz, kpz)
    return 0.5 * (tr + tr.swapaxes(2, 3))


def trace_bank(fit, active, weights, probes=256, seed=1729, buffer_mib=512):
    """Exact tiled identity sweep or a common Rademacher trace sketch."""
    if probes < 0 or 0 < probes < 16 or seed < 0 or buffer_mib <= 0:
        raise ValueError(
            "Use zero or at least 16 trace probes, a nonnegative seed and a positive probe budget"
        )
    n, k = fit.n, len(fit.kernel_names)
    rng = np.random.default_rng(seed)
    max_width = int(buffer_mib * 2**20 // (8 * (n * (9 * k + 10) + 12 * k * k)))
    if max_width < 1:
        raise ValueError("Increase the probe buffer to hold at least one trace vector")
    total = probes or n
    trace = np.zeros((2, 2, k, k))
    first = np.zeros_like(trace)
    for offset in range(0, total, max_width):
        p = min(total - offset, max_width)
        if probes:
            z = 2.0 * rng.integers(0, 2, size=(p, n), dtype=np.int64).T - 1.0
        else:
            z = np.zeros((n, p))
            z[offset + np.arange(p), np.arange(p)] = 1.0
        part = _trace_chunk(fit, active, weights, z)
        trace += part.sum(axis=-1)
        if probes and offset < probes // 2:
            first += part[..., : probes // 2 - offset].sum(axis=-1)
    if probes:
        trace /= probes
        first /= probes // 2
        for v in (trace, first):
            v[1, 1] = fit.kernel_gram / n**2
    else:
        if not np.allclose(trace[1, 1], fit.kernel_gram / n**2, rtol=1.0e-7, atol=1.0e-11):
            raise ArithmeticError("Exact phenotype trace does not match the projection")
    return trace, first if probes else None


@dataclass
class Bank:
    """Small sufficient statistics for any requested pair on one measured roster."""

    genetic: np.ndarray
    observed: np.ndarray
    products: np.ndarray
    gram: np.ndarray
    traces: np.ndarray
    half: object
    sd: np.ndarray
    qc: dict

    def pairs(self, indices):
        ix = np.asarray(indices)
        if (
            ix.ndim != 2
            or ix.shape[1] != 2
            or not len(ix)
            or ix.dtype.kind not in "iu"
            or np.min(ix) < 0
            or np.max(ix) >= len(self.sd)
            or np.any(ix[:, 0] == ix[:, 1])
        ):
            raise ValueError("Expected distinct in-range pairs of trait indices")
        a, b = ix[:, :, None], ix[:, None, :]
        products = self.products[:, a, b]
        theta, iterations = fit_covariance(self.gram, products)
        out = []
        for z, (i, j) in enumerate(ix):
            g = self.genetic[[i, i, j], [i, j, j]]
            t = theta[:, z]
            cov = product_covariance(self.traces, t)
            row = inference(g, cov)
            scale = np.array([self.sd[i] ** 2, self.sd[i] * self.sd[j], self.sd[j] ** 2])
            raw = g * scale
            raw_se = _valid_variances(cov)[:3] * scale
            row.update(
                v1=float(raw[0]),
                g12=float(raw[1]),
                v2=float(raw[2]),
                se_v1=float(raw_se[0]),
                se_g12=float(raw_se[1]),
                se_v2=float(raw_se[2]),
                vp1=float(scale[0]),
                vp2=float(scale[2]),
                rp=float(self.observed[i, j]),
                covariance_steps=iterations,
                half_se_c12=None,
                half_se_rg=None,
            )
            if self.half is not None:
                # The half-sketch is a numerical check, never a replacement
                # for the SE from the full calculation.
                short = product_covariance(self.half, t)
                try:
                    check = inference(g, short)
                except ArithmeticError:
                    row["half_se_c12"] = None
                else:
                    row.update(half_se_c12=check["se_c12"], half_se_rg=check["se_rg"])
            out.append(row)
        return out

    def pair(self, i, j):
        return self.pairs([(i, j)])[0]


def prepare(
    y,
    x,
    family,
    bins,
    order,
    excluded=(),
    *,
    ibd=None,
    target="snp_sum",
    between_only=False,
    tile_mib=None,
    probes=None,
    seed=1729,
    buffer_mib=None,
    distance_columns=(),
    variance_columns=(),
    liability=False,
):
    """Compute one common score and its trace bank on a complete measured roster.

    y is n by traits, x excludes the intercept, order indexes K and Q. An
    optional (IBD relationship, fixed IBD operator) uses measured input order.
    All numerical weights on the genetic score are independent of y.
    """
    y, x, family = np.asarray(y, float), np.asarray(x, float), np.asarray(family)
    if (
        y.ndim != 2
        or y.shape[1] < 2
        or x.ndim != 2
        or x.shape[0] != len(y)
        or not len(y)
        or family.shape != (len(y),)
        or np.shape(order) != (len(y),)
        or not np.isfinite(y).all()
        or not np.isfinite(x).all()
        or (tile_mib is not None and tile_mib <= 0)
    ):
        raise ValueError(
            "Expected two or more complete phenotypes, matching covariates and families, and a positive tile budget"
        )
    bins = list(bins)
    if not bins or len({b[0] for b in bins}) != len(bins):
        raise ValueError("Expected uniquely named SNP bins")
    from .rdr_compute import score_workspace, correlation_probes

    probes = correlation_probes(len(y), probes)
    largest = int(np.unique(family, return_counts=True)[1].max())
    tile_mib, buffer_mib = score_workspace(
        len(y),
        len(bins),
        largest,
        joint=ibd is not None,
        tile=tile_mib,
        probes=buffer_mib,
        fitted=True,
        correlation=True,
    )
    session = SlabFit(
        y[:, 0],
        x,
        family,
        bins,
        order,
        excluded,
        ibd,
        between_only,
        int(tile_mib * 2**20),
        distance_columns,
        variance_columns,
    )
    u = session.u
    r = y[session.sort]
    r -= u @ (u.T @ r)
    sd = np.sqrt(np.mean(r**2, axis=0))
    if not np.isfinite(sd).all() or np.any(sd <= np.maximum(np.max(np.abs(y), axis=0) * 1.0e-12, 0.0)):
        raise ValueError("Constant phenotype or no covariate-adjusted variance")
    r /= sd
    marker_only = target == "marker_only" or ibd is None
    local = liability and not (marker_only and between_only)
    obs, d, gram = session.equations(True, residuals=r, sibling_response=local)
    active, weights, qc = _score(session, d, gram, target)
    genetic = _sym(np.einsum("i,ijk->jk", weights, session.score_products[active]))
    if not np.isclose(genetic[0, 0], weights @ obs[active] / session.vp, atol=1.0e-9, rtol=1.0e-8):
        raise ArithmeticError("Multivariate and univariate score products disagree")
    if liability:
        if not local or not session.pairs.shape[1]:
            qc["sibling_fraction"] = 0.0
        elif target == "ibd_only" or session.ngen == 1:
            qc["sibling_fraction"] = float(weights @ session.sibling_response[active, 0])
        elif target == "marker_only" and session.ngen == 2:
            qc["sibling_fraction"] = float(weights @ session.sibling_response[active, 1])
        else:
            # A scalar rescaling is not identified for a mixture of separate
            # genetic components with different sibling response matrices.
            qc["sibling_fraction"] = None
    traces, half = trace_bank(session, active, weights, probes, seed, buffer_mib)
    qc.update(
        n=len(y),
        families=session.families,
        sibling_pairs=int(session.pairs.shape[1]),
        excluded=len(session.excluded),
        target=target,
        kernel_names=session.kernel_names,
        scores=[session.score_names[k] for k in active],
        weights=weights.tolist(),
        response=(weights @ d[active]).tolist(),
        scales=session.scales.tolist(),
        probes=int(probes),
        seed=int(seed),
        tiles=len(session.slices),
        tile_mib=tile_mib,
        probe_buffer_mib=buffer_mib,
    )
    return Bank(
        genetic, r.T @ r / len(y), session.kernel_products, session.kernel_gram, traces, half, sd, qc
    )
