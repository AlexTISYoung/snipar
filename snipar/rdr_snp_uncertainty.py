"""Gaussian ratio SEs using fitted SNP, IBD, residual and family covariance."""
import numpy as np
from scipy.optimize import nnls


EXACT_LIMIT = 128


def component_statistics(qc, kernels, scratch, layout, rare, common, h, probes, seed):
    from .rdr_snp_fit import CHUNK, RHO, family_power, score_whitener

    gram = np.asarray(qc["working_gram"])
    active = np.flatnonzero(gram.diagonal() > 0)
    white, _ = score_whitener(gram[np.ix_(active, active)])
    design = white @ np.asarray(qc["response"])[active]
    obs = white @ np.asarray(qc["numerators"])[active] / qc["vp"]
    scale = np.linalg.norm(design, axis=0)
    theta = nnls(design / scale, obs)[0] / scale
    solver = np.linalg.pinv(design, rcond=1e-9) @ white
    names = qc["kernel_names"]
    coef = dict(zip(names, theta.tolist()))
    # In working-whitened coordinates the saved scores are W^1/2 A W^1/2.
    # The nuisance scores, weighted by the working coefficients, reconstruct P.
    denom = np.zeros(len(gram))
    siblings = "sibship" in coef
    denom[qc["score_names"].index("individual_residual")] = 1 - RHO if siblings else 1
    if siblings:
        denom[qc["score_names"].index("sibship")] = RHO
    n = qc["n"]
    weights = []
    points = []
    for bins in (rare, common):
        selected = ["snp:" + b for b in bins]
        points.append(sum(h[key] for key in selected))
        weights.append(solver[[names.index(key) for key in selected]].sum(axis=0)
                       - points[-1] * denom[active] / n)
    weights = np.asarray(weights)
    _, starts, codes, _ = layout

    def covariance_times(v):
        # W^-1/2 C W^-1/2; matrix-multiply several right-hand sides per disk read.
        v = v.copy()
        family_power(v, layout, -.5)
        out = coef["individual_residual"] * v
        if siblings:
            out += coef["sibship"] * np.add.reduceat(v, starts, axis=0)[codes]
        factors = theta[:len(kernels)] / np.array([qc["scales"][key] for key in names[:len(kernels)]])
        for lo in range(0, n, CHUNK):
            sl = slice(lo, min(lo + CHUNK, n))
            tile = np.zeros((sl.stop - lo, n))
            for kernel, factor in zip(kernels, factors):
                if factor:
                    tile += factor * kernel[sl]
            out[sl] += tile @ v
        family_power(out, layout, -.5)
        return out

    exact = n <= EXACT_LIMIT
    z = (np.eye(n) if exact else
         np.random.default_rng(seed).choice([-1., 1.], size=(n, probes)))
    width = z.shape[1]
    rhs = np.column_stack((z, covariance_times(z)))
    applied = np.zeros((2, n, 2 * width))
    scores = [np.load(scratch / f"score-{i}.npy", mmap_mode="r") for i in active]
    for lo in range(0, n, CHUNK):
        sl = slice(lo, min(lo + CHUNK, n))
        for j in range(2):
            tile = np.zeros((sl.stop - lo, n))
            for score, value in zip(scores, weights[j]):
                tile += value * score[sl]
            applied[j, sl] = tile @ rhs
    left = covariance_times(np.column_stack([v[:, :width] for v in applied]))
    left = np.stack(np.hsplit(left, 2))
    samples = 2 * np.einsum("anp,bnp->abp", left, applied[:, :, width:])
    samples = (samples + samples.swapaxes(0, 1)) / 2
    cov = samples.sum(axis=2) if exact else samples.mean(axis=2)
    if not np.isfinite(cov).all() or np.linalg.eigvalsh(cov).min() <= 0:
        raise ArithmeticError("Nonpositive fitted component covariance; inspect kernel identification "
                              "and increase --component-se-probes for stochastic traces")
    se = np.sqrt(cov.diagonal())
    mcse = (np.zeros(2) if exact else
            np.std(samples[[0, 1], [0, 1]], axis=1, ddof=1) / (2 * se * np.sqrt(width)))
    labels = ["rare_snp", "common_snp"]
    rows = [dict(parameter=k, h2=p, fitted_se=e, lower_95=p-1.95996398454*e,
                 upper_95=p+1.95996398454*e, trace_mcse=mc)
            for k, p, e, mc in zip(labels, points, se, mcse)]
    return dict(rows=rows, parameters=labels, covariance=cov.tolist(), coefficients=coef,
                trace="exact" if exact else "rademacher", probes=0 if exact else width,
                seed=seed, rare_bins=list(rare), common_bins=list(common))
