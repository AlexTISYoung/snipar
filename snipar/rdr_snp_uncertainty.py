"""Gaussian ratio SEs using fitted SNP, IBD, residual and family covariance."""
import numpy as np
from scipy.optimize import nnls


EXACT_LIMIT = 1024


def _trace_basis(weights, scale):
    """Skip duplicate covariance products without changing the score fit.

    For example, in an exactly identified joint model the two SNP-only
    sums are linear combinations of the joint rare, common and total
    equations. Their derivatives retain this identity because the same
    phenotypic variance is used throughout. Recover dependent directions
    on *each* probe, so that Monte Carlo errors are also paired.
    """
    from scipy.linalg import qr
    if len(weights) < 2:
        return weights, None
    # Check dependencies in score SD units. Keep the original rows as
    # the basis to preserve sparsity and avoid magnifying roundoff.
    scaled = weights * scale
    norms = np.linalg.norm(scaled, axis=1)
    if np.any(norms == 0) or not np.isfinite(norms).all():
        return weights, None
    unit = scaled / norms[:, None]
    _, r, order = qr(unit.T, mode="economic", pivoting=True)
    rank = np.count_nonzero(abs(r.diagonal()) > 1.e-12)
    if rank == 0 or rank == len(weights):
        return weights, None
    keep = np.sort(order[:rank])
    # A very ill-conditioned representation is not worth the saving.
    if np.linalg.cond(unit[keep]) > 1.e7:
        return weights, None
    lift = np.linalg.lstsq(unit[keep].T, unit.T, rcond=None)[0].T
    lift[keep] = np.eye(rank)
    if np.max(abs(lift @ unit[keep] - unit)) > 1.e-12:
        return weights, None
    lift *= norms[:, None] / norms[keep]
    return weights[keep], lift


def fitted_inference(qc, rare, common, h, probes, seed, covariance_times, scores_times,
                     *, phenotype_fit=None, total=False, reweight=False, probe_buffer_mib=2048,
                     trace_provider=None):
    """Return correlated uncertainty for pre-specified sums of signed coefficients.

    The callbacks multiply by the fitted covariance and the score contrasts
    in the same coordinates. Both the raw and working-whitened representations
    give the same traces. The phenotype denominator is random in each ratio.
    """
    from .rdr_snp_fit import RHO, score_whitener

    gram = np.asarray(qc["working_gram"])
    active = np.flatnonzero(gram.diagonal() > 0)
    white, _ = score_whitener(gram[np.ix_(active, active)])
    design = white @ np.asarray(qc["response"])[active]
    obs = white @ np.asarray(qc["numerators"])[active] / qc["vp"]
    scale = np.linalg.norm(design, axis=0)
    theta = nnls(design / scale, obs)[0] / scale if phenotype_fit is None else phenotype_fit
    solver = np.linalg.pinv(design, rcond=1e-9) @ white
    names = qc["kernel_names"]
    denom = np.zeros(len(gram))
    siblings = "sibship" in names
    denom[qc["score_names"].index("individual_residual")] = 1 - RHO if siblings else 1
    if siblings:
        denom[qc["score_names"].index("sibship")] = RHO
    n = qc["n"]
    groups = {}
    if rare:
        groups["rare_snp"] = ["snp:"+b for b in rare]
    if common:
        groups["common_snp"] = ["snp:"+b for b in common]
    snps = [s for s in names if s.startswith("snp:")]
    if not groups:
        groups["snp_sum"] = snps
    if total:
        if "residual_ibd" not in names:
            raise ValueError("A fitted joint total requires --design and --grm")
        groups["total"] = snps+["residual_ibd"]
    selected = [k for seq in groups.values() for k in seq]
    if not set(selected) <= set(names):
        raise ValueError("Unknown fitted SNP bin")
    weights, points = [], []
    for group in groups.values():
        points.append(sum(h[key] for key in group))
        weights.append(solver[[names.index(key) for key in group]].sum(axis=0)
                       - points[-1] * denom[active] / n)
    labels = list(groups)
    reduced_labels = []
    if "snp_only" in h:
        from .rdr_snp_fit import reduced_system
        reduced = reduced_system(qc)
        for label, group in groups.items():
            if label == "total":
                continue
            selected = [reduced[key[4:]] for key in group]
            reduced_labels.append({"common_snp":"snp_only_common", "rare_snp":"snp_only_rare",
                                   "snp_sum":"snp_only"}[label])
            points.append(sum(z[0] for z in selected))
            weights.append(sum(z[1] for z in selected)-points[-1]*denom[active]/n)
        labels.extend(reduced_labels)
    weights = np.asarray(weights)
    # Keep the small-roster guarantee, and avoid spending more on random
    # probes than enumerating the basis when the basis fits comfortably.
    exact = n <= min(EXACT_LIMIT, max(128, probes)) if trace_provider is None else trace_provider.exact
    probe_weights = weights
    if reweight:
        from .rdr_snp_weights import controls, compare
        basis = controls(white, design)
        if len(basis):
            probe_weights = np.vstack((weights, basis, denom[active]/n))
    binary = None
    if "liability" in qc:
        from .rdr_liability_markers import fitted_directions
        binary = fitted_directions(qc,common,rare,h,solver,denom[active]/n,labels)
        if binary is not None:
            probe_weights = np.vstack((probe_weights,binary[0]))
    width = n if exact else probes
    if probe_buffer_mib <= 0:
        raise ValueError("The trace probe buffer must be positive")
    requested = len(probe_weights)
    probe_weights, lift = _trace_basis(probe_weights, np.sqrt(gram.diagonal()[active]))
    if trace_provider is None:
        samples, batch = _dense_traces(n, exact, width, seed, probe_buffer_mib, covariance_times,
                                       scores_times, theta, active, probe_weights)
    else:
        samples = trace_provider(theta, active, probe_weights)
        batch = width
        if samples.shape != (len(probe_weights), len(probe_weights), width):
            raise ArithmeticError("Wrong shape returned for fitted score traces")
    if lift is not None:
        samples = np.einsum("ia,abp,jb->ijp", lift, samples, lift, optimize=True)
    samples = .5 * (samples + samples.swapaxes(0, 1))
    extra = {}
    if binary is not None:
        count = len(binary[0])
        liability_samples = (samples[-count:,-count:],binary[1])
        samples = samples[:-count,:-count]
    if reweight:
        numerators = np.asarray(qc["numerators"])[active]/qc["vp"]
        extended = samples
        samples = samples[:len(weights),:len(weights)]
    cov = samples.sum(axis=2) if exact else samples.mean(axis=2)
    # A linear dependence is expected, for example when dropping a single
    # residual kernel changes two SNP sums along the same direction.
    if (not np.isfinite(cov).all() or np.any(cov.diagonal() <= 0) or
            np.linalg.eigvalsh(cov).min() < -1.e-9*cov.diagonal().max()):
        raise ArithmeticError("Nonpositive fitted component covariance. Inspect kernel identification "
                              "and increase --component-se-probes for stochastic traces")
    # Derived contrasts are redundant by definition. Compute their joint
    # covariance only after validating the independent directions.
    unit = np.eye(len(weights))
    transform = list(unit)
    if set(k for label, g in groups.items() if label != "total" for k in g) == set(snps):
        snp_sum = sum(unit[i] for i, key in enumerate(groups) if key != "total")
        if total:
            transform.append(unit[labels.index("total")]-snp_sum)
            labels.append("residual_ibd")
            points.append(h["residual_ibd"])
        if (total or reduced_labels) and rare and common:
            transform.append(snp_sum)
            labels.append("snp_sum")
            points.append(h["snp_sum"])
        if reduced_labels:
            reduced_sum = sum(unit[labels.index(label)] for label in reduced_labels)
            if "snp_only" not in reduced_labels:
                transform.append(reduced_sum)
                labels.append("snp_only")
                points.append(h["snp_only"])
            transform.append(snp_sum-reduced_sum)
            labels.append("conditional_minus_snp_only")
            points.append(h["conditional_minus_snp_only"])
    transform = np.asarray(transform)
    if reweight:
        fitted = compare(extended, exact, labels, points, len(groups), basis, numerators,
                         denom[active]/n, transform=transform)
        fitted["active_scores"] = [qc["score_names"][j] for j in active]
        extra["reweighting"] = fitted
    if len(transform) > len(unit):
        samples = np.einsum("ia,abp,jb->ijp", transform, samples, transform)
        cov = transform@cov@transform.T
    se = np.sqrt(np.maximum(cov.diagonal(), 0.))
    idx = np.arange(len(labels))
    mcse = (np.zeros(len(labels)) if exact else
            np.divide(np.std(samples[idx, idx], axis=1, ddof=1), 2 * se * np.sqrt(width),
                      out=np.zeros_like(se), where=se>0))
    rows = [dict(parameter=k, h2=p, fitted_se=e, lower_95=p-1.95996398454*e,
                 upper_95=p+1.95996398454*e, trace_mcse=mc)
            for k, p, e, mc in zip(labels, points, se, mcse)]
    if binary is not None:
        from .rdr_liability_markers import fitted_results
        extra.update(fitted_results(qc,rows,liability_samples,exact,transform))
    return dict(rows=rows, parameters=labels, covariance=cov.tolist(),
                correlation=[[float(v/(a*b)) if a and b else None for v,b in zip(r,se)]
                             for r,a in zip(cov,se)], coefficients=dict(zip(names, theta.tolist())),
                fit="scores" if phenotype_fit is None else "phenotype",
                trace="exact" if exact else "rademacher", probes=0 if exact else width,
                seed=seed, rare_bins=list(rare), common_bins=list(common), probe_batch=batch,
                trace_directions=len(probe_weights), requested_trace_directions=requested, **extra)


def _dense_traces(n, exact, width, seed, probe_buffer_mib, covariance_times, scores_times,
                  theta, active, probe_weights):
    # These arrays are independent of row-tile workspace. Reuse a random
    # column order across fits and avoid a large (scores x people x probes)
    # temporary when evaluating WGS intervals on a large cohort.
    p = len(probe_weights)
    batch = int(probe_buffer_mib*1024**2//(8*n*(8*p+12)))
    if batch < 1:
        raise ValueError("Increase --probe-buffer-mib to hold at least one probe")
    rng = np.random.default_rng(seed)
    samples = np.empty((p,p,width))
    batch = min(width,batch)
    for start in range(0,width,batch):
        stop=min(start+batch,width)
        b=stop-start
        if exact:
            z=np.zeros((n,b))
            z[np.arange(start,stop), np.arange(b)] = 1.
        elif batch == width:
            z=rng.choice([-1.,1.],size=(n,b))
        else:
            # Replay a bounded row strip of the original row-major random
            # sequence. The same seed means the same vectors at any budget.
            replay=np.random.default_rng(seed)
            strip=max(1,min(n,int(probe_buffer_mib*1024**2//(64*width))))
            z=np.empty((n,b))
            for j in range(0,n,strip):
                rows=min(strip,n-j)
                z[j:j+rows]=replay.choice([-1.,1.],size=(rows,width))[:,start:stop]
        rhs = np.column_stack((z, covariance_times(z, theta)))
        del z
        applied = scores_times(rhs, active, probe_weights)
        del rhs
        left = covariance_times(np.column_stack([v[:, :b] for v in applied]), theta)
        left = np.stack(np.hsplit(left, p))
        # Each probe estimates twice tr(B_j C B_k C), including the denominator.
        samples[:,:,start:stop] = 2 * np.einsum("anp,bnp->abp", left, applied[:, :, b:])
        del applied, left
    return samples, batch


def component_statistics(qc, kernels, scratch, layout, rare, common, h, probes, seed, total=False):
    """Read precomputed dense score files in the working-whitened basis."""
    from .rdr_snp_fit import CHUNK, family_power

    n = qc["n"]
    names = qc["kernel_names"]
    _, starts, codes, _ = layout

    def covariance_times(v, theta):
        v = v.copy()
        family_power(v, layout, -.5)
        out = theta[names.index("individual_residual")] * v
        if "sibship" in names:
            out += theta[names.index("sibship")] * np.add.reduceat(v, starts, axis=0)[codes]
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

    def scores_times(rhs, active, weights):
        applied = np.zeros((len(weights), n, rhs.shape[1]))
        scores = [np.load(scratch / f"score-{i}.npy", mmap_mode="r") for i in active]
        for lo in range(0, n, CHUNK):
            sl = slice(lo, min(lo + CHUNK, n))
            for j in range(len(weights)):
                tile = np.zeros((sl.stop - lo, n))
                for score, value in zip(scores, weights[j]):
                    tile += value * score[sl]
                applied[j, sl] = tile @ rhs
        return applied

    return fitted_inference(qc, rare, common, h, probes, seed, covariance_times, scores_times,
                            total=total)
