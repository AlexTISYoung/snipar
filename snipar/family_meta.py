"""Fixed-effect meta-analysis with cohort-specific family transmission LD.

Each cohort supplies its snipar summary statistics and synchronized, signed
genotype-only projections. Pooling the projected effects before taking their
product preserves cross-cohort tagging terms. All effects must use the same
allele, phenotype units and per-variant architecture across cohorts.
"""
import json
from contextlib import ExitStack
from pathlib import Path
from zipfile import ZipFile

import numpy as np


def projection_gram(a, b):
    """Symmetric cross-half inner products, input: marker x cohort x probe."""
    if a.ndim != 3 or a.shape != b.shape or a.shape[-1] < 2:
        raise ValueError("Expected matching marker x cohort x probe arrays")
    g = (a @ b.transpose(0, 2, 1)) / a.shape[-1]
    return (g + g.transpose(0, 2, 1)) * 0.5


def check_correlation(matrix, n):
    r = np.asarray(matrix, dtype=float)
    if (
        r.shape != (n, n)
        or not np.isfinite(r).all()
        or not np.allclose(r, r.T)
        or not np.allclose(np.diag(r), 1)
        or np.linalg.eigvalsh(r)[0] <= 1e-9
    ):
        raise ValueError("Sampling correlations must be symmetric positive definite with unit diagonal")
    return r


def meta_weights(beta, se, correlation=None):
    """GLS weights for correlated cohort beta estimates; missing cohort-SNPs are allowed."""
    beta, se = np.asarray(beta, float), np.asarray(se, float)
    if beta.ndim != 2 or beta.shape != se.shape:
        raise ValueError("Expected marker x cohort arrays for beta and SE")
    m, c = beta.shape
    valid = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    invse = np.divide(1.0, se, out=np.zeros_like(se), where=valid)
    if correlation is None:
        weights = invse**2
    else:
        correlation = check_correlation(correlation, c)
        weights = np.zeros_like(se)
        masks, membership = np.unique(valid, axis=0, return_inverse=True)
        for i, cols in enumerate(masks):
            if not np.any(cols):
                continue
            rows = membership == i
            idx = np.ix_(rows, cols)
            # V_j = diag(se_j) R diag(se_j).
            local = invse[idx]
            weights[idx] = local * np.linalg.solve(correlation[np.ix_(cols, cols)], local.T).T
    precision = weights.sum(axis=1)
    estimable = precision > 0
    weights = np.divide(
        weights, precision[:, None], out=np.zeros_like(weights), where=estimable[:, None]
    )
    combined = np.sum(weights * np.where(valid, beta, 0.0), axis=1)
    combined[~estimable] = np.nan
    meta_se = np.full(m, np.nan)
    meta_se[estimable] = 1 / np.sqrt(precision[estimable])
    return combined, meta_se, weights


def meta_terms(gram, beta, se, causal_count, correlations=None, cross_noise=None, diagonal_only=False):
    """Construct marginal Z products and tagging predictors for one or two traits."""
    beta, se = np.asarray(beta), np.asarray(se)
    m, c, nt = beta.shape
    if gram.shape != (m, c, c) or se.shape != beta.shape or nt not in (1, 2) or causal_count < 1:
        raise ValueError("Incompatible LD, GWAS or causal count")
    # In a thin cohort a tested marker may carry no within-family information in
    # one reference half. Drop that cohort for this marker before reweighting.
    available = np.isfinite(gram.diagonal(axis1=1, axis2=2))
    se = np.where(available[:, :, None], se, np.nan)
    gram = np.where(available[:, :, None] & available[:, None, :], gram, 0.0)
    if not np.isfinite(gram).all():
        raise ValueError("Nonfinite cross-cohort LD despite informative diagonal projections")
    correlations = [None] * nt if correlations is None else correlations
    if len(correlations) != nt:
        raise ValueError("Supply one sampling correlation matrix per trait")
    fits = [meta_weights(beta[:, :, t], se[:, :, t], correlations[t]) for t in range(nt)]
    terms = []
    for i, j in [(0, 0)] if nt == 1 else [(0, 0), (1, 1), (0, 1)]:
        bi, si, wi = fits[i]
        bj, sj, wj = fits[j]
        if diagonal_only:
            # Diagnostic conventional weighted average of the cohort LD scores.
            transfer = np.einsum("mc,mc->m", (wi + wj) * 0.5, gram.diagonal(axis1=1, axis2=2))
        else:
            transfer = np.einsum("mi,mij,mj->m", wi, gram, wj)
        y = (bi / si) * (bj / sj)
        if i != j and cross_noise is not None:
            ai = wi * np.where(np.isfinite(se[:, :, i]), se[:, :, i], 0)
            aj = wj * np.where(np.isfinite(se[:, :, j]), se[:, :, j], 0)
            y -= np.einsum("mi,ij,mj->m", ai, cross_noise, aj) / (si * sj)
        terms.append(np.column_stack((transfer / (causal_count * si * sj), y)))
    return np.stack(terms, axis=1)


def _slope(t):
    x, y = t.T
    good = np.isfinite(x) & np.isfinite(y)
    x, y = x[good], y[good]
    if len(x) < 3:
        return np.nan, np.nan
    u = x - x.mean()
    information = u @ u
    if information <= np.finfo(float).eps * max(1, x @ x):
        return np.nan, np.nan
    b = (u @ (y - y.mean())) / information
    return b, y.mean() - b * x.mean()


def estimate_products(terms, seg_factor=1.0, phenotype_variances=None):
    estimates = [_slope(x) for x in terms.transpose(1, 0, 2)]
    result = {}
    for label, (slope, intercept) in zip(("1", "2", "12"), estimates):
        result["v" + label] = slope
        result["intercept" + label] = intercept
        result["seg" + label] = slope * seg_factor
    if phenotype_variances is not None:
        for label, var in enumerate(phenotype_variances, 1):
            result["h2_" + str(label)] = result["seg" + str(label)] / var
    if len(estimates) == 3:
        v1, v2, cov = (r[0] for r in estimates)
        result["rg"] = cov / np.sqrt(v1 * v2) if min(v1, v2) > 0 else np.nan
    return result


def cohort_terms(ld, beta, se, cross_noise=None):
    """Separate regressions per cohort, sharing test variants across a cohort's traits."""
    m, c, nt = beta.shape
    if se.shape != beta.shape or ld.shape != (m, c) or nt not in (1, 2):
        raise ValueError("Incompatible cohort-specific scores and effects")
    use = np.isfinite(ld) & (np.isfinite(beta) & np.isfinite(se) & (se > 0)).all(axis=2)
    scale = np.where(use[:, :, None], se, np.nan)
    z = beta / scale
    terms = []
    for i, j in [(0, 0)] if nt == 1 else [(0, 0), (1, 1), (0, 1)]:
        x = ld / (scale[:, :, i] * scale[:, :, j])
        y = z[:, :, i] * z[:, :, j]
        if i != j and cross_noise is not None:
            y = y - np.diag(cross_noise)
        terms.append(np.stack((x, y), axis=-1))
    return np.stack(terms, axis=2)


def cohort_first_estimates(terms, segregation_factors, weights, phenotype_variances=None):
    """Fit each cohort, then average segregation covariances before forming ratios."""
    fits = [estimate_products(terms[:, i], factor) for i, factor in enumerate(segregation_factors)]
    use = np.flatnonzero(np.asarray(weights) > 0)
    indices = ("1",) if terms.shape[2] == 1 else ("1", "2", "12")
    result = {}
    for suffix in indices:
        key = "seg" + suffix
        result[key] = sum(weights[i] * fits[i][key] for i in use)
    if phenotype_variances is not None:
        for t, variance in enumerate(phenotype_variances, 1):
            result[f"h2_{t}"] = result[f"seg{t}"] / variance
    if "seg12" in result:
        a, b = result["seg1"], result["seg2"]
        result["rg"] = result["seg12"] / np.sqrt(a * b) if min(a, b) > 0 else np.nan
    return result, fits


def _meta_cache(files, signed):
    fields = (
        "chrom",
        "pos",
        "snp",
        "a1",
        "a2",
        "scale",
        "segvar",
        "reference_digest",
        "n_causal",
        "reference_mode",
    )
    keys = fields + (("seed", "probes") if signed else ("ld",))
    records = []
    for path in files:
        with np.load(path, allow_pickle=False) as data:
            required = set(keys) | ({"project_a", "project_b"} if signed else set())
            missing = required - set(data.files)
            if missing:
                raise ValueError(f"{path}: missing cache fields {sorted(missing)}")
            records.append({k: data[k] for k in keys})
    first = records[0]
    for rec in records[1:]:
        for k in set(keys) - {"segvar", "ld"}:
            if not np.array_equal(rec[k], first[k]):
                raise ValueError(
                    f"Reference caches disagree on {k}; recompute on a shared allele-and-scale manifest"
                )
    if len(first["snp"]) != int(first["n_causal"]):
        raise ValueError("Causal count differs from marker panel length")
    return first, records


def _project_reader(archive, key, shape, stack):
    # np.savez writes C-order arrays. Read sequential rows without loading
    # per-marker signed sketches for all cohorts simultaneously.
    stream = stack.enter_context(archive.open(key + ".npy"))
    version = np.lib.format.read_magic(stream)
    if version == (1, 0):
        actual, fortran, dtype = np.lib.format.read_array_header_1_0(stream)
    elif version == (2, 0):
        actual, fortran, dtype = np.lib.format.read_array_header_2_0(stream)
    else:
        raise ValueError("Unsupported projection array format")
    if actual != shape or fortran or dtype.kind != "f":
        raise ValueError("Expected a row-major floating-point marker by probe array")

    def read(n):
        count = n * shape[1]
        buf = stream.read(count * dtype.itemsize)
        return np.frombuffer(buf, dtype=dtype, count=count).reshape(n, shape[1])

    return read


def _jackknife_se(estimates, deletes):
    result = {}
    for k in estimates:
        d = np.array([v[k] for v in deletes])
        se = (
            np.sqrt((len(d) - 1) / len(d) * np.sum((d - d.mean()) ** 2))
            if len(d) and np.isfinite(d).all()
            else np.nan
        )
        result[k] = _json_number(se)
    return result


def _json_number(v):
    return float(v) if np.isfinite(v) else None


def run_meta(args):
    from snipar.family_ld import read_sumstats

    conf_file = Path(args.manifest).resolve()
    config = json.loads(conf_file.read_text())
    base = conf_file.parent
    cohorts = config["cohorts"]
    c = len(cohorts)
    if c < 2 or len({x["name"] for x in cohorts}) != c:
        raise ValueError("Use at least two distinct cohort names")
    nt = len(cohorts[0]["sumstats"])
    if nt not in (1, 2) or any(len(x["sumstats"]) != nt for x in cohorts):
        raise ValueError("Each cohort needs an array of file lists for the same one or two traits")
    mix = np.asarray(config["target_weights"], float)
    if (
        mix.shape != (c,)
        or not np.isfinite(mix).all()
        or np.any(mix < 0)
        or not np.isclose(mix.sum(), 1.0)
    ):
        raise ValueError("Provide nonnegative target_weights summing to one, in cohort order")
    vphen = config.get("phenotype_variances")
    if vphen is not None and (
        len(vphen) != nt or np.any(np.asarray(vphen) <= 0) or not np.isfinite(vphen).all()
    ):
        raise ValueError("Supply one positive target-population phenotype variance per trait")
    corrs = config.get("sampling_correlations")
    if corrs is not None:
        if len(corrs) != nt:
            raise ValueError("Expected one matrix of sampling correlations per trait")
        corrs = [check_correlation(r, c) for r in corrs]
    cross = config.get("cross_trait_sampling_correlation")
    if cross is not None:
        cross = np.asarray(cross, float)
        if nt != 2 or cross.shape != (c, c) or not np.isfinite(cross).all():
            raise ValueError("Expected a cross-trait sampling correlation matrix in cohort order")
        r = [np.eye(c), np.eye(c)] if corrs is None else corrs
        if np.linalg.eigvalsh(np.block([[r[0], cross], [cross.T, r[1]]]))[0] < -1e-8:
            raise ValueError("Cross-trait and same-trait sampling correlations are incompatible")
    combine = getattr(args, "combine", "both")
    signed = combine in ("both", "signed")
    cohort_first = combine in ("both", "cohort")
    maps = [x["caches"] for x in cohorts]
    chroms = sorted(maps[0], key=int)
    if not chroms or any(set(mp) != set(chroms) for mp in maps):
        raise ValueError("Cohorts have different sets of autosomal caches")
    stats = []
    for cohort in cohorts:
        traits = []
        for files in cohort["sumstats"]:
            if not isinstance(files, list):
                raise ValueError("Use an explicit file list per phenotype")
            df = read_sumstats([str(base / f) for f in files])
            key = ["chrom", "pos", "snp"]
            df["chrom"] = df["chrom"].astype(str)
            if df.duplicated(key).any():
                raise ValueError("Duplicate chromosome/position/SNP in summary statistics")
            traits.append(df.set_index(key))
        stats.append(traits)
    import pandas as pd

    all_terms, all_cohort_terms, labels = [], [], []
    per_chr_T, counts = [], []
    modes = set()
    for chrom in chroms:
        paths = [base / mp[chrom] for mp in maps]
        marker, records = _meta_cache(paths, signed)
        modes.add(str(marker["reference_mode"].item()))
        m = len(marker["snp"])
        if (
            len(set(np.asarray(marker["chrom"]).astype(str).ravel())) != 1
            or str(np.ravel(marker["chrom"])[0]) != chrom
        ):
            raise ValueError("Chromosome key differs from cache chromosome")
        index = pd.MultiIndex.from_arrays(
            (np.repeat(chrom, m), marker["pos"], marker["snp"]), names=["chrom", "pos", "snp"]
        )
        beta = np.full((m, c, nt), np.nan)
        se = np.full_like(beta, np.nan)
        for i, traits in enumerate(stats):
            for t, df in enumerate(traits):
                sub = df.reindex(index)
                same = (sub["a1"].to_numpy() == marker["a1"]) & (sub["a2"].to_numpy() == marker["a2"])
                flip = (sub["a1"].to_numpy() == marker["a2"]) & (sub["a2"].to_numpy() == marker["a1"])
                use = same | flip
                if np.any(sub["beta"].notna().to_numpy() & ~use):
                    raise ValueError(
                        f"Inconsistent alleles in cohort {cohorts[i]['name']} chromosome {chrom}"
                    )
                beta[use, i, t] = sub["beta"].to_numpy()[use] * np.where(same[use], 1.0, -1.0)
                se[use, i, t] = sub["se"].to_numpy()[use]
        chunks, cohort_chunks = [], []
        if signed:
            with ExitStack() as stack:
                readers = []
                shape = (m, int(marker["probes"]))
                for path in paths:
                    archive = stack.enter_context(ZipFile(path))
                    readers.append(
                        [
                            _project_reader(archive, key, shape, stack)
                            for key in ("project_a", "project_b")
                        ]
                    )
                for start in range(0, m, 512):
                    stop = min(m, start + 512)
                    sl = slice(start, stop)
                    left, right = [
                        np.stack([pair[k](stop - start) for pair in readers], axis=1) for k in (0, 1)
                    ]
                    gram = projection_gram(left, right)
                    chunks.append(meta_terms(gram, beta[sl], se[sl], 1, corrs, cross))
                    if cohort_first:
                        cohort_chunks.append(
                            cohort_terms(gram.diagonal(axis1=1, axis2=2), beta[sl], se[sl], cross)
                        )
            all_terms.append(np.concatenate(chunks))
            if cohort_first:
                all_cohort_terms.append(np.concatenate(cohort_chunks))
        else:
            ld = np.column_stack([r["ld"] for r in records])
            all_cohort_terms.append(cohort_terms(ld, beta, se, cross))
        labels.extend([chrom] * m)
        scale = marker["scale"]
        per_chr_T.append([np.sum(r["segvar"] / scale**2) for r in records])
        counts.append(int(marker["n_causal"]))
    if len(modes) != 1:
        raise ValueError("Use one family LD reference mode across chromosomes")
    M = sum(counts)
    factors = np.sum(per_chr_T, axis=0) / M
    seg_factor = float(mix @ factors)
    labels = np.asarray(labels)
    deletions = chroms if len(chroms) >= 3 else []
    names = [x["name"] for x in cohorts]
    result = {
        "cohorts": names,
        "n_causal": M,
        "reference_mode": modes.pop(),
        "target_weights": mix.tolist(),
        "combine": combine,
        "phenotype_variances": vphen,
        "uncertainty": "Paired delete-one-autosome regression SE, conditional on frozen LD and target weights.",
    }

    def numbers(d):
        return {k: _json_number(v) for k, v in d.items()}

    if signed:
        terms = np.concatenate(all_terms)
        terms[:, :, 0] /= M
        estimates = estimate_products(terms, seg_factor, vphen)
        deletes = [estimate_products(terms[labels != k], seg_factor, vphen) for k in deletions]
        result.update(
            segregation_factor=seg_factor,
            n_test_by_moment=np.isfinite(terms).all(axis=2).sum(axis=0).tolist(),
            estimate=numbers(estimates),
            chromosome_jackknife_se=_jackknife_se(estimates, deletes),
        )
    if cohort_first:
        individual = np.concatenate(all_cohort_terms)
        individual[:, :, :, 0] /= M
        pooled, by_cohort = cohort_first_estimates(individual, factors, mix, vphen)
        leave = [cohort_first_estimates(individual[labels != k], factors, mix, vphen) for k in deletions]
        reports = {}
        for i, name in enumerate(names):
            estimates = by_cohort[i]
            reports[name] = {
                "segregation_factor": float(factors[i]),
                "n_test_by_moment": np.isfinite(individual[:, i]).all(axis=2).sum(axis=0).tolist(),
                "estimate": numbers(estimates),
                "chromosome_jackknife_se": _jackknife_se(estimates, [cohort[i] for _, cohort in leave]),
            }
        result["cohort_first"] = {
            "estimate": numbers(pooled),
            "chromosome_jackknife_se": _jackknife_se(pooled, [v for v, _ in leave]),
            "by_cohort": reports,
        }
    Path(args.out).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def add_meta_parser(subparsers):
    p = subparsers.add_parser(
        "meta", help="Combine robust GWAS across cohorts using signed LD projections"
    )
    p.add_argument(
        "--combine",
        choices=("both", "signed", "cohort"),
        default="both",
        help="Signed fixed-effect pooling, cohort-specific covariance mixture, or both (default)",
    )
    p.add_argument(
        "--manifest", required=True, help="JSON cohort, summary-statistic and LD cache manifest"
    )
    p.add_argument("--out", required=True, help="Output JSON estimates and chromosome jackknife SEs")
    p.set_defaults(func=run_meta)
