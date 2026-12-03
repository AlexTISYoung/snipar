"""Trait-independent family LD and summary-statistic moments for direct effects."""
from pathlib import Path
import hashlib

import h5py
import numpy as np
import pandas as pd


VARIANT = ["chrom", "snp", "pos", "a1", "a2"]


def chromosome_label(label):
    label = str(label).removeprefix("chr")
    if not label.isdigit() or not 1 <= int(label) <= 22:
        raise ValueError(f"Expected human autosome 1-22, found {label!r}")
    return str(int(label))


def _slices(n, width):
    for start in range(0, n, width):
        yield slice(start, min(start + width, n))


def score_contrasts(
    D,
    half,
    scales,
    *,
    probes=256,
    seed=1,
    chromosome=1,
    column_block=256,
    probe_block=32,
    exact=False,
    save_projections=False,
    return_probe_halves=False,
):
    """Cross-reference estimate of sum_k T_Ajk*T_Bjk/s_k², one chromosome.

    Rows of D encode allele-count transmission deviations. Rows from any related
    component share the boolean half label. T_hjk = D_hj' D_hk / D_hj' D_hj.
    D may be a block reader. Zero-information tests return NaN and still serve
    as background variants. Passing half=None uses pooled squared empirical transfer
    with its finite-reference noise. An optional pair of signed arrays is test by probe.
    """
    n, m = D.shape
    pooled = half is None
    half = None if pooled else np.asarray(half, dtype=bool)
    scales = np.asarray(scales, dtype=float)
    if not pooled and (half.shape != (n,) or half.all() or not half.any()):
        raise ValueError("Both reference halves need informative family rows")
    if scales.shape != (m,) or m == 0 or not np.all(np.isfinite(scales) & (scales > 0)):
        raise ValueError("One finite positive effect scale is needed per background marker")
    if min(probes, column_block, probe_block) < 1 or seed < 0:
        raise ValueError("Probe counts and chunk sizes must be positive and seed nonnegative")
    if exact and save_projections:
        raise ValueError("Saving random projections requires sketch mode")

    def read(s):
        d = np.asarray(D[:, s], dtype=np.float64)
        if not np.isfinite(d).all():
            raise ValueError("Transmission contrasts must be finite after missing-data handling")
        return (d,) if pooled else (d[~half], d[half])

    n_groups = 1 if pooled else 2
    info = np.empty((n_groups, m))
    for s in _slices(m, column_block):
        for k, x in enumerate(read(s)):
            info[k, s] = np.einsum("ij,ij->j", x, x)
    info[info == 0] = np.nan
    ld = np.zeros(m)
    split_ld = np.zeros((m, 2)) if return_probe_halves else None
    if exact:
        for s in _slices(m, column_block):
            left = read(s)
            for t in _slices(m, column_block):
                right = read(t)
                cross = [(left[k].T @ right[k]) / info[k, s, None] for k in range(n_groups)]
                ld[s] += (cross[0] * cross[-1]) @ (1.0 / scales[t] ** 2)
        output = (ld, None, None)
        return (*output, np.column_stack((ld, ld))) if return_probe_halves else output
    saved = [None, None]
    if save_projections:
        for k in range(n_groups):
            saved[k] = np.empty((m, probes), dtype=np.float32)
    for p in _slices(probes, probe_block):
        # A distinct stream per probe preserves signs under either batching choice.
        streams = [
            np.random.default_rng(np.random.SeedSequence([seed, int(chromosome), j]))
            for j in range(p.start, p.stop)
        ]
        sizes = [n] if pooled else [(~half).sum(), half.sum()]
        matrices = [np.zeros((count, len(streams))) for count in sizes]
        for s in _slices(m, column_block):
            signs = (
                np.column_stack([np.where(r.random(s.stop - s.start) < 0.5, -1.0, 1.0) for r in streams])
                / scales[s, None]
            )
            for k, x in enumerate(read(s)):
                matrices[k] += x @ signs
        for s in _slices(m, column_block):
            projections = []
            for k, x in enumerate(read(s)):
                z = (x.T @ matrices[k]) / info[k, s, None]
                projections.append(z)
                if save_projections:
                    saved[k][s, p] = z
            products = projections[0] * projections[-1]
            ld[s] += products.sum(axis=1) / probes
            if return_probe_halves:
                for part in (0, 1):
                    columns = (np.arange(p.start, p.stop) % 2) == part
                    if np.any(columns):
                        split_ld[s, part] += products[:, columns].sum(axis=1) / (
                            (probes + 1 - part) // 2
                        )
    if pooled and save_projections:
        saved[1] = saved[0]
    output = (ld, *saved)
    if return_probe_halves and probes < 2:
        split_ld[:, 1] = np.nan
    return (*output, split_ld) if return_probe_halves else output


def reference_digest(variants, scales):
    h = hashlib.sha256()
    for row, scale in zip(variants[VARIANT].itertuples(index=False, name=None), scales):
        h.update(("\t".join(map(str, row)) + "\t" + float(scale).hex() + "\n").encode())
    return h.hexdigest()


def read_sumstats(files):
    """Read snipar DGE estimates in original phenotype/allele units."""
    if isinstance(files, (str, Path)):
        files = [files]
    result = []
    for file in files:
        if h5py.is_hdf5(str(file)):
            with h5py.File(file, "r") as fh:
                cols = list(fh["estimate_cols"].asstr()[:].ravel())
                if "direct" not in cols:
                    raise ValueError(f"No direct effect in {file}")
                j = cols.index("direct")
                data = pd.DataFrame(fh["bim"].asstr()[:, :5], columns=VARIANT)
                data["beta"] = fh["estimate"][:, j]
                data["se"] = fh["estimate_ses"][:, j]
        else:
            fields = dict(
                chromosome="chrom",
                SNP="snp",
                pos="pos",
                A1="a1",
                A2="a2",
                direct_Beta="beta",
                direct_SE="se",
            )
            data = pd.read_csv(
                file,
                sep=r"\s+",
                usecols=list(fields),
                dtype={"SNP": str, "A1": str, "A2": str},
                keep_default_na=False,
            ).rename(columns=fields)
        data["chrom"] = data.chrom.map(chromosome_label)
        data["pos"] = pd.to_numeric(data.pos, errors="raise").astype(np.int64)
        for field in ("beta", "se"):
            data[field] = pd.to_numeric(data[field], errors="coerce")
        result.append(data)
    if not result:
        raise ValueError("No summary files")
    data = pd.concat(result, ignore_index=True)
    if data.duplicated(["chrom", "snp"]).any():
        raise ValueError("Duplicate chromosome/SNP identifiers in summary files")
    return data


def _point(ld, b, se, m, probe_ld=None):
    out = []
    for i, j in [(0, 0)] if b.shape[1] == 1 else [(0, 0), (1, 1), (0, 1)]:
        scale = se[:, i] * se[:, j]
        x, y = ld / (m * scale), b[:, i] * b[:, j] / scale
        dx = x - x.mean()
        if probe_ld is None:
            total = dx @ dx
        else:
            parts = probe_ld / (m * scale[:, None])
            parts -= parts.mean(axis=0)
            total = parts[:, 0] @ parts[:, 1]
        if not np.isfinite(total) or total <= np.finfo(float).tiny:
            raise ValueError("LD regression has no predictor variation")
        slope = (dx @ (y - y.mean())) / total
        out.extend((slope, y.mean() - slope * x.mean()))
    if b.shape[1] == 2:
        out.append(out[4] / np.sqrt(out[0] * out[2]) if min(out[0], out[2]) > 0 else np.nan)
    return np.asarray(out)


def fit_moments(ld, beta, se, blocks, M, seg_factor=1.0, phenotype_vars=None, probe_ld=None):
    """Free-intercept OLS with common regression SNPs and paired delete-block SEs.

    v1, v2 and v12 are effect-variance parameters. Multiply by seg_factor for
    segregation (co)variance. rg is undefined for nonpositive marginal slopes.
    Delete-block SEs condition on the reference, probe seed and calibration.
    """
    ld, blocks = np.asarray(ld), np.asarray(blocks)
    beta, se = np.asarray(beta), np.asarray(se)
    if beta.ndim == 1:
        beta, se = beta[:, None], se[:, None]
    if (
        M <= 0
        or not np.isfinite(seg_factor)
        or seg_factor <= 0
        or beta.shape != se.shape
        or beta.ndim != 2
        or beta.shape[1] not in (1, 2)
        or beta.shape[0] != len(ld)
        or blocks.shape != ld.shape
    ):
        raise ValueError("Incompatible moment inputs")
    keep = np.isfinite(ld) & np.all(np.isfinite(beta) & np.isfinite(se) & (se > 0), axis=1)
    if probe_ld is not None:
        probe_ld = np.asarray(probe_ld)
        if probe_ld.shape != (len(ld), 2):
            raise ValueError("Supply two independent probe-score columns per test SNP")
        keep &= np.isfinite(probe_ld).all(axis=1)
        probe_ld = probe_ld[keep]
    ld, beta, se, blocks = (v[keep] for v in (ld, beta, se, blocks))
    if len(ld) < 3:
        raise ValueError("Fewer than three matched informative regression markers")
    labels = np.unique(blocks)
    if len(labels) < 2:
        raise ValueError("At least two genomic jackknife blocks are required")
    point = _point(ld, beta, se, M, probe_ld)
    leave = np.empty((len(labels), len(point)))
    for i, group in enumerate(labels):
        select = blocks != group
        try:
            leave[i] = (
                _point(
                    ld[select],
                    beta[select],
                    se[select],
                    M,
                    probe_ld[select] if probe_ld is not None else None,
                )
                if select.sum() >= 2
                else np.nan
            )
        except ValueError:
            leave[i] = np.nan
    err = np.sqrt((len(labels) - 1) / len(labels) * np.sum((leave - leave.mean(axis=0)) ** 2, axis=0))
    names = (
        ["v1", "intercept1"]
        if len(point) == 2
        else ["v1", "intercept1", "v2", "intercept2", "v12", "intercept12", "rg"]
    )
    metrics = {k: {"estimate": float(v), "se": float(e)} for k, v, e in zip(names, point, err)}
    for i, suffix in enumerate(("1", "2")[: beta.shape[1]]):
        ph = None if phenotype_vars is None else phenotype_vars[i]
        if ph is not None and (not np.isfinite(ph) or ph <= 0):
            raise ValueError("Phenotype variances must be finite and positive")
        for name, factor in [
            ("seg_variance" + suffix, seg_factor),
            ("seg_h2_" + suffix, None if ph is None else seg_factor / ph),
        ]:
            if factor is not None:
                metrics[name] = {k: v * factor for k, v in metrics["v" + suffix].items()}
    if beta.shape[1] == 2:
        metrics["seg_covariance"] = {k: v * seg_factor for k, v in metrics["v12"].items()}
    return dict(
        n_test=len(ld),
        n_blocks=len(labels),
        n_causal=int(M),
        seg_factor=float(seg_factor),
        metrics=metrics,
    )
