"""Score-based SNP variance components from observed family transmissions.

Optional genome-wide IBD anchors a residual additive component. The SNP kernels
and IBD each receive their own coefficient in the simultaneous trace response.
"""
import argparse
import csv
import json
import os
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.stats import t

from . import rdr, rdr_inputs, rdr_ibd
from .rdr_power.cli import jackknife_groups

RHO = 0.20
CHUNK = 192

def family_layout(names):
    if np.any(names[1:] < names[:-1]):
        raise ValueError("Family layout must contain consecutive sorted sibships")
    labels, start, codes, counts = np.unique(names, return_index=True, return_inverse=True, return_counts=True)
    return labels, start, codes, counts


def family_power(matrix, layout, power):
    """In place left multiplication by ((1-rho)I+rho FF')^power."""
    _, starts, codes, counts = layout
    base = 1.0 - RHO
    diag = base**power
    extra = ((base + RHO * counts)**power - diag) / counts
    sums = np.add.reduceat(matrix, starts, axis=0)
    sums *= extra[:, None]
    matrix *= diag
    for i in range(0, len(codes), 192):
        matrix[i:i + 192] += sums[codes[i:i + 192]]


def sandwich_family(matrix, layout, power):
    family_power(matrix, layout, power)
    family_power(matrix.T, layout, power)


def project(matrix, u):
    """In-place H_X A H_X using a thin orthonormal fixed-effect basis."""
    cross = matrix @ u
    cross -= 0.5 * u @ (u.T @ cross)
    for i in range(0, len(matrix), 192):
        sl = slice(i, min(i + 192, len(matrix)))
        matrix[sl] -= cross[sl] @ u.T + u[sl] @ cross.T


def household_score(layout, household):
    labels, starts, _, counts = layout
    n = int(counts.sum())
    score = np.zeros((n, n), dtype=float)
    base = 1 - RHO
    for start, size in zip(starts, counts):
        sl = slice(start, start + size)
        eig = base + RHO * size
        score[sl, sl] = (1.0 / eig) if household else ((1.0 / eig - 1.0 / base) / size)
    if not household:
        score.flat[::n + 1] += 1.0 / base
    return score


def sibling_pairs(layout):
    _, starts, _, counts = layout
    chunks = [np.asarray(np.triu_indices(size, 1)) + start for start, size in zip(starts, counts) if size >= 2]
    if not chunks:
        return np.zeros((2, 0), dtype=int)
    return np.concatenate(chunks, axis=1)


def sibling_score(k_array, pair):
    i, j = pair
    distance = 0.5 * (k_array[i, i] + k_array[j, j]) - k_array[i, j]
    weights = 0.5 * (distance - distance.mean())
    n = len(k_array)
    score = np.zeros(k_array.shape, dtype=float)
    score[i, j] = score[j, i] = -weights
    score.flat[::n + 1] = np.bincount(i, weights, n) + np.bincount(j, weights, n)
    return score


def observed_between(score, layout, excluded):
    labels, starts, codes, counts = layout
    slices = {str(f): slice(a, a + b) for f, a, b in zip(labels, starts, counts)}
    for block in slices.values():
        score[block, block] = 0.0
    used = set()
    for left, right in excluded:
        a, b = str(left), str(right)
        if a == b or a not in slices or b not in slices:
            continue
        key = tuple(sorted((a, b)))
        if key in used:
            continue
        used.add(key)
        sa, sb = slices[a], slices[b]
        score[sa, sb] = score[sb, sa] = 0.0
    sandwich_family(score, layout, -1.0)
    return len(used)


def dotmat(left, right):
    return float(np.einsum("ij,ij->", left, right))


def score_whitener(gram):
    sd = np.sqrt(np.diag(gram))
    if not (np.isfinite(sd).all() and np.min(sd) > 0):
        raise ArithmeticError("Empty score direction in the joint fit")
    standardized = gram / np.outer(sd, sd)
    lam, vec = np.linalg.eigh(standardized)
    if lam[0] < -1e-8 * lam[-1]:
        raise ArithmeticError("Indefinite working score covariance")
    keep = lam > 1e-9 * lam[-1]
    whitener = (vec[:, keep] / np.sqrt(lam[keep])).T / sd
    return whitener, lam


def solve_gmm(gram, design, numerators):
    whitener, lam = score_whitener(gram)
    white_design = whitener @ design
    sv = np.linalg.svd(white_design, compute_uv=False)
    if len(sv) < design.shape[1] or sv[0] <= 0 or sv[-1] <= 1e-9 * sv[0]:
        raise ArithmeticError("Unidentified kernel response matrix")
    solver = np.linalg.pinv(white_design, rcond=1e-9) @ whitener
    error = np.max(abs(solver @ design - np.eye(design.shape[1])))
    if error > 1e-7:
        raise ArithmeticError("Failed response identity check")
    return solver @ numerators, dict(score_rank=len(whitener), score_min_eigenvalue=float(lam[0]),
                                     design_condition=float(sv[0]/sv[-1]), response_identity_error=float(error))


def submatrix(source, order, path=None):
    """Validate and align one dense or sparse kernel, optionally backed by disk."""
    n = len(order)
    result = (np.empty((n, n), dtype=float) if path is None else
              np.lib.format.open_memmap(path, mode="w+", dtype=float, shape=(n, n)))
    for start in range(0, n, CHUNK):
        stop = min(start + CHUNK, n)
        rows = order[start:stop]
        if sparse.issparse(source):
            slab = source[rows][:, order].toarray()
        else:
            slab = source[np.ix_(rows, order)]
        if not np.isfinite(slab).all():
            raise ValueError("Nonfinite genotype or score kernel")
        result[start:stop] = slab
    for start in range(0, n, CHUNK):
        end = min(start + CHUNK, n)
        if not np.allclose(result[start:end], result[:, start:end].T, atol=1e-7, rtol=1e-6):
            raise ValueError("Asymmetric genotype or score kernel")
    return result


def fixed_effects(y, x):
    fixed = np.column_stack((np.ones(len(y)), x))
    u, singular, _ = np.linalg.svd(fixed, full_matrices=False)
    rank = np.sum(singular > singular[0] * np.finfo(float).eps * max(fixed.shape))
    if rank != fixed.shape[1] or rank >= len(y):
        raise ValueError("Unidentified fixed effects or no residual degrees of freedom")
    residual = y - u @ (u.T @ y)
    vp = float(residual @ residual / len(y))
    if not np.isfinite(vp) or vp <= 0:
        raise ValueError("Nonpositive covariate-adjusted phenotype variance")
    return u, residual, vp


def estimate(y, x, family, bins, order, excluded, scratch, common_bins=(), ibd=None,
             between_only=False, family_block_budget_bytes=0, ibd_anchor_h2=None, fitted_se=None,
             *, tile_bytes=0, covariance_fit="scores", fitted_total=False, distance_columns=(), also_snp_only=False,
             variance_columns=(), reweight=False, probe_buffer_mib=2048, liability=None):
    """Fit a single measured roster. Source SNP matrices are indexed by order.

    family, y, x and optional (K_IBD, A_IBD) are in *measured* order. Each bin
    is (name, K, Q) in genotype-file order. scratch is an empty directory on
    local disk. The working covariance is 0.8 I + 0.2 F F' for sibship F.
    """
    n = len(y)
    if len(order) != n or len(family) != n or len(x) != n:
        raise ValueError("Inconsistent roster")
    if ibd_anchor_h2 is not None and (ibd is None or not np.isfinite(ibd_anchor_h2)):
        raise ValueError("A converged IBD point requires an IBD score and a finite estimate")
    if family_block_budget_bytes < 0:
        raise ValueError("Family-block memory budget must be nonnegative")
    if tile_bytes < 0 or (tile_bytes and family_block_budget_bytes):
        raise ValueError("Specify one nonnegative dense workspace budget")
    if covariance_fit not in ("scores", "phenotype"):
        raise ValueError("Unknown component covariance fit")
    if reweight and (fitted_se is None or covariance_fit != "phenotype"):
        raise ValueError("Fitted score weights require --fitted-component-se --component-covariance phenotype")
    if probe_buffer_mib<=0:
        raise ValueError("--probe-buffer-mib must be positive")
    if fitted_se is None and (fitted_total or covariance_fit != "scores"):
        raise ValueError("A fitted total or covariance selection requires --fitted-component-se")
    if also_snp_only and ibd is None:
        raise ValueError("--also-snp-only needs both --design and --grm")
    if variance_columns and family_block_budget_bytes:
        raise ValueError("Use tile_bytes for a varying residual variance")
    if (liability is not None and family_block_budget_bytes) or tile_bytes or distance_columns or variance_columns or covariance_fit == "phenotype" or probe_buffer_mib != 2048:
        from . import rdr_snp_stream
        return rdr_snp_stream.estimate(
            y, x, family, bins, order, excluded, common_bins, ibd, between_only, ibd_anchor_h2,
            fitted_se, tile_bytes or 512*1024**2, covariance_fit, fitted_total, distance_columns, also_snp_only,
            variance_columns, reweight, probe_buffer_mib, liability=liability)
    if fitted_se is None and family_block_budget_bytes and ibd is None and not between_only and len(bins) == 1:
        from .resources import reserve_dense_workspace
        from . import rdr_snp_blocks
        _, sizes = np.unique(family, return_counts=True)
        required = rdr_snp_blocks.workspace_bytes(n, np.asarray(x).shape[1], sizes)
        with reserve_dense_workspace(required, family_block_budget_bytes) as granted:
            if granted and len(sizes) < n:
                try:
                    return rdr_snp_blocks.estimate(y, x, family, bins[0], order, excluded, common_bins)
                except (MemoryError, ArithmeticError):
                    pass  # The original equations remain available, including rank-deficient designs.
    sort = np.argsort(family, kind="stable")
    family = np.asarray(family)[sort]
    u, residual, vp = fixed_effects(np.asarray(y)[sort], np.asarray(x)[sort])
    layout = family_layout(family)
    pairs = sibling_pairs(layout)
    siblings = pairs.shape[1] > 0
    aligned = np.asarray(order)[sort]
    raw = []
    if ibd is not None:
        raw.append(submatrix(ibd[0], sort, scratch / "K-ibd.npy"))
    for i, (name, kernel, _) in enumerate(bins):
        raw.append(submatrix(kernel, aligned, scratch / f"K-{i}.npy"))
    genetic_names = (["residual_ibd"] if ibd is not None else []) + ["snp:" + b[0] for b in bins]
    scales = np.array([np.trace(k)/n - np.mean(k, dtype=float) for k in raw])
    if np.any(scales <= 0):
        raise ValueError("Nonpositive centered scale for a requested genetic kernel")
    nuisance_names = ["individual_residual"] + (["sibship"] if siblings else [])
    names = genetic_names + nuisance_names
    score_names = []
    for name, _, _ in bins:
        score_names.append(("between", name))
        if siblings and not between_only:
            score_names.append(("sibling", name))
    if ibd is not None:
        score_names.insert(0, ("ibd_anchor", ""))
    score_names.extend((name, "") for name in nuisance_names)
    positions = {entry[0]: i for i, entry in enumerate(bins)}
    m = len(score_names)
    response = np.empty((m, len(names)))
    numerators = np.empty(m)
    gram = np.empty((m, m))
    n_excluded = 0
    if liability is not None:
        from .rdr_liability_markers import SiblingResponse, prepare
        response_blocks = SiblingResponse(pairs,m,len(raw))
        response_blocks.slab(slice(0,n),raw)
    for i, (kind, name) in enumerate(score_names):
        if kind == "ibd_anchor":
            a = submatrix(ibd[1], sort)
        elif kind == "between":
            a = submatrix(bins[positions[name]][2], aligned)
            n_excluded = observed_between(a, layout, excluded)
        elif kind == "sibling":
            a = sibling_score(raw[positions[name] + int(ibd is not None)], pairs)
        else:
            a = household_score(layout, household=(kind == "sibship"))
        project(a, u)
        if liability is not None:
            response_blocks.score(i,a)
        numerators[i] = residual @ (a @ residual)
        if kind == "ibd_anchor" and ibd_anchor_h2 is not None:
            if not np.isclose(numerators[i] / vp, ibd_anchor_h2, atol=2e-5, rtol=2e-5):
                raise ValueError("The IBD influence and supplied converged estimate disagree")
            numerators[i] = ibd_anchor_h2 * vp
        response[i, :len(raw)] = np.array([dotmat(a, k) for k in raw]) / scales
        response[i, len(raw)] = np.trace(a)
        if siblings:
            response[i, -1] = sum(a[j:j+k, j:j+k].sum() for j, k in zip(layout[1], layout[3]))
        sandwich_family(a, layout, 0.5)
        gram[i, i] = dotmat(a, a)
        for j in range(i):
            previous = np.load(scratch / f"score-{j}.npy", mmap_mode="r")
            gram[i, j] = gram[j, i] = dotmat(a, previous)
            del previous
        if i+1 < m or fitted_se is not None:
            np.save(scratch / f"score-{i}.npy", a, allow_pickle=False)
        del a

    active = np.diag(gram) > 0
    if not np.any(active):
        raise ArithmeticError("No nonzero segregation or nuisance score available")
    try:
        variances, qc = solve_gmm(gram[np.ix_(active, active)], response[active], numerators[active])
    except ArithmeticError as exc:
        raise ArithmeticError(f"{exc}; requested kernels: {', '.join(names)}") from exc
    h = dict(zip(genetic_names, variances[:len(raw)]/vp))
    h["snp_sum"] = sum(h["snp:" + b[0]] for b in bins)
    if common_bins:
        h["common_snp"] = sum(h["snp:" + name] for name in common_bins)
    if ibd is not None:
        h["total"] = h["snp_sum"] + h["residual_ibd"]
    labels = [k + (":" + v if v else "") for k, v in score_names]
    qc.update(n=n, vp=vp, families=len(layout[0]), sibling_pairs=pairs.shape[1],
              excluded_distinct_family_pairs=n_excluded, covariate_rank=u.shape[1],
              scales=dict(zip(genetic_names, scales)), score_names=labels, kernel_names=names,
              zero_score_directions=[labels[i] for i in np.flatnonzero(~active)],
              numerators=numerators.tolist(), response=response.tolist(), working_gram=gram.tolist(),
              variance_components=dict(zip(names, variances)))
    if also_snp_only:
        add_reduced(h, qc, common_bins)
    if liability is not None:
        prepare(qc,liability,response_blocks.finish(scales,ibd is not None),also_snp_only)
    if fitted_se is not None:
        from .rdr_snp_uncertainty import component_statistics
        rare, probes, seed = fitted_se
        qc["fitted_component_se"] = component_statistics(
            qc, raw, scratch, layout, rare, common_bins, h, probes, seed, total=fitted_total)
    return h, qc


def load_bundle(directory):
    root = Path(directory)
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest.get("format") != "snipar-snp-grm-v1":
        raise ValueError("Expected snipar-snp-grm-v1 matrix bundle")
    def load(field):
        return np.load(root / field, mmap_mode="r", allow_pickle=False)
    ids, family, block = (load(manifest[key]) for key in ("ids", "families", "blocks"))
    if (ids.ndim != 1 or ids.size == 0 or family.shape != ids.shape or block.shape != ids.shape or
            any(a.dtype.kind != "U" for a in (ids, family, block))):
        raise ValueError("Expected nonempty aligned Unicode ID, family and block vectors")
    if len(set(ids)) != len(ids) or any(set(a) & rdr_ibd.MISSING for a in (ids, family, block)):
        raise ValueError("Missing ID, family or pedigree block, or duplicate participant ID")
    blocks = {}
    for f, b in zip(family, block):
        if blocks.setdefault(f, b) != b:
            raise ValueError("Nuclear family split across pedigree blocks")
    bins = []
    for item in manifest["bins"]:
        name = item["name"]
        if not isinstance(name, str) or not name.strip() or int(item["markers"]) <= 0:
            raise ValueError("Each requested SNP bin needs a name and passing markers")
        k, q = load(item["K"]), load(item["Q"])
        if k.shape != (len(ids), len(ids)) or k.shape != q.shape:
            raise ValueError(f"Kernel dimensions for {name} do not match the bundle roster")
        bins.append((name, k, q))
    if not bins or len({b[0] for b in bins}) != len(bins):
        raise ValueError("Expected at least one uniquely named SNP bin")
    return manifest, ids, family, block, bins


def block_statistics(full, deleted):
    """Paired delete-group covariance, on final ratio estimates including VP."""
    b = len(deleted)
    if b < 3:
        raise ValueError("At least three pedigree delete groups required")
    names = list(full)
    points = np.array([[row[k] for k in names] for row in deleted])
    centered = points - points.mean(axis=0)
    cov = (b-1)/b * (centered.T @ centered)
    se = np.sqrt(np.diag(cov))
    denom = np.outer(se, se)
    corr = np.divide(cov, denom, out=np.full_like(cov, np.nan), where=denom > 0)
    critical = t.ppf(.975, b-1)
    estimates = [dict(parameter=name, h2=full[name], se=se[i], lower_95=full[name]-critical*se[i],
                      upper_95=full[name]+critical*se[i]) for i, name in enumerate(names)]
    return estimates, cov, corr


def reduced_system(qc):
    """Recover the SNP-only equations on the identical roster without a matrix reread.

    The joint layout starts with the IBD score and IBD covariance kernel.
    Return the reduced SNP solution and its response to each full score,
    in the same nonzero-score order used for the joint covariance.
    """
    if qc["kernel_names"][0] != "residual_ibd" or qc["score_names"][0] != "ibd_anchor":
        raise ValueError("A paired SNP-only estimate requires a joint IBD fit")
    gram = np.asarray(qc["working_gram"])
    rows = np.flatnonzero(gram.diagonal() > 0)
    keep = rows != 0
    selected = rows[keep]
    solver, _ = solve_gmm(gram[np.ix_(selected, selected)],
                          np.asarray(qc["response"])[selected, 1:], np.eye(len(selected)))
    h = solver @ np.asarray(qc["numerators"])[selected] / qc["vp"]
    padded = np.zeros((len(h), len(rows)))
    padded[:, keep] = solver
    return {k[4:]: (h[i], padded[i]) for i,k in enumerate(qc["kernel_names"][1:])
            if k.startswith("snp:")}


def add_reduced(h, qc, common):
    reduced = reduced_system(qc)
    for name, (value, _) in reduced.items():
        h["snp_only:"+name] = value
    h["snp_only"] = sum(v for v, _ in reduced.values())
    if common:
        h["snp_only_common"] = sum(reduced[name][0] for name in common)
    h["conditional_minus_snp_only"] = h["snp_sum"] - h["snp_only"]


def working_statistics(full, qc, common, *, rare=()):
    """Gaussian delta covariance conditional on fitted score kernels and weights."""
    names = list(full)
    kernels, scores = qc["kernel_names"], qc["score_names"]
    gram = np.asarray(qc["working_gram"])
    active = np.diag(gram) > 0
    gram = gram[np.ix_(active, active)]
    solver, _ = solve_gmm(gram, np.asarray(qc["response"])[active], np.eye(len(gram)))
    # The two projected nuisance scores are P W^-1 P and P W^-1 FF' P.
    # Their weighted sum is P, whose quadratic form divided by n estimates VP.
    denom = np.zeros(len(scores))
    has_sibs = "sibship" in scores
    denom[scores.index("individual_residual")] = (1 - RHO if has_sibs else 1)
    if has_sibs:
        denom[scores.index("sibship")] = RHO
    denom = denom[active] / qc["n"]
    gradients = []
    reduced = reduced_system(qc) if "snp_only" in full else {}
    for name in names:
        if name.startswith("snp_only") or name == "conditional_minus_snp_only":
            if name in ("snp_only_common", "snp_only_rare"):
                subset = common if name == "snp_only_common" else rare
            elif name.startswith("snp_only:"):
                subset = [name.split(":", 1)[1]]
            else:
                subset = list(reduced)
            score = np.sum([reduced[b][1] for b in subset], axis=0)
            if name == "conditional_minus_snp_only":
                score = solver[[kernels.index("snp:"+b) for b in subset]].sum(axis=0)-score
            gradients.append(score-full[name]*denom)
            continue
        if name in kernels:
            chosen = [name]
        elif name in ("snp_sum", "total"):
            chosen = [k for k in kernels if k.startswith("snp:") or
                      (name == "total" and k == "residual_ibd")]
        elif name in ("common_snp", "rare_snp"):
            chosen = ["snp:" + b for b in (common if name == "common_snp" else rare)]
        else:
            # A separately weighted native comparator has a different score operator.
            gradients.append(np.full(len(gram), np.nan))
            continue
        gradients.append(solver[[kernels.index(k) for k in chosen]].sum(axis=0) - full[name] * denom)
    gradients = np.asarray(gradients)
    cov = 2 * gradients @ gram @ gradients.T
    se = np.sqrt(np.maximum(np.diag(cov), 0))
    scale = np.outer(se, se)
    corr = np.divide(cov, scale, out=np.full_like(cov, np.nan), where=scale > 0)
    estimates = [dict(parameter=k, h2=full[k], se=e, lower_95=full[k]-1.95996398454*e,
                      upper_95=full[k]+1.95996398454*e) for k, e in zip(names, se)]
    return estimates, cov, corr


def write_table(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_fitted(stage, components):
    """Write component, weighted and paired covariance tables for either backend."""
    write_table(stage/"fitted_components.tsv", components["rows"])
    if "reweighting" in components:
        weighted = components["reweighting"]
        if weighted["rows"]:
            write_table(stage/"fitted_weights.tsv", weighted["rows"])
            labels = weighted["parameters"]
            for key in ("covariance", "correlation"):
                write_table(stage/("weighted_"+key+".tsv"),
                            [dict(parameter=name, **dict(zip(labels, row)))
                             for name, row in zip(labels, weighted[key])])
            pairs = [model+":"+label for model in ("standard", "weighted") for label in labels]
            write_table(stage/"paired_weights_covariance.tsv",
                        [dict(parameter=name, **dict(zip(pairs, row)))
                         for name, row in zip(pairs, weighted["standard_weighted_covariance"])])
        else:
            print("Exactly identified scores. Fitted covariance weighting leaves the estimates unchanged.")
    parameters = components["parameters"]
    if "liability_covariance" in components:
        write_table(stage/"fitted_liability_covariance.tsv",
                    [dict(parameter=name, **dict(zip(parameters, row)))
                     for name,row in zip(parameters,components["liability_covariance"])])
    for label in ("covariance", "correlation"):
        write_table(stage/("fitted_"+label+".tsv"),
                    [dict(parameter=name, **dict(zip(parameters, row)))
                     for name, row in zip(parameters, components[label])])


def validated_exclusions(root, manifest, ids, families, blocks, pedigree=None):
    """Verify matrix pedigree labels and read the excluded nuclear family pairs."""
    ped = root / manifest["pedigree"]
    cols = ["family_id", "child_id", "mother_id", "father_id", "block_id"]
    rows = {r["child_id"]: (r["family_id"], r["block_id"]) for r in rdr_ibd.records(ped, cols)}
    if any(rows.get(i) != (f, b) for i, f, b in zip(ids, families, blocks)):
        raise ValueError("Matrix labels do not match the pedigree in the bundle")
    if pedigree is not None:
        # Parentage controls how Q was constructed; an edited pedigree requires rebuilding Q.
        def pedigree_rows(path):
            return sorted(tuple(r[k] for k in cols) for r in rdr_inputs.pedigree_rows(path))
        if pedigree_rows(pedigree) != pedigree_rows(ped):
            raise ValueError("--pedigree differs from the one used to construct the SNP matrices")
    exclusions = [(r["family1"], r["family2"]) for r in
                  rdr_ibd.records(root / manifest["excluded_families"], ("family1", "family2"))]
    family_block = dict(zip(families, blocks))
    if (int(manifest.get("dependency_block_conflicts", 0)) > 0 or
            any(a in family_block and b in family_block and family_block[a] != family_block[b]
                for a, b in exclusions)):
        raise ValueError("Sharing or ancestry dependence splits families across pedigree blocks")
    return exclusions


def add_se_options(parser, *, randomized=False):
    """Shared SE choices for the streaming and stored-matrix commands."""
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--fitted-component-se", action="store_true", default=None,
        help="Fitted genomic sampling SEs for SNP sums and the joint total (default)"
             + (". Reads the markers twice" if randomized else ""),
    )
    mode.add_argument(
        "--working-se", action="store_true",
        help=f"Use only the working SEs with fixed sibling correlation {RHO:g}"
             + (". Reads the markers once" if randomized else ""),
    )


def fitted_se_enabled(args):
    # An explicitly requested pedigree jackknife replaces the default.
    # Distinguish it from contradictory requests for two different SEs.
    fitted = getattr(args, "fitted_component_se", None)
    working = getattr(args, "working_se", False)
    if getattr(args, "jackknife_groups", 0):
        if fitted or working:
            raise ValueError("--fitted-component-se and --working-se each use a single fit. "
                             "Omit the SE flag for a pedigree jackknife")
        return False
    return not working if fitted is None else fitted


def run(args):
    root = Path(args.matrices)
    manifest, ids, families, blocks, bins = load_bundle(root)
    if bool(args.design) != bool(args.grm):
        raise ValueError("Joint SNP + IBD needs both --design and --grm")
    common = list(args.common_bins or [])
    if len(set(common)) != len(common) or not set(common) <= {b[0] for b in bins}:
        raise ValueError("--common-bins must contain distinct names in the matrix manifest")
    exclusions = validated_exclusions(root, manifest, ids, families, blocks, args.pedigree)
    yy, xx = rdr.phenotypes(SimpleNamespace(ids=ids), args.phenotypes, args.trait, args.covariates, **rdr_inputs.sample_options(args))
    measured = np.flatnonzero(np.isfinite(yy) & np.isfinite(xx).all(axis=1))
    if len(measured) == 0:
        raise ValueError("No eligible complete phenotype/covariate records")
    from . import rdr_liability
    liability = None
    binary, binary_counts = rdr_liability.single(args, yy[measured], xx[measured])
    if binary is not None:
        _, e, vp = fixed_effects(yy[measured], xx[measured])
        i, j = rdr_liability.full_sibling_pairs(families[measured])
        r = e[i] @ e[j] / (len(i) * vp) if len(i) else 0.
        liability = rdr_liability.profile(binary, (i, j), r)
    block_budget = getattr(args, "family_block_budget_mib", 0)
    if block_budget < 0:
        raise ValueError("--family-block-budget-mib must be nonnegative")
    tile_mib = getattr(args, "tile_mib", None)
    if tile_mib is None and block_budget:
        tile_mib = 0
    fitted = fitted_se_enabled(args)
    covariance_fit = getattr(args, "component_covariance", None)
    if covariance_fit is None:
        covariance_fit = "phenotype" if fitted and not block_budget else "scores"
    fitted_total = getattr(args, "fitted_total", False) or (fitted and args.design is not None)
    reweight = getattr(args, "fitted_score_weights", False)
    from .rdr_compute import score_workspace
    largest = int(np.unique(families[measured], return_counts=True)[1].max())
    tile_mib, probe_buffer = score_workspace(
        len(measured), len(bins), largest, joint=args.design is not None,
        tile=tile_mib, probes=getattr(args, "probe_buffer_mib", None), fitted=fitted
    )
    if probe_buffer is None:
        probe_buffer = 2048
    distance_names = getattr(args, "distance_covariates", None) or []
    if any(k not in args.covariates for k in distance_names) or len(set(distance_names)) != len(distance_names):
        raise ValueError("--distance-covariates must be distinct columns already listed in --covariates")
    variance_names = getattr(args, "variance_covariates", None) or []
    if any(k not in args.covariates for k in variance_names) or len(set(variance_names)) != len(variance_names):
        raise ValueError("--variance-covariates must be distinct columns already listed in --covariates")
    if tile_mib < 0 or (block_budget and (tile_mib or distance_names or variance_names or covariance_fit == "phenotype")):
        raise ValueError("Use one nonnegative workspace budget. Distance or phenotype fits use --tile-mib")
    paired = getattr(args, "also_snp_only", False)
    if paired and args.design is None:
        raise ValueError("--also-snp-only needs both --design and --grm")
    if fitted_total and args.design is None:
        raise ValueError("--fitted-total needs both --design and --grm")
    requested = args.jackknife_groups
    if reweight and (not fitted or covariance_fit != "phenotype"):
        raise ValueError("--fitted-score-weights requires fitted SEs with --component-covariance phenotype")
    if probe_buffer <= 0 or (probe_buffer != 2048 and (not fitted or block_budget)):
        raise ValueError("A custom --probe-buffer-mib requires the tiled fitted SE analysis and a positive budget")
    rare = list(getattr(args, "rare_bins", None) or [])
    if requested is None:
        requested = 0
    if fitted:
        if (len(rare) != len(set(rare)) or set(rare) & set(common)
                or not set(rare) <= {b[0] for b in bins}):
            raise ValueError("Provide distinct, disjoint --rare-bins and --common-bins from the manifest")
        se_probes = getattr(args, "component_se_probes", 256)
        se_seed = getattr(args, "component_se_seed", 87131)
        if se_probes < 16 or se_seed < 0:
            raise ValueError("Specify at least 16 component SE probes and a nonnegative seed")
    elif rare or fitted_total or covariance_fit != "scores":
        raise ValueError("Fitted SE options are incompatible with --working-se or pedigree deletions")
    if requested != 0 and (requested < 3 or requested > len(set(blocks[measured]))):
        raise ValueError("--jackknife-groups must be zero or between 3 and the number of measured pedigree blocks")
    groups = jackknife_groups(blocks[measured], requested) if requested else np.array([], dtype=int)
    provider = None
    # Carry the trait-specific pooled IBD equation into a univariate joint fit.
    # The two-trait estimator explicitly constructs a fixed operator instead.
    anchor_name = getattr(args, "ibd_anchor", None)
    if anchor_name is None:
        anchor_name = "joint12-native" if args.design is not None else "joint12"
    weights_path = getattr(args, "ibd_anchor_weights", None)
    if args.design is None and (anchor_name != "joint12" or weights_path is not None):
        raise ValueError("Choosing an IBD anchor requires --design and --grm")
    if args.design is not None:
        from .rdr_snp_ibd import IBDAnchor
        options = {"compressed_working_gram": True} if getattr(args, "compressed_working_gram", False) else {}
        if anchor_name != "joint12" or weights_path is not None:
            options.update(anchor=anchor_name, weights_path=weights_path)
        provider = IBDAnchor(args.design, args.grm, **options)
        provider.validate_roster(ids[measured], families[measured], blocks[measured])
    fit_rows, qc_rows = [], []
    for g in range(-1, requested):
        take = measured if g < 0 else measured[groups != g]
        label = "full" if g < 0 else str(g)
        ibd = native = None
        try:
            if provider is not None:
                k_ibd, anchor, native = provider.for_roster(ids[take], yy[take], xx[take], families[take], lazy=True)
                ibd = (k_ibd, anchor)
            with tempfile.TemporaryDirectory(dir=args.work_dir, prefix="snipar-snp-fit-") as temp:
                options = {"family_block_budget_bytes": block_budget * 1024**2} if block_budget else {}
                if g < 0 and liability is not None:
                    options["liability"] = liability
                if paired:
                    options["also_snp_only"] = True
                if tile_mib:
                    options["tile_bytes"] = tile_mib * 1024**2
                if variance_names:
                    options["variance_columns"] = tuple(args.covariates.index(k) for k in variance_names)
                if distance_names:
                    options["distance_columns"] = tuple(args.covariates.index(k) for k in distance_names)
                if fitted:
                    options.update(covariance_fit=covariance_fit, fitted_total=fitted_total)
                    if reweight:
                        options["reweight"] = True
                    if probe_buffer != 2048:
                        options["probe_buffer_mib"] = probe_buffer
                    options["fitted_se"] = (rare, se_probes, se_seed)
                if native is not None and anchor_name != "joint12":
                    options["ibd_anchor_h2"] = native["h2"]
                h, qc = estimate(yy[take], xx[take], families[take], bins, take, exclusions,
                                 Path(temp), common, ibd, args.between_only,
                                 **options)
        except (ValueError, ArithmeticError) as exc:
            raise ValueError(f"{label} fit: {exc}") from exc
        if native is not None:
            reference = "ibd_grdr" if anchor_name in ("joint12","joint12-native") else "ibd_anchor_only"
            h[reference] = float(native["h2"])
            h["total_minus_" + reference] = h["total"] - h[reference]
            h[reference + "_unit_scale"] = h[reference] * qc["scales"]["residual_ibd"]
            h["total_minus_" + reference + "_unit_scale"] = h["total"] - h[reference + "_unit_scale"]
            qc["native_" + reference] = {k: native[k] for k in
                                         ("h2", "se", "label", "components", "fixed_weights",
                                          "native_weights", "strategy", "weights_sha256") if k in native}
            del k_ibd, anchor, ibd
        qc_rows.append(dict(replicate=label, **qc))
        fit_rows.append(h)
    estimates, cov, corr = (block_statistics(fit_rows[0], fit_rows[1:]) if requested else
                            working_statistics(fit_rows[0], qc_rows[0], common))
    names = list(fit_rows[0])
    liability_cov = None
    if liability is not None:
        from .rdr_liability_markers import transform_rows
        liability_cov = transform_rows(qc_rows[0],estimates,fit_rows[0],cov,common,rare)
    estimates_method = "pedigree_jackknife" if requested else "gaussian_working"
    diagnostics = dict(trait=args.trait, covariates=args.covariates, common_bins=common,
                       se_method="fitted_genomic" if fitted else estimates_method,
                       estimates_se_method=estimates_method,
                       between_only=args.between_only, working_sibship_correlation=RHO,
                       distance_covariates=distance_names, variance_covariates=variance_names,
                       fitted_component_se=fitted,
                       jackknife_groups=requested, jackknife_group_sizes=np.bincount(groups).tolist(),
                       roster_n=len(ids), complete_n=len(measured),
                       fits=qc_rows)
    if binary_counts:
        diagnostics["binary_outcome"] = binary_counts
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    # All estimates and refits succeeded before any public result is published.
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".snp-fit-") as staging:
        stage = Path(staging)
        write_table(stage/"estimates.tsv", estimates)
        if liability_cov is not None:
            write_table(stage/"liability_covariance.tsv",
                        [dict(parameter=k, **dict(zip(names,v))) for k,v in zip(names,liability_cov)])
        if fitted:
            components = qc_rows[0]["fitted_component_se"]
            write_fitted(stage, components)
        write_table(stage/"jackknife.tsv", [dict(replicate=q["replicate"], n=q["n"], vp=q["vp"], **h)
                                            for q, h in zip(qc_rows, fit_rows)])
        for label, mat in (("covariance", cov), ("correlation", corr)):
            write_table(stage/(label+".tsv"),
                        [dict(parameter=name, **dict(zip(names, row))) for name, row in zip(names, mat)])
        (stage/"qc.json").write_text(json.dumps(diagnostics, indent=2, allow_nan=False)+"\n")
        for file in stage.iterdir():
            os.replace(file, Path(str(out)+"."+file.name))
    return estimates, diagnostics


def add_arguments(parser):
    from .rdr_liability import add_arguments as liability_arguments
    liability_arguments(parser)
    parser.add_argument("--matrices", type=Path, required=True, help="Directory from snipar-rdr snp-grm")
    parser.add_argument("--pedigree", type=Path, help="Optional verification against the matrix pedigree")
    parser.add_argument("--phenotypes", "--phenofile", type=Path, required=True, help="IID or FID IID with phenotype columns, or GRDR id TSV")
    parser.add_argument("--pheno", "--phen", "--trait", dest="trait", required=True)
    rdr_inputs.add_sample_options(parser)
    parser.add_argument("--covariates", nargs="*", default=[])
    parser.add_argument("--common-bins", nargs="+", help="Named bins to sum for common-SNP heritability")
    parser.add_argument("--design", type=Path, help="Native snipar-rdr design for joint SNP + IBD")
    parser.add_argument("--grm", type=Path, help="Native reml-grm IBD archive matching --design")
    parser.add_argument("--jackknife-groups", type=int, help="Optional pedigree deletion groups. Default 0 (one fit)")
    add_se_options(parser)
    parser.add_argument("--also-snp-only", action="store_true",
                        help="Recover paired SNP-only estimates on the joint roster without refitting matrices")
    parser.add_argument("--fitted-total", action="store_true",
                        help="Include fitted SEs for the SNP + IBD total (default for joint fits)")
    parser.add_argument("--fitted-score-weights", action="store_true",
                        help="Add a fitted-covariance weighting sensitivity analysis. "
                             "Requires fitted SEs with --component-covariance phenotype")
    parser.add_argument("--probe-buffer-mib", type=int,
                        help="Trace batch workspace in MiB (automatic up to 2048, separate from --tile-mib)")
    parser.add_argument("--component-covariance", choices=("scores", "phenotype"),
                        help="Estimate the SE model from whitened scores or projected phenotype products (default)")
    parser.add_argument("--tile-mib", type=int,
                        help="Use family-aligned SNP matrix rows (automatic, normally up to 512 MiB), avoiding dense score files. "
                             "Budget covers row tiles only, excluding probes and native IBD fitting")
    parser.add_argument("--variance-covariates", nargs="+",
                        help="Fit a residual variance linear in these family-constant columns of --covariates. Use one fewer indicator than groups.")
    parser.add_argument("--distance-covariates", nargs="+",
                        help="Family-constant columns of --covariates to remove from sibling SNP distances")
    parser.add_argument("--rare-bins", nargs="+", help="Bins summed for the fitted rare-SNP interval")
    parser.add_argument("--component-se-probes", type=int, default=256,
                        help="Rademacher trace probes for rosters over 128 offspring (default 256)")
    parser.add_argument("--component-se-seed", type=int, default=87131)
    parser.add_argument("--between-only", action="store_true", help="Omit within-sibship SNP scores")
    parser.add_argument("--ibd-anchor", choices=("joint12", "joint12-native", "sibling",
                                               "sibling_one_parent", "sibling_all_between"),
                        help="IBD equation for a joint fit. The default joint12-native uses the "
                        "trait's pooled weights and fitted sibling contrast. Use joint12 for the fixed pilot")
    parser.add_argument("--ibd-anchor-weights", type=Path,
                        help="Frozen HE/REML comparison weights (observed QR first stage)")
    parser.add_argument("--compressed-working-gram", action="store_true",
                        help="Use low-rank fixed-effect corrections for the native IBD score covariance in a joint fit")
    parser.add_argument("--family-block-budget-mib", type=int, default=0,
                        help="Optional workspace for exact family-block SNP-only equations (MiB)")
    parser.add_argument("--work-dir", type=Path, help="Directory for temporary dense kernel and score files")
    parser.add_argument("--out", type=Path, required=True, help="Output prefix")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="snipar-rdr snp-fit", description=__doc__)
    add_arguments(parser)
    args = rdr_inputs.resolve_columns(parser.parse_args(argv))
    try:
        _, diagnostics = run(args)
        print(f"Analyzed {diagnostics['complete_n']} participants.")
        if diagnostics["fitted_component_se"]:
            print(f"Estimates and fitted genomic SEs in {args.out}.fitted_components.tsv")
            print(f"All coefficients and working SEs in {args.out}.estimates.tsv")
        else:
            method = "pedigree jackknife" if diagnostics["jackknife_groups"] else "working"
            print(f"Estimates and {method} SEs in {args.out}.estimates.tsv")
        info = diagnostics["fits"][0].get("liability")
        if info:
            if "inverse_response" in info:
                print(f"Liability columns use prevalence {info['population_prevalence']:.5g} "
                      f"({info['prevalence_source']}). Assumes {info['assumption']}.")
            else:
                print("Liability conversion unavailable. Check the response in QC.")
    except (ArithmeticError, ValueError, OSError, csv.Error) as exc:
        parser.exit(2, str(exc)+"\n")


if __name__ == "__main__":
    main()
