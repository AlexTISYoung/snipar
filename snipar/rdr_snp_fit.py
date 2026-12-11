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

from . import rdr, rdr_ibd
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
             between_only=False, family_block_budget_bytes=0, ibd_anchor_h2=None, fitted_se=None):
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
    if fitted_se is not None:
        from .rdr_snp_uncertainty import component_statistics
        rare, probes, seed = fitted_se
        qc["fitted_component_se"] = component_statistics(
            qc, raw, scratch, layout, rare, common_bins, h, probes, seed)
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


def working_statistics(full, qc, common):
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
    for name in names:
        if name in kernels:
            chosen = [name]
        elif name in ("snp_sum", "total"):
            chosen = [k for k in kernels if k.startswith("snp:") or
                      (name == "total" and k == "residual_ibd")]
        elif name == "common_snp":
            chosen = ["snp:" + b for b in common]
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


def run(args):
    root = Path(args.matrices)
    manifest, ids, families, blocks, bins = load_bundle(root)
    if bool(args.design) != bool(args.grm):
        raise ValueError("Joint SNP + IBD needs both --design and --grm")
    common = list(args.common_bins or [])
    if len(set(common)) != len(common) or not set(common) <= {b[0] for b in bins}:
        raise ValueError("--common-bins must contain distinct names in the matrix manifest")
    ped = root / manifest["pedigree"]
    cols = ["family_id", "child_id", "mother_id", "father_id", "block_id"]
    rows = {r["child_id"]: (r["family_id"], r["block_id"]) for r in rdr_ibd.records(ped, cols)}
    if any(rows.get(i) != (f, b) for i, f, b in zip(ids, families, blocks)):
        raise ValueError("Matrix labels do not match the pedigree in the bundle")
    if args.pedigree is not None:
        # Parentage controls how Q was constructed; an edited pedigree requires rebuilding Q.
        def pedigree_rows(path):
            return sorted(tuple(r[k] for k in cols) for r in rdr_ibd.records(path, cols))
        if pedigree_rows(args.pedigree) != pedigree_rows(ped):
            raise ValueError("--pedigree differs from the one used to construct the SNP matrices")
    exclusions = [(r["family1"], r["family2"]) for r in
                  rdr_ibd.records(root / manifest["excluded_families"], ("family1", "family2"))]
    family_block = dict(zip(families, blocks))
    if (int(manifest.get("dependency_block_conflicts", 0)) > 0 or
            any(a in family_block and b in family_block and family_block[a] != family_block[b]
                for a, b in exclusions)):
        raise ValueError("Sharing or ancestry dependence splits families across pedigree blocks")
    yy, xx = rdr.phenotypes(SimpleNamespace(ids=ids), args.phenotypes, args.trait, args.covariates)
    measured = np.flatnonzero(np.isfinite(yy) & np.isfinite(xx).all(axis=1))
    if len(measured) == 0:
        raise ValueError("No eligible complete phenotype/covariate records")
    block_budget = getattr(args, "family_block_budget_mib", 0)
    if block_budget < 0:
        raise ValueError("--family-block-budget-mib must be nonnegative")
    requested = args.jackknife_groups
    fitted = getattr(args, "fitted_component_se", False)
    rare = list(getattr(args, "rare_bins", None) or [])
    if requested is None:
        requested = 0 if fitted else 12
    if fitted:
        if requested:
            raise ValueError("--fitted-component-se uses a single fit; set --jackknife-groups 0")
        if (not rare or not common or len(rare) != len(set(rare)) or set(rare) & set(common)
                or not set(rare) <= {b[0] for b in bins}):
            raise ValueError("Provide nonempty, disjoint --rare-bins and --common-bins from the manifest")
        if args.component_se_probes < 16 or args.component_se_seed < 0:
            raise ValueError("Specify at least 16 component SE probes and a nonnegative seed")
    elif rare:
        raise ValueError("--rare-bins requires --fitted-component-se")
    if requested != 0 and (requested < 3 or requested > len(set(blocks[measured]))):
        raise ValueError("--jackknife-groups must be zero or between 3 and the number of measured pedigree blocks")
    groups = jackknife_groups(blocks[measured], requested) if requested else np.array([], dtype=int)
    provider = None
    anchor_name = getattr(args, "ibd_anchor", "joint12")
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
                k_ibd, anchor, native = provider.for_roster(ids[take], yy[take], xx[take], families[take])
                ibd = (k_ibd, anchor)
            with tempfile.TemporaryDirectory(dir=args.work_dir, prefix="snipar-snp-fit-") as temp:
                options = {"family_block_budget_bytes": block_budget * 1024**2} if block_budget else {}
                if fitted:
                    options["fitted_se"] = (rare, args.component_se_probes, args.component_se_seed)
                if native is not None and anchor_name != "joint12":
                    options["ibd_anchor_h2"] = native["h2"]
                h, qc = estimate(yy[take], xx[take], families[take], bins, take, exclusions,
                                 Path(temp), common, ibd, args.between_only,
                                 **options)
        except (ValueError, ArithmeticError) as exc:
            raise ValueError(f"{label} fit: {exc}") from exc
        if native is not None:
            reference = "ibd_grdr" if anchor_name == "joint12" else "ibd_anchor_only"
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
    diagnostics = dict(trait=args.trait, covariates=args.covariates, common_bins=common,
                       se_method="pedigree_jackknife" if requested else "gaussian_working",
                       between_only=args.between_only, working_sibship_correlation=RHO,
                       jackknife_groups=requested, jackknife_group_sizes=np.bincount(groups).tolist(),
                       roster_n=len(ids), complete_n=len(measured),
                       fits=qc_rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    # All estimates and refits succeeded before any public result is published.
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".snp-fit-") as staging:
        stage = Path(staging)
        write_table(stage/"estimates.tsv", estimates)
        if fitted:
            write_table(stage/"fitted_components.tsv", qc_rows[0]["fitted_component_se"]["rows"])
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
    parser.add_argument("--matrices", type=Path, required=True, help="Directory from snipar-rdr snp-grm")
    parser.add_argument("--pedigree", type=Path, help="Optional verification against the matrix pedigree")
    parser.add_argument("--phenotypes", type=Path, required=True, help="Tab-separated ID, trait and covariates")
    parser.add_argument("--trait", required=True)
    parser.add_argument("--covariates", nargs="*", default=[])
    parser.add_argument("--common-bins", nargs="+", help="Named bins to sum for common-SNP heritability")
    parser.add_argument("--design", type=Path, help="Native snipar-rdr design for joint SNP + IBD")
    parser.add_argument("--grm", type=Path, help="Native reml-grm IBD archive matching --design")
    parser.add_argument("--jackknife-groups", type=int, help="Default 12, or zero with --fitted-component-se")
    parser.add_argument("--fitted-component-se", action="store_true",
                        help="Single-fit Gaussian intervals for rare and common tagged fractions")
    parser.add_argument("--rare-bins", nargs="+", help="Bins summed for the fitted rare-SNP interval")
    parser.add_argument("--component-se-probes", type=int, default=256,
                        help="Rademacher trace probes for rosters over 128 offspring (default 256)")
    parser.add_argument("--component-se-seed", type=int, default=87131)
    parser.add_argument("--between-only", action="store_true", help="Omit within-sibship SNP scores")
    parser.add_argument("--ibd-anchor", choices=("joint12", "sibling", "sibling_one_parent", "sibling_all_between"),
                        default="joint12", help="IBD score used in a joint SNP and segment-IBD fit")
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
    args = parser.parse_args(argv)
    try:
        run(args)
    except (ArithmeticError, ValueError, FileNotFoundError) as exc:
        parser.exit(2, str(exc)+"\n")


if __name__ == "__main__":
    main()
