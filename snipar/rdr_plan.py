"""Count phenotyped family designs and size the dense SNP calculation before fitting."""
import argparse
from collections import Counter, defaultdict
import itertools
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from . import rdr, rdr_inputs, rdr_ibd
from .rdr_snp_matrices import FamilyRoster


def _counts(names, families, classes, good, exclusions):
    """Counts are possible comparisons. Realized signed IBD may be zero."""
    modes = "SDT"
    sizes = Counter(str(f) for f in families[good])
    group = {}
    for k, label in enumerate(modes):
        n = [sizes[f] for f in names if classes[f] == k and sizes[f]]
        group[label] = dict(
            families=len(n),
            measured=sum(n),
            measured_sibships=sum(i >= 2 for i in n),
            pairs=sum(i * (i - 1) // 2 for i in n),
            contrasts=sum(i - 1 for i in n),
        )
    child = [group[j]["measured"] for j in modes]
    pairs = {
        modes[a] + modes[b]: child[a] * child[b]
        if a != b
        else child[a] * (child[a] - 1) // 2 - group[modes[a]]["pairs"]
        for a, b in itertools.combinations_with_replacement(range(3), 2)
    }
    for f, g in exclusions:
        if sizes[f] and sizes[g]:
            a, b = sorted((classes[f], classes[g]))
            pairs[modes[a] + modes[b]] -= sizes[f] * sizes[g]
    return dict(
        groups=group,
        measured=sum(child),
        measured_pairs=sum(row["pairs"] for row in group.values()),
        sibship_contrasts=sum(row["contrasts"] for row in group.values()),
        eligible_between_child_pairs=pairs,
    )


def family_information(measured, genotyped, parents, rho):
    """Expected information about one standardized direct effect at the null.

    The two terms arise from orthogonal measured sibling contrasts and the
    family mean. The mean is informative when a parent is typed or some
    genotyped siblings are unmeasured. Assumes complete, accurate calls.
    """
    if not (0 <= rho < 1):
        raise ValueError("Planning sibling correlation must be in [0, 1)")
    if not (0 <= measured <= genotyped and genotyped > 0 and parents in (0, 1, 2)):
        raise ValueError("Inconsistent counts in the family design")
    if not measured:
        return 0.0
    contrasts = (measured - 1) / (2 * (1 - rho))
    mean = 0.5 - (2 - parents) * measured / (4 * genotyped)
    return contrasts + mean / (1 + (measured - 1) * rho)


def sibling_information(sizes, rho, ibd_sd):
    """Expected within-sibship information for variable sharing at the null.

    Use all measured sibships of size >= 2. The nuisance model has
    individual and sibship variances in common across families. Independent
    centered IBD fluctuations have common variance ibd_sd**2. This is a
    local design approximation before mean-covariate projection. It excludes
    between-family information and autozygosity.
    """
    if not (0 <= rho < 1):
        raise ValueError("--sib-correlation must be in [0, 1)")
    if not (0 < ibd_sd <= 0.5):
        raise ValueError("--sibling-ibd-sd must be positive and at most 0.5")
    hist = Counter(k for k in sizes if k >= 2)
    nuisance = np.zeros((2, 2))
    cross = np.zeros_like(nuisance)
    total = 0.0
    pairs = 0
    for k, count in hist.items():
        n_pairs = count * (k * (k - 1) // 2)
        pairs += n_pairs
        # Inverse covariance has eigenvalues a on the contrasts, c on
        # the family mean, with diagonal d and off-diagonal b.
        a = 1.0 / (1 - rho)
        c = 1.0 / (1 + (k - 1) * rho)
        b = (c - a) / k
        d = a + b
        total += n_pairs * (d * d + b * b)
        # Trace with each nuisance kernel for one edge. All edge
        # cross-terms vanish in expectation, even within the sibship.
        t = np.array([(c * c - a * a) / k, c * c])
        cross += n_pairs * np.outer(t, t)
        nuisance += (
            0.5
            * count
            * np.array([[(k - 1) * a * a + c * c, k * c * c], [k * c * c, k * k * c * c]])
        )
    loss = float(np.trace(np.linalg.solve(nuisance, cross))) if pairs else 0.0
    info = float(ibd_sd**2 * max(0.0, total - loss)) if pairs > 1 else 0.0
    return dict(
        measured_pairs=int(pairs),
        measured_sibships=int(sum(hist.values())),
        sib_correlation=rho,
        sharing_sd=ibd_sd,
        known_variance_information=float(total * ibd_sd**2),
        null_information=info,
        approximate_null_se=info**-0.5 if info else None,
        assumed_model="Within sibships only, Gaussian null, common individual and sibship variances, uncorrelated IBD fluctuations",
    )


def _marker_plan(family, classes, good, exclusions, rho, meff):
    """Weak-effect SNP design comparison before genotypes are loaded.

    This predicts information in *between-family* equations with a common LD
    structure across independent families. Do not substitute it for the
    measured sampling SE, or for IBD information in a population isolate.
    """
    if not (0 <= rho < 1):
        raise ValueError("--sib-correlation must be in [0, 1)")
    if meff is not None and (not np.isfinite(meff) or meff < 1):
        raise ValueError("--effective-markers must be finite and at least 1")
    counts = Counter(family[good])
    all_counts = Counter(family)
    names = sorted(counts)
    idx = {name: i for i, name in enumerate(names)}
    skip = [(idx[f], idx[g]) for f, g in exclusions if f in idx and g in idx]

    def pair_sum(coeff):
        positive = coeff > 0
        n = int(positive.sum())
        if n * (n - 1) // 2 == sum(positive[i] and positive[j] for i, j in skip):
            return 0.0
        total = (np.sum(coeff) ** 2 - coeff @ coeff) / 2
        return max(0.0, float(total - sum(coeff[i] * coeff[j] for i, j in skip)))

    size = np.array([counts[f] for f in names], dtype=float)
    alone = np.array([family_information(counts[f], counts[f], 0, rho) for f in names])
    sibs = np.array([family_information(counts[f], all_counts[f], 0, rho) for f in names])

    def observed(f, duos):
        p = classes[f]
        return family_information(counts[f], all_counts[f], p if duos or p != 1 else 0, rho)

    no_duo = np.array([observed(f, False) for f in names])
    all_typed = np.array([observed(f, True) for f in names])
    # Every product of two sibling differences from f and g carries a factor
    # m_f m_g in the family-centred representation of the unweighted regression.
    den = pair_sum(size**2 * alone)
    raw = pair_sum(size * alone) ** 2 / den if den else 0.0
    totals = dict(
        unweighted_sibling_pairs=raw,
        measured_siblings=pair_sum(alone),
        genotyped_siblings=pair_sum(sibs),
        no_one_parent_phase=pair_sum(no_duo),
        complete_one_parent_phase=pair_sum(all_typed),
    )
    out = dict(
        sib_correlation=rho,
        effective_markers=meff,
        assumed_model="Between-family SNP scores at the null under homogeneous LD, independent families and complete genotypes",
        information_times_effective_markers=totals,
        relative_to_unweighted_sibling_pairs={
            k: v / raw if raw else None for k, v in totals.items()
        },
    )
    if meff is not None:
        out["approximate_null_se"] = {
            k: float(np.sqrt(meff / v)) if v > 0 else None for k, v in totals.items()
        }
    return out


def ibd_planning(within, products, per_million):
    """Combine within and between IBD information at the independent-family null.

    per_million is the calibrated expected information for one million
    units of eligible I_f I_g, in the same diploid IBD units as within.
    It is not a raw number of pairs or a SNP effective marker count.
    """
    if not np.isfinite(per_million) or per_million < 0:
        raise ValueError("--ibd-information-per-million must be nonnegative and finite")
    if not np.isfinite(within) or within < 0:
        raise ValueError("Invalid within-family information")
    out = {}
    for name in (
        "measured_siblings",
        "genotyped_siblings",
        "no_one_parent_phase",
        "complete_one_parent_phase",
    ):
        opportunities = products[name]
        if not np.isfinite(opportunities) or opportunities < 0:
            raise ValueError("Invalid family information product")
        between = per_million * (opportunities / 1e6)
        total = within + between
        if not np.isfinite(total):
            raise ValueError("Non-finite IBD information")
        out[name] = dict(
            eligible_products=opportunities,
            between_information=between,
            total_information=total,
            approximate_null_se=total ** (-0.5) if total else None,
        )
    return dict(
        within_information=within,
        information_per_million=per_million,
        designs=out,
        assumed_model="Local IBD design model with independently segregating families, homogeneous sharing opportunities and a common slope. Replace with working SEs after fitting.",
    )


def correlation_plan(ordered_pairs, effective_markers, h1, h2, rg, rp):
    """Plan the sampling covariance of a standardized genetic covariance triple.

    Match the null information with L(L-1) weighted, ordered family pairs.
    The finite-signal correction comes from independent Gaussian marker rows
    with fixed direct effects. No observed relationship matrices enter here.
    """
    if (
        not np.isfinite([ordered_pairs, effective_markers, h1, h2, rg, rp]).all()
        or ordered_pairs < 0
        or effective_markers < 1
        or not (0 < h1 <= 1 and 0 < h2 <= 1)
        or abs(rg) > 1
        or abs(rp) >= 1
    ):
        raise ValueError("Check the assumed genetic variances, correlations and marker count")
    c = rg * np.sqrt(h1 * h2)
    G = np.array([[h1, c], [c, h2]])
    P = np.array([[1.0, rp], [rp, 1.0]])
    if np.linalg.eigvalsh(P - G)[0] < -1.0e-10:
        raise ValueError(
            "The assumed genetic and phenotype correlations imply negative residual variance"
        )
    if not ordered_pairs:
        return None
    length = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * ordered_pairs))
    v = np.zeros((3, 3))
    cells = [(0, 0), (0, 1), (1, 1)]
    for i, (a, b) in enumerate(cells):
        for j, (d, e) in enumerate(cells):
            null = P[a, d] * P[b, e] + P[a, e] * P[b, d]
            mixed = P[a, d] * G[b, e] + P[a, e] * G[b, d] + P[b, d] * G[a, e] + P[b, e] * G[a, d]
            signal = G[a, d] * G[b, e] + G[a, e] * G[b, d]
            v[i, j] = (
                effective_markers * null
                + length * mixed
                + 2 * (length - 1.0) * signal
                + 2 * G[a, b] * G[d, e]
            ) / ordered_pairs
    gradient = np.array([-0.5 * rg / h1, 1.0 / np.sqrt(h1 * h2), -0.5 * rg / h2])
    return dict(
        assumed_h2_1=h1,
        assumed_h2_2=h2,
        assumed_rg=rg,
        assumed_rp=rp,
        equivalent_rows=float(length),
        covariance=v.tolist(),
        se_c12=float(np.sqrt(v[1, 1])),
        se_rg=float(np.sqrt(gradient @ v @ gradient)),
        weak_denominator=bool(min(h1 / np.sqrt(v[0, 0]), h2 / np.sqrt(v[2, 2])) < 1.96),
    )


def _overlaps(result, args, masks, roster, names, classes):
    """Use the actual pairwise intersection, retaining genotyped references."""
    family = roster.family
    result["trait_pairs"] = []
    for a, b in itertools.combinations(masks, 2):
        good = masks[a] & masks[b]
        counts = _counts(names, family, classes, good, roster.exclusions)
        marker = _marker_plan(
            family, classes, good, roster.exclusions, args.sib_correlation, args.effective_markers
        )
        row = dict(trait1=a, trait2=b, **counts, marker_planning=marker)
        if args.rg_model is not None:
            row["projection_model"] = (
                "Between-family Gaussian marker approximation, "
                "known phenotype scales, no study overlap"
            )
            row["projections"] = {
                k: correlation_plan(2 * v, args.effective_markers, *args.rg_model)
                for k, v in marker["information_times_effective_markers"].items()
            }
        result["trait_pairs"].append(row)


def plan(args):
    if args.bins < 1 or args.probes < 1 or args.tile_mib <= 0:
        raise ValueError("The bin, probe and tile counts must be positive")
    if not args.traits or len(set(args.traits)) != len(args.traits):
        raise ValueError("Use distinct trait names")
    pairs = bool(getattr(args, "trait_pairs", False) or getattr(args, "rg_model", None) is not None)
    if pairs and len(args.traits) < 2:
        raise ValueError("Supply two or more traits for phenotype overlap planning")
    if getattr(args, "rg_model", None) is not None and args.effective_markers is None:
        raise ValueError("--rg-model requires --effective-markers")
    per_million = getattr(args, "ibd_information_per_million", None)
    if per_million is not None and getattr(args, "sibling_ibd_sd", None) is None:
        raise ValueError("--ibd-information-per-million requires --sibling-ibd-sd")
    masks_by_trait = {}
    typed = list(rdr_inputs.participant_ids(args.genotyped))
    if len(set(typed)) != len(typed) or set(typed) & rdr_ibd.MISSING:
        raise ValueError("Missing or duplicate genotype IDs")
    roster = FamilyRoster(typed, args.pedigree)
    n = len(roster.ids)
    family = roster.family
    names = [str(v) for v in family[roster.family_starts]]
    classes = dict(zip(names, roster.typed_parent_counts.tolist()))
    counts = Counter(family)
    supported = None
    support = {}
    if args.origins and not args.mask:
        raise ValueError("--origins needs a callable --mask on the same map")
    if args.mask:
        masks, genome, origins = rdr_ibd.mask_and_origins(args.mask, args.origins)
        qc = defaultdict(int)
        qc["one_parent_origin_fractions"] = []
        active, _ = rdr_ibd.family_input(args, masks, genome, origins, qc, allow_empty=True)
        supported = {str(f.name): len(f.known) for f in active}
        support = {
            str(f.name): float(f.origin_fraction) if f.known else 0.0
            for f in active
            if f.n_typed_parents == 1
        }
    result = dict(
        genotyped_people=len(typed),
        genotyped_offspring=n,
        genotyped_families=len(names),
        families_by_typed_parents=dict(
            zip("SDT", np.bincount(roster.typed_parent_counts, minlength=3).tolist())
        ),
        eligible_genotyped_sib_pairs=int(sum(k * (k - 1) // 2 for k in counts.values())),
        excluded_family_pairs=len(roster.exclusions),
        dependency_block_conflicts=roster.dependency_block_conflicts,
        bins=args.bins,
        matrix_input_bytes=8 * args.bins * n * n,
        origin_support_checked=supported is not None,
        traits={},
    )
    for trait in args.traits:
        y, x = rdr.phenotypes(
            SimpleNamespace(ids=roster.ids), args.phenotypes, trait, args.covariates, **rdr_inputs.sample_options(args)
        )
        measured = np.isfinite(y) & np.isfinite(x).all(axis=1)
        if pairs:
            masks_by_trait[trait] = measured
        label = _counts(names, family, classes, measured, roster.exclusions)
        label["marker_planning"] = _marker_plan(
            family,
            classes,
            measured,
            roster.exclusions,
            getattr(args, "sib_correlation", 0.2),
            getattr(args, "effective_markers", None),
        )
        sharing_sd = getattr(args, "sibling_ibd_sd", None)
        if sharing_sd is not None:
            label["sibling_planning"] = sibling_information(
                Counter(family[measured]).values(),
                getattr(args, "sib_correlation", 0.2),
                sharing_sd,
            )
            if per_million is not None:
                label["ibd_planning"] = ibd_planning(
                    label["sibling_planning"]["null_information"],
                    label["marker_planning"]["information_times_effective_markers"],
                    per_million,
                )
        if supported is not None:
            ibd = measured & np.isin(family, list(supported))
            label["after_origin_policy"] = _counts(
                list(supported), family, supported, ibd, roster.exclusions
            )
            if sharing_sd is not None:
                label["after_origin_policy"]["sibling_planning"] = sibling_information(
                    Counter(family[ibd]).values(), getattr(args, "sib_correlation", 0.2), sharing_sd
                )
                if per_million is not None:
                    design = _marker_plan(
                        family, supported, ibd, roster.exclusions, args.sib_correlation, None
                    )
                    after = label["after_origin_policy"]
                    after["ibd_planning"] = ibd_planning(
                        after["sibling_planning"]["null_information"],
                        design["information_times_effective_markers"],
                        per_million,
                    )
            label["measured_excluded_without_origin"] = int(measured.sum() - ibd.sum())
            den = sum(classes[f] == 1 for f in family[measured])
            label["one_parent_map_coverage"] = (
                sum(support.get(f, 0.0) for f in family[measured]) / den if den else None
            )
        m = label["measured"]
        label["measured_blocks"] = len(set(roster.block[measured]))
        label["covariate_rank"] = (
            int(np.linalg.matrix_rank(np.column_stack((np.ones(m), x[measured])))) if m else 0
        )
        # For joint SNP + IBD, including all marker distances when available.
        scores = args.bins + 2 + (args.bins + 1 if label["measured_pairs"] else 0)
        width = min(m, (args.tile_mib * 1024**2) // (8 * max(m, 1) * (3 * args.bins + 15)))
        label["storage_bytes"] = dict(
            one_dense_double=8 * m * m,
            dense_fit_scratch_with_fitted_se=8 * m * m * (args.bins + 1 + scores),
            tiled_snp_score_scratch=0,
            one_probe_bank=8 * m * args.probes,
            tile_budget=args.tile_mib * 1024**2,
        )
        # The direct randomized route keeps feature actions, not SNP GRMs.
        # These are dominant accumulators, not an upper bound on process RSS.
        b = min(m, args.probes) if m <= 1024 else args.probes
        p = len(args.covariates) + 1
        label["storage_bytes"].update(
            one_contrast_matrix=8 * label["sibship_contrasts"] ** 2,
            one_trio_matrix=8 * label["groups"]["T"]["measured"] ** 2,
            connected_trio_pilot_workspace=14 * 8 * label["groups"]["T"]["measured"] ** 2,
            connected_trio_converged_workspace=24 * 8 * label["groups"]["T"]["measured"] ** 2,
            exact_joint_ibd_score=8 * m * m,
            randomized_joint_ibd_score=0,
            randomized_point_actions=8 * m * args.bins * (2 * b + 3 * p + 2),
            randomized_fitted_actions=8 * m * args.bins * (5 * b + 3 * p + 3),
        )
        # IBD density and covariate rank after projection are not yet
        # known at planning time. Give both dense numerical costs and
        # leave solver selection to the fit on the measured roster.
        from .rdr_power.contrast_plan import Settings, workspace_bytes
        d = label["sibship_contrasts"]
        exact, iterative = workspace_bytes(
            d, min(d, len(args.covariates)), pairs=0, external_nnz=0,
            sparse=False, settings=Settings()
        )
        label["storage_bytes"].update(
            exact_contrast_workspace=exact, dense_lanczos_workspace=iterative
        )
        label["randomized_probes_planned"] = b
        label["tile_row_limit"] = width
        label["checks"] = []
        if m <= len(args.covariates) + 1 or label["covariate_rank"] != 1 + len(args.covariates):
            label["checks"].append(
                "Empty roster, exhausted residual degrees of freedom or rank-deficient covariates"
            )
        if m and width < max(Counter(family[measured]).values()):
            label["checks"].append("Increase --tile-mib to hold the largest sibship")
        if not len(set(family[measured])) > 1:
            label["checks"].append("No measured comparison between two families")
        if label.get("measured_excluded_without_origin", 0):
            label["checks"].append(
                "Align the SNP and IBD phenotype rosters after excluding unsupported lone duos"
            )
        if supported is None and label["groups"]["D"]["measured"]:
            label["checks"].append("Check parental origin support with --mask and --origins")
        if roster.dependency_block_conflicts:
            label["checks"].append(
                "Some overlapping or direct-lineage families span pedigree blocks"
            )
        if not label["measured_pairs"]:
            label["checks"].append(
                "No measured sibling pairs. Check which reduced estimators are available"
            )
        result["traits"][trait] = label
    if pairs:
        _overlaps(result, args, masks_by_trait, roster, names, classes)
    return result


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr plan", description=__doc__)
    p.add_argument("--phenotypes", "--phenofile", required=True, type=Path)
    for key in ("pedigree", "genotyped"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--pheno", "--traits", "--phen", dest="traits", nargs="+", default=["y"])
    p.add_argument(
        "--trait-pairs",
        action="store_true",
        help="Count pairwise phenotype overlap for all selected traits",
    )
    p.add_argument(
        "--rg-model",
        nargs=4,
        type=float,
        metavar=("H2_1", "H2_2", "RG", "RP"),
        help="Assumed standardized genetic variances and correlations, same model for each pair. Requires --effective-markers",
    )
    rdr_inputs.add_sample_options(p)
    p.add_argument("--covariates", nargs="*", default=[])
    p.add_argument("--mask", type=Path, help="Callable cM mask for checking origin support")
    p.add_argument("--origins", type=Path, help="Observed cM copy assignments")
    p.add_argument("--origin-policy", choices=("partial", "fallback", "strict"), default="partial")
    p.add_argument("--bins", type=int, default=8)
    p.add_argument(
        "--probes",
        type=int,
        default=128,
        help="Probe count for sizing each set of randomized marker products (default 128)",
    )
    p.add_argument("--tile-mib", type=int, default=512)
    p.add_argument(
        "--sib-correlation",
        type=float,
        default=0.2,
        help="Assumed within-family phenotype correlation for planning (default 0.2)",
    )
    p.add_argument(
        "--sibling-ibd-sd",
        type=float,
        help="SD of realized diploid sharing about 0.5 for a sibling-only null SE",
    )
    p.add_argument(
        "--ibd-information-per-million",
        type=float,
        help="IBD information per million weighted family products. With --sibling-ibd-sd, project total h2 SE across all observed family designs",
    )
    p.add_argument(
        "--effective-markers",
        type=float,
        help="Optional LD-adjusted effective marker count for planning between-family SNP SEs",
    )
    p.add_argument(
        "--out", type=Path, help="Optional aggregate JSON. No participant IDs are written."
    )
    args = rdr_inputs.resolve_columns(p.parse_args(argv))
    try:
        result = plan(args)
        if args.out:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            with args.out.open("x") as f:
                json.dump(result, f, indent=2, allow_nan=False)
                f.write("\n")
        print("Trait\tMeasured\tS\tD\tT\tSibling_pairs\tContrasts\tBlocks\tSNP_input_GiB")
        for key, row in result["traits"].items():
            print(
                key,
                row["measured"],
                *[row["groups"][c]["measured"] for c in "SDT"],
                row["measured_pairs"],
                row["sibship_contrasts"],
                row["measured_blocks"],
                round(result["matrix_input_bytes"] / 2**30, 3),
                sep="\t",
            )
            for check in row["checks"]:
                print(f"{key} — {check}")
        if result.get("trait_pairs"):
            print("Trait1\tTrait2\tBoth_measured\tSibling_pairs\tApproximate_marker_rg_SE")
            for row in result["trait_pairs"]:
                pred = row.get("projections", {}).get("complete_one_parent_phase")
                print(
                    row["trait1"],
                    row["trait2"],
                    row["measured"],
                    row["measured_pairs"],
                    round(pred["se_rg"], 5) if pred else "NA",
                    sep="\t",
                )
    except (ValueError, OSError) as exc:
        p.exit(2, str(exc) + "\n")
