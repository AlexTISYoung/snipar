"""Fit a single restricted likelihood to all estimable observed family contrasts."""
import argparse
import json
import os
from pathlib import Path
import tempfile

import numpy as np
from scipy import sparse, stats

from snipar import rdr_inputs

from .rdr_mixed_likelihood import MixedLikelihood
from .rdr_reml_design import families, prepare, read_outcome
from .rdr_reml_grm import build, load
from .rdr_power.cli import jackknife_groups


def grm_main(argv):
    p = argparse.ArgumentParser(
        prog="snipar-rdr reml-grm",
        description="Stream a sparse diploid IBD matrix for marker analysis, optional IBD models or family REML.",
    )
    for k in ("genotyped", "segments", "mask", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--hbd", type=Path,
                   help="Same HBD tracts as the design. Omit only with complete native sibling HBD coverage.")
    p.add_argument("--sibling-design", type=Path, help="use the phased sibling relationships already integrated in this RDR design")
    roster = p.add_mutually_exclusive_group()
    roster.add_argument("--offspring-only", action="store_true", default=None,
                        help="keep all design offspring, including unphenotyped siblings "
                             "(default with --sibling-design)")
    roster.add_argument("--all-genotyped", dest="offspring_only", action="store_false", default=None,
                        help="include parent-only rows for reml-prepare or reml "
                             "(default without --sibling-design)")
    p.add_argument("--grm-buffer-mib", type=int, default=256,
                   help="stream GRM assembly in row partitions with this many MiB of array workspace "
                        "(default 256, 0 uses in-memory assembly). SQLite, I/O and later fits are separate.")
    p.add_argument("--tmpdir", type=Path, help="local scratch for segment sort and optional row partitions")
    build(**vars(p.parse_args(argv)))


def fit_design(directory, outcomes, household, with_se):
    ids = np.load(directory / "measured_ids.npy")
    with np.load(directory / "roster.npz") as roster:
        X, blocks = roster["X"], roster["blocks"]
        if "eligible" in roster:
            actual = {
                i for i in roster["eligible"] if i in outcomes and np.isfinite(outcomes[i]).all()
            }
            if actual != set(ids):
                raise ValueError(
                    "Phenotype mask differs from the prepared design; build a new design for this mask"
                )
    current_x = np.column_stack((np.ones(len(ids)), np.asarray([outcomes[i][1:] for i in ids])))
    if not np.array_equal(X, current_x):
        raise ValueError("Covariate values differ from the prepared design")
    y = np.array([outcomes[k][0] for k in ids])
    E = np.load(directory / "eigenvectors.npy", mmap_mode="r")
    yc = E.T @ (sparse.load_npz(directory / "contrast_map.npz") @ y)
    ym = sparse.load_npz(directory / "mean_map.npz") @ y
    residual = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    vp = float(residual @ residual / len(ids))
    if not np.isfinite(vp) or vp <= 0:
        raise ValueError("Positive complete-case phenotype variance is required")
    with np.load(directory / "design.npz") as k:
        fields = dict(k)
    n_mean = len(ym)
    simple = (
        not len(yc)
        or not n_mean
        or np.ptp(fields["lam"]) <= 1e-12
        or (not np.any(fields["Xc"]) and fields["Xm"].shape[1] >= n_mean)
    )
    # Tiny cohorts may have proportional nuisance components. Resolve their
    # observable span explicitly rather than trusting a singular optimizer.
    if simple or len(yc) + n_mean <= 150:
        from .rdr_reml_subsets import fit_subset

        result = fit_subset(fields, yc, ym, household=household)
        names = result["names"]
    else:
        if not household:
            fields.pop("Hm", None)
        result = MixedLikelihood(**fields).fit(yc, ym, compute_se=with_se)
        names = ["a", "b", "c", "e"] + (["h"] if household else [])
    if not result["converged"]:
        raise ValueError(f"REML did not converge (scaled score {result['score_norm']:.5g})")
    theta = dict(zip(names, map(float, result["theta"])))
    h2 = theta["a"] / vp
    se = result.get("se_a")
    se = float(se) if se is not None and np.isfinite(se) else None
    tol = result.get("score_norm")
    covariance = result.get("covariance")
    valid_cov = covariance is not None and np.isfinite(covariance).all()
    report = dict(
        components=theta,
        component_order=list(names),
        phenotypic_variance=vp,
        h2=h2,
        model_se_va=se,
        model_se_h2_fixed_vp=None if se is None else se / vp,
        model_interval_h2_fixed_vp=None
        if se is None
        else [h2 - 1.959964 * se / vp, h2 + 1.959964 * se / vp],
        component_covariance=np.asarray(covariance).tolist() if valid_cov else None,
        iterations=int(result["iterations"]),
        scaled_score=None if tol is None else float(tol),
        converged=True,
        dropped_nuisance=result.get("dropped", []),
    )
    return report, ids, blocks


def run(a):
    data = read_outcome(a.phenotypes, a.trait, a.covariates, **rdr_inputs.sample_options(a))
    if a.jackknife_groups in (1, 2) or a.jackknife_groups < 0:
        raise ValueError("Choose zero or at least three jackknife groups")
    with tempfile.TemporaryDirectory(dir=a.tmpdir) as tmp:
        base = Path(tmp)
        if a.prepared is None:
            if a.grm is None or a.pedigree is None:
                raise ValueError("Supply --grm and --pedigree, or --prepared")
            K, raw_ids = load(a.grm, a.grm_ids, require_parents=True)
            homes = families(a.pedigree, raw_ids)
            target = base / "full"
            meta = prepare(K, raw_ids, homes, data, target)
        else:
            if a.jackknife_groups:
                raise ValueError(
                    "Grouped refits require --grm and --pedigree for the reduced masks"
                )
            if any(x is not None for x in (a.grm, a.grm_ids, a.pedigree)):
                raise ValueError("Specify one design source")
            target = a.prepared
            meta = json.loads((target / "metadata.json").read_text())
            if meta["covariates"] != a.covariates:
                raise ValueError("Covariate names differ from the prepared design")
        report, ids, blocks = fit_design(target, data, not a.no_household, True)
        report.update(
            trait=a.trait,
            covariates=a.covariates,
            design=meta,
            shared_home_requested=not a.no_household,
            jackknife=None,
        )
        if a.jackknife_groups:
            groups = jackknife_groups(blocks, a.jackknife_groups)
            if groups is None:
                raise ValueError(
                    "At least three distinct family blocks required for grouped jackknife"
                )
            reps = []
            for group in np.unique(groups):
                excluded = set(ids[groups == group])
                reduced = {k: v for k, v in data.items() if k not in excluded}
                with tempfile.TemporaryDirectory(dir=base) as sub:
                    try:
                        prepare(K, raw_ids, homes, reduced, sub)
                        rep = fit_design(Path(sub), reduced, not a.no_household, False)[0]
                    except (ValueError, np.linalg.LinAlgError) as err:
                        raise ValueError(
                            f"Jackknife group {group} could not be refit: {err}"
                        ) from err
                    reps.append((rep["h2"], rep["components"]["a"]))
            g = len(reps)
            se_h, se_a = np.sqrt(g - 1) * np.std(reps, axis=0)
            delta = stats.t.ppf(0.975, g - 1) * se_h
            report["jackknife"] = dict(
                groups=g,
                group_sizes=np.bincount(groups).tolist(),
                se_h2=se_h,
                se_va=se_a,
                interval_h2=[report["h2"] - delta, report["h2"] + delta],
                delete_estimates=np.asarray(reps).tolist(),
                delete_columns=["h2", "va"],
            )
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return report


def main(argv):
    p = argparse.ArgumentParser(prog="snipar-rdr reml", description=__doc__)
    p.add_argument("--phenotypes", "--phenofile", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    for k in ("grm", "pedigree", "prepared"):
        p.add_argument("--" + k, type=Path)
    p.add_argument(
        "--grm-ids",
        type=Path,
        help="ID array for an externally supplied SciPy CSR NPZ, in matrix order",
    )
    p.add_argument("--pheno", "--phen", "--trait", dest="trait", default="y")
    rdr_inputs.add_sample_options(p)
    p.add_argument("--covariates", nargs="*", default=[])
    p.add_argument(
        "--no-household", action="store_true", help="Fit the original four RDR covariance terms"
    )
    p.add_argument(
        "--jackknife-groups",
        type=int,
        default=0,
        help="Full grouped refits to include phenotypic-variance uncertainty",
    )
    p.add_argument("--tmpdir", type=Path)
    result = run(rdr_inputs.resolve_columns(p.parse_args(argv)))
    print(f"Joint REML h2={result['h2']:.6g}; model SE(VA)={result['model_se_va']}")


def prepare_main(argv):
    p = argparse.ArgumentParser(
        prog="snipar-rdr reml-prepare",
        description="Prepare a reusable joint REML design for a specified observation mask and covariates.",
    )
    p.add_argument("--phenotypes", "--phenofile", required=True, type=Path)
    for k in ("grm", "pedigree", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--grm-ids", type=Path)
    p.add_argument("--pheno", "--phen", "--trait", dest="trait", default="y")
    rdr_inputs.add_sample_options(p)
    p.add_argument("--covariates", nargs="*", default=[])
    a = rdr_inputs.resolve_columns(p.parse_args(argv))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    if a.out.exists():
        raise FileExistsError(f"Choose an unused design path: {a.out}")
    K, ids = load(a.grm, a.grm_ids, require_parents=True)
    homes = families(a.pedigree, ids)
    data = read_outcome(a.phenotypes, a.trait, a.covariates, **rdr_inputs.sample_options(a))
    with tempfile.TemporaryDirectory(dir=a.out.parent) as temp:
        dest = Path(temp) / "design"
        meta = prepare(K, ids, homes, data, dest)
        meta["covariates"] = a.covariates
        (dest / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
        os.rename(dest, a.out)
    print(f"Prepared {meta['restricted_dimension']} restricted coordinates")
