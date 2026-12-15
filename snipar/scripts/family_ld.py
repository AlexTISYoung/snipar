#!/usr/bin/env python
"""Direct-effect SNP heritability and genetic correlation from a reusable family LD reference."""
import argparse
import glob
import json
import tempfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from snipar.family_ld import VARIANT, fit_moments, read_sumstats
from snipar.genotype_cli import add_analysis_pedigree_options, add_vcf_options
from snipar.numrange import parseNumRange, NumRangeAction


def files(patterns):
    paths = []
    for pattern in patterns:
        if "@" in pattern:
            matches = [pattern.replace("@", str(c)) for c in range(1, 23)]
            matches = [p for p in matches if Path(p).is_file()]
        else:
            matches = [pattern] if Path(pattern).is_file() else sorted(glob.glob(pattern))
        if not matches:
            raise ValueError(f"No files match {pattern}")
        paths.extend(matches)
    if len({Path(p).resolve() for p in paths}) != len(paths):
        raise ValueError("A file was supplied more than once")
    return paths


def variance_from_summaries(paths):
    """Use snipar's own model phenotype scale; text effective N and effects are rounded."""
    variances = []
    for path in paths:
        if h5py.is_hdf5(path):
            with h5py.File(path, "r") as f:
                sigmas = [float(f[key][()]) for key in f if key.startswith("sigma_")]
            if not sigmas:
                return None
            variances.append(sum(sigmas))
        else:
            header = pd.read_csv(path, sep=r"\s+", nrows=0).columns
            if not {"freq", "direct_SE", "direct_N"}.issubset(header):
                return None
            d = pd.read_csv(path, sep=r"\s+", usecols=["freq", "direct_SE", "direct_N"])
            a = 2 * d.freq * (1 - d.freq) * d.direct_SE**2 * d.direct_N
            ok = np.isfinite(a) & (a > 0)
            if not ok.any():
                return None
            variances.append(float(a[ok].median()))
    med = float(np.median(variances))
    if not np.isfinite(med) or med <= 0 or any(abs(v / med - 1) > 0.02 for v in variances):
        return None
    return med


def fit_cli(args):
    has_genotypes = any(getattr(args, k, None) is not None for k in ("bed", "bgen", "vcf"))
    if bool(args.cache) == has_genotypes:
        raise ValueError(
            "Supply either an existing --cache or observed genotypes with their relationship inputs"
        )
    if args.cache:
        if args.write_cache:
            raise ValueError("--write-cache is for a newly computed reference")
        return _fit_files(args, files(args.cache))
    with tempfile.TemporaryDirectory(dir=args.tmpdir) as temp:
        run = argparse.Namespace(**vars(args))
        run.out = args.write_cache or str(Path(temp) / "chr@.npz")
        paths = score_cli(run)
        return _fit_files(args, paths)


def _fit_files(args, paths):
    refs, seen, modes = [], set(), set()
    for file in paths:
        with np.load(file, allow_pickle=False) as d:
            columns = [*VARIANT, "ld", "segvar", "scale"]
            if args.probe_iv:
                columns.extend(("ld_even", "ld_odd"))
            ref = pd.DataFrame({k: d[k] for k in columns})
            modes.add(str(d["reference_mode"]))
        chrom = ref.chrom.unique()
        if len(chrom) != 1 or chrom[0] in seen:
            raise ValueError("Supply each chromosome cache exactly once")
        seen.add(chrom[0])
        refs.append(ref)
    if len(modes) != 1:
        raise ValueError("The supplied reference caches use different reference modes")
    ref = pd.concat(refs, ignore_index=True)
    M = len(ref)
    factor = np.mean(ref.segvar / ref.scale**2)
    ref["chrom_order"] = ref.chrom.astype(int)
    merged = ref.sort_values(["chrom_order", "pos", "snp"])
    paths = [files(args.sumstats)] if args.command == "h2" else [files(args.trait1), files(args.trait2)]
    match_counts = []
    for j, inputs in enumerate(paths):
        summary = read_sumstats(inputs)
        z = merged.merge(
            summary,
            how="inner",
            on=["chrom", "pos", "snp"],
            suffixes=("", "_trait"),
            validate="one_to_one",
        )
        direct = (z.a1 == z.a1_trait) & (z.a2 == z.a2_trait)
        reverse = (z.a1 == z.a2_trait) & (z.a2 == z.a1_trait)
        match_counts.append(
            dict(
                input=len(summary), position_id=len(z), allele_mismatch=int((~(direct | reverse)).sum())
            )
        )
        z[f"b{j}"] = z.beta * np.where(reverse, -1, 1)
        z[f"s{j}"] = z.se
        merged = z[direct | reverse].drop(columns=["a1_trait", "a2_trait", "beta", "se"])
    trait_count = len(paths)
    b = merged[[f"b{j}" for j in range(trait_count)]].to_numpy()
    se = merged[[f"s{j}" for j in range(trait_count)]].to_numpy()
    usable = np.isfinite(merged.ld) & np.all(np.isfinite(b) & np.isfinite(se) & (se > 0), axis=1)
    merged, b, se = merged.loc[usable], b[usable], se[usable]
    if not len(b):
        raise ValueError("No informative shared test SNPs after allele harmonization")
    if args.blocks or len(merged.chrom.unique()) == 1:
        num = min(args.blocks or 20, len(merged))
        block = np.arange(len(merged)) * num // len(merged)
        scheme = "contiguous equal-count genomic blocks"
    else:
        block = merged.chrom.to_numpy()
        scheme = "autosome deletion"
    if args.phenotype_variances:
        vy = args.phenotype_variances
        if len(vy) != trait_count:
            raise ValueError("Supply one reporting phenotype variance per trait")
        scale_source = "user"
    else:
        vy = [variance_from_summaries(inputs) for inputs in paths]
        scale_source = (
            "snipar null-model sum of variance components (text reconstructed from effective N)"
        )
        if args.command == "h2" and vy[0] is None:
            raise ValueError(
                "Supply --phenotype-variances VY because the summary has no consistent phenotype scale"
            )
    instrument = merged[["ld_even", "ld_odd"]].to_numpy() if args.probe_iv else None
    result = fit_moments(
        merged.ld.to_numpy(), b, se, block, M, seg_factor=factor, phenotype_vars=vy, probe_ld=instrument
    )
    result.update(
        reference_mode=modes.pop(),
        probe_iv=args.probe_iv,
        block_scheme=scheme,
        matched=match_counts,
        phenotype_variances=vy,
        phenotype_scale=scale_source,
    )
    # JSON null denotes unidentifiable ratios or an unavailable delete-block SE.
    for values in result["metrics"].values():
        for key, value in values.items():
            if not np.isfinite(value):
                values[key] = None
    Path(args.out).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def reference_options(r):
    r.add_argument("--bed", help="Observed PLINK BED prefix, optionally with @")
    r.add_argument("--bgen", help="Observed BGEN prefix, optionally with @")
    add_vcf_options(r, bgen_quality=True)
    add_analysis_pedigree_options(r)
    r.add_argument(
        "--keep", help="One eligible proband IID per line; their genotyped relatives supply contrasts"
    )
    r.add_argument("--chr_range", type=parseNumRange, nargs="*", action=NumRangeAction)
    r.add_argument("--map", "--parent-origin-map", help="DuoHMM recombination map as for gwas.py; optional @")
    r.add_argument(
        "--scale-file",
        help="Shared CHR SNP A1 A2 SCALE table; optional POS. Defines causal panel/units.",
    )
    group = r.add_mutually_exclusive_group()
    group.add_argument(
        "--grm", help="KING IBD .seg edges used to keep related reference families together"
    )
    group.add_argument("--grmgz", help="GCTA GRM prefix for grouping related reference families")
    r.add_argument("--sparse_thresh", type=float, default=0.05)
    r.add_argument(
        "--reference-mode",
        choices=("split", "pooled"),
        default="split",
        help="Split independent reference components, or use full in-sample squared transfer",
    )
    r.add_argument("--split-seed", type=int, default=1701)
    r.add_argument(
        "--seed", type=int, default=1, help="Shared across cohorts when signed sketches will be combined"
    )
    r.add_argument("--probes", type=int, default=256)
    r.add_argument("--column-block", type=int, default=256)
    r.add_argument("--probe-block", type=int, default=32)
    r.add_argument("--threads", type=int, default=1)
    r.add_argument("--min-maf", "--min_maf", type=float, default=0.01)
    r.add_argument(
        "--max-missing", type=float, default=0.1, help="Maximum fraction of missing family contrasts"
    )
    r.add_argument(
        "--exact", action="store_true", help="Compute exact reference cross-products (quadratic time)"
    )
    r.add_argument(
        "--save-projections",
        action="store_true",
        help="Save synchronized signed per-half projections for meta-analysis",
    )
    r.add_argument("--tmpdir", help="Workspace for disk-backed chromosome contrasts")
    r.set_defaults(imp=None)


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest="command", required=True)
    r = commands.add_parser(
        "score", help="Make a phenotype-independent reference for one or more autosomes"
    )
    reference_options(r)
    r.add_argument(
        "--out", required=True, help="Per-chromosome NPZ path; include @ for multiple chromosomes"
    )
    r.set_defaults(imp=None, func=score_cli)
    for name in ["h2", "rg"]:
        q = commands.add_parser(
            name,
            help="Estimate segregation heritability"
            if name == "h2"
            else "Estimate a bivariate DGE genetic correlation",
        )
        reference_options(q)
        q.add_argument(
            "--write-cache", help="Optional reference NPZ output template when computing from genotypes"
        )
        q.add_argument("--cache", nargs="+", help="Per-chromosome NPZ files, patterns or @ templates")
        if name == "h2":
            q.add_argument("--sumstats", nargs="+", required=True)
        else:
            q.add_argument("--trait1", nargs="+", required=True)
            q.add_argument("--trait2", nargs="+", required=True)
        q.add_argument("--out", required=True, help="Results JSON")
        q.add_argument(
            "--phenotype-variances",
            nargs="+",
            type=float,
            help="Reporting phenotype variance for each trait in its GWAS units",
        )
        q.add_argument(
            "--blocks",
            type=int,
            help="Number of contiguous equal-count jackknife blocks; default deletes autosomes",
        )
        q.add_argument(
            "--probe-iv",
            action="store_true",
            help="Correct for Monte Carlo dilution using independent interleaved probes",
        )
        q.set_defaults(func=fit_cli)
    from snipar.family_meta import add_meta_parser

    add_meta_parser(commands)
    return p


def score_cli(args):
    from snipar.family_ld_reference import prepare_reference

    if not (0 <= args.min_maf < 0.5 and 0 <= args.max_missing < 1) or args.threads <= 0:
        raise ValueError("Invalid MAF, missingness, or thread settings")
    if min(args.probes, args.column_block, args.probe_block) <= 0 or min(args.seed, args.split_seed) < 0:
        raise ValueError("Invalid number of probes, block sizes, or seeds")
    return prepare_reference(args)


def main(argv=None):
    args = parser().parse_args(argv)
    if getattr(args, "blocks", None) is not None and args.blocks < 2:
        raise ValueError("Supply at least two jackknife blocks")
    args.func(args)


if __name__ == "__main__":
    main()
