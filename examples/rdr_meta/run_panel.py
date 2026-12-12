"""Run one reviewed GRDR panel locally, sequentially and without pedigree refits.

The input screen is a proposal for review. --traits and --pairs narrow it.
The two univariate fits target different quantities. They are separate fits.
No files are sent outside the analysis environment.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys


def arguments(argv):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--screen", required=True, type=Path, help="Directory from snipar-rdr screen")
    p.add_argument("--phenotypes", required=True, type=Path, help="Same table as for screen")
    p.add_argument("--out", required=True, type=Path, help="New local results directory")
    p.add_argument("--design", type=Path, help="IBD design from snipar-rdr design")
    p.add_argument("--matrices", type=Path, help="One common SNP set from snipar-rdr snp-grm")
    p.add_argument("--traits", type=Path, help="Reviewed subset, one eligible trait per line")
    pairs = p.add_mutually_exclusive_group()
    pairs.add_argument("--pairs", type=Path, help="Reviewed subset of screened pairs, same header")
    pairs.add_argument("--no-pairs", action="store_true", help="Fit only single traits")
    solver = p.add_mutually_exclusive_group()
    solver.add_argument("--contrast-solver", choices=["auto", "exact", "lanczos"], default="auto")
    solver.add_argument("--contrast-lanczos", action="store_const", dest="contrast_solver", const="lanczos")
    p.add_argument(
        "--converged-components",
        action="store_true",
        help="Fit available whole-sibship and complete-trio REML components to convergence",
    )
    p.add_argument("--probes", type=int)
    p.add_argument("--tile-mib", type=int)
    p.add_argument("--probe-buffer-mib", type=int)
    p.add_argument("--preview", action="store_true", help="Print commands and create no output")
    p.add_argument("--cli", default=os.getenv("SNIPAR_RDR", "snipar-rdr"))
    a = p.parse_args(argv)
    if a.design is None and a.matrices is None:
        p.error("Provide --design for total heritability, --matrices for SNPs or both")
    if (a.contrast_solver != "auto" or a.converged_components) and a.design is None:
        p.error("IBD solver options require --design")
    if a.pairs and not a.matrices:
        p.error("A SNP correlation panel needs --matrices")
    if (a.probes is not None and a.probes < 16) or any(
        v is not None and v <= 0 for v in (a.tile_mib, a.probe_buffer_mib)
    ):
        p.error("Supply at least 16 probes and positive memory budgets in MiB")
    return a


def requested(path):
    with path.open(newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        if next(rows, []) != ["trait1", "trait2"]:
            raise ValueError("Expected pairs.tsv with columns trait1 and trait2")
        pairs = [tuple(row) for row in rows if row]
    if any(len(pair) != 2 or pair[0] == pair[1] for pair in pairs):
        raise ValueError("Require two different traits per pair")
    if len(set(map(frozenset, pairs))) != len(pairs):
        raise ValueError("Duplicate trait pair")
    return pairs


def prepare(a):
    inventory = json.loads((a.screen / "screen.json").read_text())
    eligible = (a.screen / "eligible_traits.txt").read_text().splitlines()
    if len(eligible) != inventory["eligible"] or len(set(eligible)) != len(eligible):
        raise ValueError("Use the original screen and provide reviewed subsets separately")
    traits = a.traits.read_text().splitlines() if a.traits else eligible
    if not traits or len(set(traits)) != len(traits) or set(traits) - set(eligible):
        raise ValueError("Select one or more distinct eligible traits")
    if not a.phenotypes.is_file() or (a.design and not a.design.is_file()):
        raise ValueError("The phenotype or design file does not exist")
    if a.matrices:
        cfg = json.loads((a.matrices / "manifest.json").read_text())
        if len(cfg["bins"]) != 1:
            raise ValueError(
                "Supply one common panel. For multiple MAF/LD bins use snp-fit directly."
            )
    pairs = []
    if a.matrices and not a.no_pairs:
        if not inventory["pairs_screened"]:
            if a.pairs:
                raise ValueError("Repeat screen without --no-pairs to review the pair counts")
        else:
            choices = requested(a.screen / "pairs.tsv")
            if len(choices) != inventory["pairs"]:
                raise ValueError("The screen's pairs.tsv was changed")
            selected = set(traits)
            choices = [p for p in choices if set(p) <= selected]
            pairs = requested(a.pairs) if a.pairs else choices
            if a.pairs and (not pairs or set(pairs) - set(choices)):
                raise ValueError("Keep screened pair order and select only the retained traits")
    return inventory["covariates"], traits, pairs


def panel(a):
    fixed, traits, pairs = prepare(a)
    if a.out.exists():
        raise ValueError("Choose a new --out directory")
    base = ["--phenotypes", a.phenotypes]
    if fixed:
        base += ["--covariates", *fixed]
    markers = [
        "--matrices",
        a.matrices,
        "--between-only",
    ]
    if a.tile_mib is not None:
        markers += ["--tile-mib", a.tile_mib]
    if a.probe_buffer_mib is not None:
        markers += ["--probe-buffer-mib", a.probe_buffer_mib]
    print(f"Local panel with {len(traits)} selected trait(s) and {len(pairs)} pair(s)", flush=True)
    plan = []
    if not a.preview:
        a.out.mkdir(parents=True)
        with (a.out / "index.tsv").open("w", newline="") as out:
            table = csv.writer(out, delimiter="\t", lineterminator="\n")
            table.writerow(["prefix", "trait"])
            for i, trait in enumerate(traits, 1):
                table.writerow([f"trait-{i:04d}", trait])
    for i, trait in enumerate(traits, 1):
        prefix = a.out / f"trait-{i:04d}"
        if a.design:
            solver = ["--contrast-solver", a.contrast_solver]
            if a.converged_components:
                solver.append("--converged-components")
            plan.append(
                [
                    "joint12",
                    "--design",
                    a.design,
                    *base,
                    "--trait",
                    trait,
                    *solver,
                    "--interval-se",
                    "working",
                    "--jackknife-groups",
                    0,
                    "--out",
                    f"{prefix}.ibd",
                ]
            )
        if a.matrices:
            plan.append(
                [
                    "snp-fit",
                    *markers,
                    *base,
                    "--trait",
                    trait,
                    "--fitted-component-se",
                    "--component-covariance",
                    "phenotype",
                    *(["--component-se-probes", a.probes] if a.probes else []),
                    "--jackknife-groups",
                    0,
                    "--out",
                    f"{prefix}.snp",
                ]
            )
    if pairs:
        dest = a.out / "reviewed-pairs.tsv"
        if not a.preview:
            with dest.open("w", newline="") as f:
                writer = csv.writer(f, delimiter="\t", lineterminator="\n")
                writer.writerow(["trait1", "trait2"])
                writer.writerows(pairs)
        plan.append(
            [
                "snp-rg",
                *markers,
                *base,
                "--pairs",
                dest,
                "--target",
                "snp_sum",
                *(["--trace-probes", a.probes] if a.probes else []),
                "--checkpoint-dir",
                a.out / "checkpoints",
                "--out",
                a.out / "pair-results",
            ]
        )
    for i, args in enumerate(plan, 1):
        cmd = [a.cli, *map(str, args)]
        print(f"{i}/{len(plan)}   {shlex.join(cmd)}", flush=True)
        if not a.preview:
            subprocess.run(cmd, check=True)
    if not a.preview:
        (a.out / "completed.json").write_text(
            json.dumps(
                dict(
                    traits=len(traits),
                    pairs_requested=len(pairs),
                    calls=len(plan),
                    covariates=fixed,
                ),
                indent=2,
            )
            + "\n"
        )
        print("Fits completed. Review final counts, QC, omitted pairs and uncertainty locally.")


if __name__ == "__main__":
    try:
        panel(arguments(sys.argv[1:]))
    except (KeyError, ValueError, OSError, subprocess.CalledProcessError, csv.Error) as exc:
        sys.exit(f"Panel stopped. Check the input, screen and last command. {exc}")
