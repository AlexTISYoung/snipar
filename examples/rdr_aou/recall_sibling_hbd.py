"""Recompute only joint sibling IBD and HBD on a completed phased run.

Use original filtered VCFs, typed families, map and mask. Reuse the original
between-family segments, origins and other people's HBD in the new design.
The original run is read-only. Only the new sibling summaries and QC persist.
"""
import argparse
import filecmp
import gzip
import json
from itertools import zip_longest
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from join_chromosomes import join_sibling_states
from sibling_ibd import crossover_settings, digest, integrate


def plans(args):
    """Validate a coherent set of saved shards before starting the caller."""
    from snipar.rdr_ibd import mask_and_origins

    joined = args.run / "joined"
    masks = mask_and_origins(joined / "mask.tsv", None)[0]
    qc = json.loads((joined / "chromosome_qc.json").read_text())
    sibling = json.loads((joined / "sibling_qc.json").read_text())
    ch = [v["chromosome"] for v in qc]
    auto = [c.removeprefix("chr") for c in ch]
    if (not ch or len(set(auto)) != len(ch) or not set(auto) <= set(map(str, range(1, 23)))
            or set(ch) != set(masks) or len(sibling) != len(ch)):
        raise ValueError("Expected one saved shard and one mask per autosome")
    if not args.allow_subset and len(ch) != 22:
        raise ValueError("Expected all autosomes. Use --allow-subset for a chromosome pilot")
    if not args.pedigree.is_file():
        raise ValueError("Supply the original families.tsv with --pedigree")
    ids = None
    for c, old, summary in zip(ch, sibling, qc):
        src = args.run / "shards" / c
        if (old != json.loads((src / f"{c}.sibling_ibd.json").read_text())
                or summary != json.loads((src / f"{c}.qc.json").read_text())
                or old["chromosome"] != c):
            raise ValueError(f"{c}: shard QC differs from the completed run")
        if old["caller"] not in ("snipar_phased", "snipar_hbd") or old.get("input_phase") != "filtered_release":
            raise ValueError("Use a phased sibling run on the filtered release VCF")
        settings = crossover_settings(args, c.removeprefix("chr"))
        old_source = old.get("crossover_maps", "legacy" if old.get("ancestry_maps")
                             or old.get("sex_specific_maps") else "common")
        changed = (old_source != settings["crossover_maps"]
                   or old.get("crossover_sha256", {}) != settings["crossover_sha256"])
        if changed:
            print(f"{c}: changing sibling crossover maps from {old_source} to {settings['crossover_maps']}. "
                  "Reusing the common reporting map.", file=sys.stderr)
        elif (not args.replace_reference and old["caller"] == "snipar_hbd"
              and ("model_selection" in old) == args.auto_hbd):
            raise ValueError("This model was already fitted. Start with an ordinary phased run "
                             "or change the model, crossover maps or reference.")
        if not old["sibling_pairs"]:
            raise ValueError(f"{c}: no genotyped sibling pairs to recall")
        if args.replace_reference:
            source = Path(str(args.replace_reference).replace("@", c.removeprefix("chr")))
            if not source.is_file():
                raise ValueError(f"{c}: replacement reference is missing")
        elif bool(args.ibd_reference) != old.get("ibd_reference", False):
            raise ValueError("Match the original run's --ibd-reference setting")
        if old.get("ibd_reference") and not old.get("calibration_sha256", {}).get("ibd_reference"):
            print(f"WARNING: {c} has no calibration fingerprint. Verify the original reference "
                  "frequencies before comparing the estimates.", file=sys.stderr)
        m = mask_and_origins(src / f"{c}.mask.tsv", None)[0]
        if set(m) != {c} or m[c].ranges != masks[c].ranges:
            raise ValueError(f"{c}: saved chromosome and joined masks disagree")
        names = (src / "ids").read_text().splitlines()
        if len(names) != summary["samples"] or (ids is not None and ids != names):
            raise ValueError(f"{c}: inconsistent genotyped roster")
        ids = names
        for f in (f"{c}.vcf.gz", f"{c}.sibling_support.tsv", "native_siblings/pedigree.tsv",
                  "native_siblings/genetic_map.tsv", f"native_siblings/chr{c.removeprefix('chr')}.l2.ldscore.gz"):
            if not (src / f).is_file():
                raise ValueError(f"{c}: cannot reuse this run without {f}")
    return ch, qc, sibling, ids


def same_ld(left, right, *, markers_only=False):
    """Changing calibration can change L2, never marker identity, count or order."""
    with gzip.open(left, "rb") as a, gzip.open(right, "rb") as b:
        if markers_only:
            header = b"CHR SNP BP L2".split()
            if a.readline().split() != header or b.readline().split() != header:
                return False
            for first, second in zip_longest(a, b, fillvalue=b""):
                x, y = first.split(), second.split()
                if len(x) != 4 or len(y) != 4 or x[:3] != y[:3]:
                    return False
            return True
        while True:
            chunk = a.read(1 << 20)
            if chunk != b.read(1 << 20):
                return False
            if not chunk:
                return True


def one_chromosome(args, old, ids, destination):
    c = old["chromosome"]
    src = args.run / "shards" / c
    raw = src / "native_siblings"
    vcf = src / f"{c}.vcf.gz"
    if subprocess.check_output([args.bcftools, "query", "-l", vcf], text=True).splitlines() != ids:
        raise ValueError(f"{c}: cached VCF sample list changed")
    # The temporary family posterior can include individual genotypes.
    # Process a single chromosome at a time and remove it even after failure.
    with tempfile.TemporaryDirectory(dir=destination.parent) as directory:
        tmp = Path(directory)
        gmap = tmp / "map.tsv"
        with (raw / "genetic_map.tsv").open() as source, gmap.open("w") as target:
            if next(source).split() != ["pposition", "gposition"]:
                raise ValueError(f"{c}: expected the cached two-column genetic map")
            for line in source:
                bp, cm = line.split()
                print(c, ".", cm, bp, sep="\t", file=target)
        cmd = [sys.executable, Path(__file__).with_name("sibling_ibd.py"),
               "--vcf", vcf, "--pedigree", args.pedigree, "--map", gmap, "--chrom", c,
               "--auto-hbd" if args.auto_hbd else "--hbd", "--threads", str(args.threads), "--bcftools", args.bcftools,
               "--min-maf", str(old["min_maf"]), "--max-gap-cm", str(old["max_marker_gap_cm"]),
               "--out", tmp / c]
        if args.sex_averaged:
            cmd.append("--sex-averaged")
        panel = args.replace_reference or args.ibd_reference
        if panel:
            cmd.extend(["--ibd-reference", panel])
        for name in ("paternal_map", "maternal_map"):
            item = getattr(args, name)
            if item:
                cmd.extend(["--" + name.replace("_", "-"), item])
        subprocess.run(cmd, check=True)
        new = json.loads((tmp / f"{c}.sibling_ibd.json").read_text())
        if new.get("caller") != "snipar_hbd" or ("model_selection" in new) != args.auto_hbd:
            raise ValueError(f"{c}: repeated sibling call used a different model")
        previous = old.get("calibration_sha256", {}).get("ibd_reference")
        current = new.get("calibration_sha256", {}).get("ibd_reference")
        if args.replace_reference:
            source = str(args.replace_reference).replace("@", c.removeprefix("chr"))
            if not new.get("ibd_reference") or current != digest(source):
                raise ValueError(f"{c}: replacement calibration was not applied")
            new["reference_comparison"] = {
                "previous_external": old.get("ibd_reference", False),
                "previous_sha256": previous, "same_markers": True,
            }
        elif previous and previous != current:
            raise ValueError(f"{c}: reference calibration changed")
        settings = crossover_settings(args, c.removeprefix("chr"))
        if any(new.get(k) != v for k, v in settings.items()):
            raise ValueError(f"{c}: unexpected crossover map settings in repeated call")
        for key in ("sibling_pairs", "retained_markers", "genotype_error", "ld_sampling_seed",
                    "input_phase", "internal_parent_phasing"):
            if new.get(key) != old.get(key):
                raise ValueError(f"{c}: cannot reuse segments after a change in {key}")
        for f in ("native_siblings/pedigree.tsv", "native_siblings/genetic_map.tsv", f"{c}.sibling_support.tsv"):
            if not filecmp.cmp(src / f, tmp / f, shallow=False):
                raise ValueError(f"{c}: new and original {f} differ")
        ld = f"chr{c.removeprefix('chr')}.l2.ldscore.gz"
        if not same_ld(raw / ld, tmp / "native_siblings" / ld, markers_only=bool(args.replace_reference)):
            raise ValueError(f"{c}: marker or LD calibration changed. Reference comparisons "
                             "require the same markers in the same order.")
        if args.replace_reference:
            (tmp / f"{c}.sibling_ibd.json").write_text(json.dumps(new, indent=2) + "\n")
        shutil.copyfile(src / f"{c}.mask.tsv", tmp / f"{c}.mask.tsv")
        integrate(c, tmp / c)
        destination.mkdir()
        for suffix in ("mask.tsv", "sibling_ibd.json", "sibling_states.tsv.gz"):
            (tmp / f"{c}.{suffix}").rename(destination / f"{c}.{suffix}")


def run(args):
    if args.out.exists() or args.out.is_symlink():
        raise ValueError("Choose a new output directory")
    if args.threads < 1:
        raise ValueError("--threads must be positive")
    if args.pedigree is None:
        args.pedigree = args.run / "families.tsv"
    ch, qc, old, ids = plans(args)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as name:
        temp = Path(name)
        for entry in old:
            print("Calling sibling IBD and HBD on", entry["chromosome"], flush=True)
            one_chromosome(args, entry, ids, temp / entry["chromosome"])
        result = temp / "output"
        result.mkdir(mode=0o700)
        join_sibling_states(ch, temp, result, qc, ids)
        if args.out.exists() or args.out.is_symlink():
            raise ValueError("Output directory appeared during processing")
        result.rename(args.out)
    print(f"Use --sibling-states {args.out / 'sibling_states.tsv.gz'} with the original joined files.")


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True, help="Original folder containing shards/ and joined/")
    p.add_argument("--out", type=Path, required=True, help="New folder for sibling summaries and QC")
    p.add_argument("--pedigree", type=Path, help="Original families.tsv if outside --run")
    p.add_argument("--auto-hbd", action="store_true",
                   help="Apply automatic model selection instead of fitting the full model to every pair.")
    p.add_argument("--allow-subset", action="store_true", help="Allow a pilot on fewer than 22 autosomes")
    p.add_argument("--threads", type=int, default=int(os.environ.get("THREADS", "1")))
    p.add_argument("--bcftools", default=os.environ.get("BCFTOOLS", "bcftools"))
    averaged = os.environ.get("SIBLING_SEX_AVERAGED", "0")
    if averaged not in ("0", "1"):
        p.error("SIBLING_SEX_AVERAGED must be 0 or 1")
    p.add_argument("--sex-averaged", action="store_true", default=averaged == "1",
                   help="Use the common map for both parents. By default use the bundled deCODE curves.")
    refs = p.add_mutually_exclusive_group()
    refs.add_argument("--ibd-reference", type=Path, default=os.environ.get("IBD_REFERENCE") or None,
                      help="Original AF and LD reference")
    refs.add_argument("--replace-reference", type=Path, metavar="PATH",
                      help="Repeat with alternate frequencies or LD weights on the same markers. "
                           "Overrides IBD_REFERENCE. Use @ for the autosome number.")
    for key in ("PATERNAL_MAP", "MATERNAL_MAP"):
        p.add_argument("--" + key.lower().replace("_", "-"), type=Path, default=os.environ.get(key) or None,
                       help="Custom crossover map")
    return p


if __name__ == "__main__":
    run(parser().parse_args())
