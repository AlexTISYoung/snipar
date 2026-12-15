"""Run phased snipar on verified siblings and tile their IBD counts on the Workbench map."""

import argparse
import csv
import gzip
import json
import subprocess
import sys
from collections import defaultdict
from itertools import combinations, groupby
from pathlib import Path

import numpy as np

from workbench_inputs import genetic_map, read_text


def prepare_pedigree(source, observed, destination):
    families = defaultdict(list)
    children = set()
    with read_text(source) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            child = row["child_id"]
            if child not in observed or child in children:
                raise ValueError(f"Absent or repeated pedigree child {child}")
            children.add(child)
            families[row["family_id"]].append(row)
    expected = set()
    with destination.open("w") as f:
        print("FID", "IID", "FATHER_ID", "MOTHER_ID", sep="\t", file=f)
        for index, rows in enumerate(families.values()):
            if len(rows) < 2:
                continue
            parents = []
            for role in ("father_id", "mother_id"):
                ids = {r[role] for r in rows}
                if len(ids) != 1:
                    raise ValueError("Conflicting parental identities in a full sibship")
                parent = ids.pop()
                if parent not in observed:
                    # Native snipar groups by parental IDs. An untyped side must
                    # distinguish this verified sibship from other half-sibships.
                    parent = f"missing_sibling_parent_{index}_{role}"
                    while parent in observed:
                        parent += "_"
                parents.append(parent)
            ids = [r["child_id"] for r in rows]
            for child in ids:
                print(index + 1, child, *parents, sep="\t", file=f)
            expected.update(combinations(sorted(ids), 2))
    return expected


def native_grid(ld_path, chrom, map_bp, map_cm):
    # --ld_out records precisely the marker grid retained by this native fit.
    with gzip.open(ld_path, "rt") as f:
        if f.readline().split() != ["CHR", "SNP", "BP", "L2"]:
            raise ValueError("Unrecognized native LD output")
        positions = []
        for line in f:
            contig, _, pos, _ = line.split()
            if contig != chrom:
                raise ValueError("Unexpected chromosome in native LD output")
            positions.append(int(pos))
    bp = np.asarray(positions, dtype=np.int64)
    if (len(bp) < 2 or np.any(np.diff(bp) <= 0) or bp[0] < map_bp[0]
            or bp[-1] > map_bp[-1]):
        raise ValueError("Need at least two ordered native sibling markers inside the shared map")
    return bp, np.interp(bp, map_bp, map_cm)


def support_ranges(cm, max_gap):
    stops = np.flatnonzero(np.diff(cm) > max_gap) + 1
    bounds = np.r_[0, stops, len(cm)]
    return [(cm[i], cm[j-1]) for i, j in zip(bounds, bounds[1:]) if cm[i] < cm[j-1]]


def write_states(native, out, chrom, expected, bp, edges):
    """Validate contiguous marker coverage; transfer calls at adjacent SNP midpoints."""
    seen = set()
    intervals = 0
    with gzip.open(out, "wt") as dest:
        print("id1", "id2", "chrom", "start_cm", "end_cm", "state", sep="\t", file=dest)
        if not expected:
            return intervals
        with gzip.open(native, "rt") as f:
            data = csv.DictReader(f, delimiter="\t")
            def pair(row):
                return tuple(sorted((row["ID1"], row["ID2"])))
            for key, segments in groupby(data, key=pair):
                if key not in expected or key in seen:
                    raise ValueError(f"Unexpected or repeated native full-sibling pair {key}")
                seen.add(key)
                start_index = 0
                for row in segments:
                    state = int(row["IBDType"])
                    if (row["Chr"] != chrom.removeprefix("chr") or state not in (0, 1, 2)
                            or start_index >= len(bp) or bp[start_index] != int(row["start_coordinate"])):
                        raise ValueError(f"Invalid native state, chromosome or coverage for {key}")
                    last = int(row["stop_coordinate"])
                    end_index = int(bp.searchsorted(last))
                    if end_index < start_index or end_index >= len(bp) or bp[end_index] != last:
                        raise ValueError(f"Invalid native segment endpoint for {key}")
                    lo, hi = edges[start_index], edges[end_index + 1]
                    if hi > lo:
                        print(*key, chrom, f"{lo:.9f}", f"{hi:.9f}", state, sep="\t", file=dest)
                        intervals += 1
                    start_index = end_index + 1
                if start_index != len(bp):
                    raise ValueError(f"Incomplete native sibling marker coverage for {key}")
    if seen != expected:
        raise ValueError(f"Missing {len(expected - seen)} verified full-sibling pairs")
    return intervals


def digest(filename):
    from hashlib import sha256
    open_file = gzip.open if str(filename).endswith(".gz") else open
    h = sha256()
    with open_file(filename, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def calibration_digests(args, number):
    """Track the allele frequency and LD reference independently of the crossover maps."""
    reference = getattr(args, "ibd_reference", None)
    return {"ibd_reference": digest(str(reference).replace("@", number))} if reference else {}


def crossover_settings(args, number):
    """Record map identity without retaining local filenames or participant labels."""
    from snipar import sex_maps
    from hashlib import sha256
    paths = sex_maps.from_args(args)
    if paths:
        pair = sex_maps.chromosome_paths(paths, number)
        return dict(crossover_maps="custom", crossover_sha256={
            role: digest(path) for role, path in zip(sex_maps.ROLES, pair)})
    if paths == () or getattr(args, "genome_build", None) == "GRCh37":
        return dict(crossover_maps="common", crossover_sha256={})
    hashes = {}
    for role, (pos, cm) in zip(sex_maps.ROLES, sex_maps.bundled(number)):
        hashes[role] = sha256(np.asarray([pos, cm], dtype="<f8").tobytes()).hexdigest()
    return dict(crossover_maps="decode_grch38", crossover_sha256=hashes)


def run(args):
    prefix = str(args.out)
    number = args.chrom.removeprefix("chr")
    if number not in {str(c) for c in range(1, 23)}:
        raise ValueError(f"Expected a mapped autosome, received {args.chrom}")
    map_bp, map_cm = genetic_map(args.map, args.chrom, getattr(args, "genome_build", None))
    sample = subprocess.check_output([args.bcftools, "query", "-l", args.vcf], text=True).splitlines()
    if len(set(sample)) != len(sample):
        raise ValueError("Duplicate VCF participant IDs")
    raw = args.out.parent / "native_siblings"
    raw.mkdir()
    ped = raw / "pedigree.tsv"
    expected = prepare_pedigree(args.pedigree, set(sample), ped)
    bp = edges = np.empty(0)
    native = raw / f"chr{number}.ibd.segments.gz"
    # Without a sibling pair the native caller has no measurement to make
    # and imposes no restriction on the ordinary VCF-callable mask.
    ranges = [(map_cm[0], map_cm[-1])]
    if expected:
        from snipar.scripts import ibd

        native_map = raw / "genetic_map.tsv"
        np.savetxt(native_map, np.column_stack((map_bp, map_cm)), delimiter="\t",
                   fmt=["%d", "%.17g"], header="pposition\tgposition", comments="")
        np.random.seed(20261128)
        opt = ["--vcf", str(args.vcf), "--pedigree", str(ped), "--phased-ibd",
               "--p_error", "0.001", "--min_maf", str(args.min_maf), "--threads", str(args.threads),
               "--no-quality-filter", "--ld_out", "--map", str(native_map), "--chr_range", number,
               "--out", str(raw / "chr@")]
        if getattr(args, "sex_averaged", False):
            opt.append("--sex-averaged")
        for key in ("ibd_reference", "paternal_map", "maternal_map", "genome_build"):
            value = getattr(args,key,None)
            if value:
                opt.extend(["--"+key.replace("_","-"),str(value)])
        if getattr(args,"hbd",False):
            opt.extend(["--auto-hbd" if args.hbd == "auto" else "--hbd", "--posterior"])
        ibd.main(ibd.parser.parse_args(opt))
        bp, cm = native_grid(raw / f"chr{number}.l2.ldscore.gz", number, map_bp, map_cm)
        ranges = support_ranges(cm, args.max_gap_cm)
        # The chromosome benchmark transferred a held-out state from the
        # physically nearest retained SNP, then integrated using the shared map.
        middle = (bp[:-1] + bp[1:]) / 2
        edges = np.round(np.r_[cm[0], np.interp(middle, map_bp, map_cm), cm[-1]], 9)
    ranges = [(lo, hi) for lo, hi in np.round(ranges, 9) if hi > lo]
    if not ranges:
        raise ValueError("No callable sibling-marker intervals on the shared genetic map")
    hbd = getattr(args,"hbd",False)
    intervals = None if hbd else write_states(native, prefix + ".sibling_states.tsv.gz", args.chrom, expected, bp, edges)
    with open(prefix + ".sibling_support.tsv", "w") as f:
        print("chrom", "start_cm", "end_cm", sep="\t", file=f)
        for lo, hi in ranges:
            print(args.chrom, f"{lo:.9f}", f"{hi:.9f}", sep="\t", file=f)
    qc = dict(chromosome=args.chrom, caller="snipar_hbd" if hbd else "snipar_phased", sibling_pairs=len(expected),
              retained_markers=len(bp), state_intervals=intervals, max_marker_gap_cm=args.max_gap_cm,
              native_marker_support_cm=sum(b-a for a,b in ranges) if expected else None,
              genotype_error=0.001, min_maf=args.min_maf, ld_sampling_seed=20261128,
              ibd_reference=bool(getattr(args,"ibd_reference",None)),
              input_phase="filtered_release", internal_parent_phasing=True)
    if hbd == "auto":
        import h5py
        from snipar import ibd_screen
        reasons = np.empty(0, dtype=np.uint8)
        if expected:
            with h5py.File(raw / f"chr{number}.ibd.posterior.hdf5", "r") as h:
                reasons = h["hbd/selection"][:]
                if len(reasons) != len(expected):
                    raise ValueError("Incomplete automatic model selection")
        qc["model_selection"] = ibd_screen.counts(reasons)
    qc.update(crossover_settings(args, number))
    if expected and qc["ibd_reference"]:
        qc["calibration_sha256"] = calibration_digests(args, number)
    Path(prefix + ".sibling_ibd.json").write_text(json.dumps(qc, indent=2) + "\n")


def integrate(chrom, output):
    """The final mask becomes available after the two calling steps."""
    from snipar.rdr_sibling_hbd import summarize

    meta = Path(str(output)+".sibling_ibd.json")
    qc = json.loads(meta.read_text())
    if qc["caller"]!="snipar_hbd" or qc["chromosome"]!=chrom:
        raise ValueError("Expected a native HBD run for this chromosome")
    posterior = output.parent/"native_siblings"/f"chr{chrom.removeprefix('chr')}.ibd.posterior.hdf5"
    n = qc["sibling_pairs"]
    records = summarize([posterior] if n else [], str(output)+".mask.tsv",
                        str(output)+".sibling_states.tsv.gz",allow_empty=(n==0))
    if records!=n:
        raise ValueError("Sibling HBD posterior count disagrees with verified pedigree")
    qc["state_intervals"] = records
    meta.write_text(json.dumps(qc,indent=2)+"\n")
    # This intermediate also contains family genotypes. Do not keep a second
    # chromosome-sized copy once the signed, mask-specific moments are saved.
    if n:
        posterior.unlink()


if __name__=="__main__" and sys.argv[1:2]==["integrate"]:
    parser = argparse.ArgumentParser(description="Integrate HBD calls on the final common mask.")
    parser.add_argument("--chrom",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args(sys.argv[2:])
    integrate(args.chrom,args.out)
    raise SystemExit(0)


if __name__ == "__main__":
    from snipar.map import add_map_argument

    parser = argparse.ArgumentParser(description=__doc__)
    add_map_argument(parser)
    for name in ("vcf", "pedigree", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--chrom", required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--auto-hbd", dest="hbd", action="store_const", const="auto",
                      help="Automatically select a model per family and chromosome.")
    mode.add_argument("--hbd",action="store_true",help="Joint sibling IBD and HBD. Run integrate once the mask is ready.")
    parser.add_argument("--ibd-reference",type=Path)
    from snipar import sex_maps
    sex_maps.add_options(parser)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--min-maf", type=float, default=0.01)
    parser.add_argument("--max-gap-cm", type=float, default=0.5)
    run(parser.parse_args())
