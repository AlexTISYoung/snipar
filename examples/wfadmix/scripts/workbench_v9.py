"""Bridge the SNIPar GRDR v9 intake to a bounded family ancestry analysis.

This script is for an authorized Controlled Tier host. It consumes only files
under the selected release, the installed examples and private run directory.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def write(path, names, data):
    with path.open("w") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        if names:
            w.writerow(names.split())
        w.writerows(data)


def read_ids(path):
    return {s.strip() for s in path.read_text().splitlines() if s.strip()}


def training_ids(all_ids, candidates, excluded, kinship, count, seed):
    """Hold out people with no reported kinship edge, independent of phenotype."""
    unavailable = excluded | candidates
    for r in rows(kinship):
        unavailable.update([r["i.s"], r["j.s"]])
    pool = all_ids - unavailable
    if count < 30 or len(pool) < count:
        raise ValueError("Insufficient unrelated training individuals after release exclusions")
    return sorted(pool, key=lambda x: hashlib.sha256(f"{seed}/{x}".encode()).digest())[:count]


def sample_tables(run, kinship, allow_weak):
    root, inp = run / "v9", run / "input"
    candidates = read_ids(root / "candidates.txt")
    phen = {r["id"]: r for r in rows(root / "phenotypes.tsv")}
    data = []
    for r in rows(root / "agesex.tsv"):
        iid, age = r["IID"], r["age"]
        year = "" if age in ("", "NA") else 2025 - round(float(age))
        y = phen.get(iid, {})
        data.append([iid, year, "unknown", 1, y.get("y", ""), y.get("age", ""), y.get("male", "")])
    if {r[0] for r in data} != candidates:
        raise ValueError("Candidate and age rosters disagree")
    write(inp / "samples.tsv", "id birth_year role pass_qc y age male", data)
    king = {}
    for r in rows(run / "king" / "relationships.kin0"):
        key = tuple(sorted((r["ID1"], r["ID2"])))
        if key in king or not set(key) <= candidates or key[0] == key[1]:
            raise ValueError("Unexpected or duplicate KING pair")
        king[key] = r["InfType"]
    release = {}
    for r in rows(kinship):
        key = tuple(sorted((r["i.s"], r["j.s"])))
        if set(key) <= candidates:
            if key in release or not math.isfinite(float(r["kin"])):
                raise ValueError("Duplicate or invalid PC-Relate result")
            release[key] = float(r["kin"])
    edges = []
    for key in sorted(king.keys() | release.keys()):
        score, label = release.get(key), king.get(key, "")
        if score is None:
            # KING first-degree edge absent from the release table. Invalidate
            # the affected component, rather than splitting it into families.
            raise ValueError("Unreported close KING pair. Adjudicate against the release screen.")
        if allow_weak and score < .177 and not label:
            continue
        edges.append([*key, score, "", label])
    write(inp / "pairs.tsv", "i.s j.s kin ibd0 king", edges)


def choose_sites(row, output, min_bp):
    """Thin strictly by distance on the released array scaffold within map bounds."""
    chrom = row["chrom"]
    with open(row["map"]) as f:
        first = next(f).split()
        output.write(f"{chrom}\t{first[3]}\t{first[2]}\n")
        last = first
        for line in f:
            last = line.split()
            output.write(f"{chrom}\t{last[3]}\t{last[2]}\n")
    start, end = int(first[3]), int(last[3])
    previous = -min_bp
    with open(row["scaffold"]) as f:
        for line in f:
            name, position = line.split()
            bp = int(position)
            if name != chrom:
                raise ValueError("Scaffold chromosome mismatch")
            if start <= bp <= end and bp - previous >= min_bp:
                previous = bp
                yield (chrom, bp)


def extract(args, bcf, aux, kinship, v9):
    root, inp = args.run / "v9", args.run / "input"
    candidates = read_ids(root / "candidates.txt")
    excluded = read_ids(root / "excluded.txt")
    if candidates & excluded:
        raise ValueError("Flagged or issue-8 sample in candidate list")
    # Use original release shards. v9_height.py may already have concatenated
    # candidate-only VCFs, which would omit independent unrelated training IDs.
    manifest = list(rows(root / "manifest.tsv"))
    chroms = {int(r["chrom"].removeprefix("chr")) for r in manifest}
    if chroms != set(range(1, 23)) or len(manifest) != 22:
        raise ValueError("v9 inference requires all 22 autosomes")
    shards = v9.locate_vcfs(aux, bcf, chroms)
    train = []
    if args.method == "learn":
        samples = v9.cmd_text([bcf, "query", "-l", shards[1][0][1]]).splitlines()
        train = training_ids(set(samples), candidates, excluded, kinship, args.train_people, args.seed)
        write(inp / "unrelated.txt", "", [(s,) for s in train])
    else:
        panel = Path(os.environ["PANEL"]).resolve(strict=True)
        if not str(panel).endswith((".vcf.gz", ".vcf.bgz", ".vcf")):
            raise ValueError("PANEL must name a VCF")
        (inp / ("reference.vcf" if panel.suffix == ".vcf" else "reference.vcf.gz")).symlink_to(panel)
        (inp / "reference.tsv").symlink_to(Path(os.environ["DONORS"]).resolve(strict=True))
    write(root / "combined.txt", "", [(s,) for s in sorted(candidates) + train])
    segments = []
    with (inp / "map.tsv").open("w") as mapping, (inp / "markers.tsv").open("w") as sites:
        mapping.write("chrom\tpos\tcm\n")
        sites.write("chrom\tpos\tref\talt\n")
        for row in manifest:
            chrom = row["chrom"]
            number = int(chrom.removeprefix("chr"))
            target = root / f"{chrom}.target.tsv"
            write(target, "", choose_sites(row, mapping, args.min_bp))
            parts = []
            for i, (_, vcf) in enumerate(shards[number]):
                piece = root / f"{chrom}.{i}.admix.vcf.gz"
                subprocess.run([bcf, "view", "-S", root / "combined.txt", "-T", target, "-m2", "-M2",
                                "-v", "snps", "-f", "PASS,.", "-Oz", "-o", piece, vcf], check=True)
                variants = [s.split() for s in v9.cmd_text(
                    [bcf, "query", "-f", "%POS\\t%REF\\t%ALT\\n", piece]).splitlines()]
                if variants:
                    parts.append((int(variants[0][0]), piece, variants))
            if not parts:
                raise ValueError(f"No eligible markers on {chrom}")
            last = 0
            for _, piece, variants in sorted(parts):
                for pos, ref, alt in variants:
                    if int(pos) <= last:
                        raise ValueError(f"Overlapping or duplicate positions on {chrom}")
                    last = int(pos)
                    sites.write(f"{chrom}\t{pos}\t{ref}\t{alt}\n")
                segments.append(piece)
    raw = inp / "raw.vcf.gz"
    subprocess.run([bcf, "concat", "-Oz", "-o", raw, *segments], check=True)
    if train:
        subprocess.run([bcf, "view", "-S", inp / "unrelated.txt", "-Oz", "-o",
                        inp / "train.vcf.gz", raw], check=True)
    (inp / "release.json").write_text(json.dumps(dict(
        cdr="wb-silky-artichoke-2408.C2025Q4R6", chromosomes=22, candidate_count=len(candidates),
        excluded_count=len(excluded), min_bp=args.min_bp, training_count=len(train),
        seed=args.seed, kinship=str(kinship), method=args.method), indent=2) + "\n")


def run(args):
    if args.min_bp < 1:
        raise ValueError("Require a positive thinning distance")
    sys.path.insert(0, str(args.rdr.resolve(strict=True)))
    import v9_height as v9

    aux = args.release / v9.AUX
    kinship = aux / "relatedness/samples_relatedness.tsv"
    bcf = os.environ.get("BCFTOOLS", "bcftools")
    plink = os.environ.get("PLINK2", "plink2")
    king = os.environ.get("KING", "king")
    inp, root, rel = args.run / "input", args.run / "v9", args.run / "king"
    inp.mkdir()
    rel.mkdir()
    extract(args, bcf, aux, kinship, v9)
    # The relationship screen tolerates rare missing calls. Complete phased
    # genotypes are required only later within each LAI/projection batch.
    keep = root / "plink.keep"
    write(keep, "", [(s, s) for s in sorted(read_ids(root / "candidates.txt"))])
    subprocess.run([plink, "--vcf", inp / "raw.vcf.gz", "--double-id", "--keep", keep,
                    "--geno", ".01", "--maf", ".05", "--set-all-var-ids", "@:#:$r:$a", "--maj-ref",
                    "force", "--make-bed", "--out", rel / "panel"], check=True)
    subprocess.run([sys.executable, args.rdr / "king_batches.py", "--bfile", rel / "panel",
                    "--ids", root / "candidates.txt", "--kinship", kinship, "--prefix", rel / "relationships",
                    "--plink2", plink, "--king", king, "--batch-size", os.environ.get("KING_BATCH_SIZE", "1000")],
                   check=True)
    sample_tables(args.run, kinship, allow_weak=bool(os.environ.get("GRM")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("release", "rdr", "run"):
        parser.add_argument("--" + flag, type=Path, required=True)
    for flag in ("min-bp", "train-people", "seed"):
        parser.add_argument("--" + flag, required=True, type=int)
    parser.add_argument("--method", choices=("learn", "flare"), required=True)
    run(parser.parse_args())
