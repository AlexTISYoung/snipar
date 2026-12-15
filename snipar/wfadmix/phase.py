"""Orient a statistical VCF before LAI and preserve the original phase uncertainty."""
import argparse
import csv
import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .estimate import pedigree, read_text, score_rows


def table(path):
    with read_text(path) as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def genotype_orientation(vcf, families, genetic_map, out, cutoff, joint=None, include_swap=False, switch_rate=.05):
    """Use the score caller's Mendelian anchors and HMM without loading ancestry calls."""
    from .origin import _markers, anchors, posterior

    if not .5 < cutoff <= 1:
        raise ValueError("Choose a minimum posterior above 0.5 and at most 1")
    rows = score_rows(families)
    samples = pedigree(rows)
    index = {s: i for i, s in enumerate(samples)}
    ids = np.flatnonzero([r["parent1"] != "" for r in rows])
    child, p1, p2 = [np.array([index.get(rows[i][field], -1) for i in ids], dtype=int)
                     for field in ("child", "parent1", "parent2")]
    tri = p2 >= 0
    markers = _markers(vcf, samples)
    counts = Counter()
    with out.open("w", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(["chrom", "pos", "child", "parent1", "hap", "posterior"] + (["swap"] if include_swap else []))
        for chrom, block in itertools.groupby(table(genetic_map), key=lambda row: row["chrom"]):
            sites, cm, calls, variants = [], [], [], []
            for row in block:
                record = next(markers, None)
                if record is None or record[0] != (chrom, int(row["pos"])):
                    raise ValueError("Genetic map must align with the VCF")
                sites.append(int(row["pos"]))
                cm.append(float(row["cm"]))
                calls.append(record[1])
                variants.append(record[2])
            if not np.isfinite(cm).all() or np.any(np.diff(cm) < 0):
                raise ValueError("Genetic map must be finite and nondecreasing")
            g = np.stack(calls)
            a, invalid = anchors(g[:, child], g[:, p1])
            if tri.any():
                a[:, tri], invalid[:, tri] = anchors(g[:, child[tri]], g[:, p1[tri]], g[:, p2[tri]])
            if invalid.any():
                raise ValueError("Mendelian inconsistency after QC")
            prob = posterior(a, np.array(cm), switch_rate)
            if joint:
                from .joint import joint_origin
                prob, qc = joint_origin(joint, chrom, np.array(sites), rows, ids, prob, a, g,
                                        index, cutoff, variants)
                counts.update(qc)
            if include_swap:
                conflict = (a*(prob-.5) < 0)
                counts["anchor_conflicts_masked"] += int(conflict.sum())
                counts["anchors"] += int((a != 0).sum())
                prob = np.where(conflict, .5, prob)
                counts["swapped"] += int((prob < .5).sum())
                counts["child_sites"] += int(prob.size)
                counts["markers"] += int(len(sites))
            conf = np.maximum(prob, 1-prob)
            hap = np.where(conf >= cutoff, np.where(prob > .5, 1, 2), 0)
            counts["unresolved"] += int((hap == 0).sum())
            for k, pos in enumerate(sites):
                writer.writerows((chrom, pos, rows[i]["child"], rows[i]["parent1"], hap[k,j],
                                  format(conf[k,j], ".17g" if include_swap else ".8g")) +
                                 ((int(prob[k,j] < .5),) if include_swap else ())
                                 for j, i in enumerate(ids))
        if next(markers, None) is not None:
            raise ValueError("Genetic map did not cover VCF")
    return dict(counts)


def digest(path):
    sha = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            sha.update(block)
    return sha.hexdigest()


def _pedigree_digest(rows):
    fields = ("family", "child", "parent1", "parent2", "role1", "role2")
    identity = [[row[k] for k in fields] for row in rows]
    return hashlib.sha256(json.dumps(identity, separators=(",", ":")).encode()).hexdigest()


def aligned_evidence(directory, vcf, genetic_map, rows, ids):
    """Check phase and alignment before yielding P(copy 1 from parent1) in corrected order."""
    folder = Path(directory)
    meta = json.loads((folder/"phase.json").read_text())
    if _pedigree_digest(rows) != meta["sha256"].get("pedigree"):
        raise ValueError("Pedigree differs from the original phase")
    labels = folder/"orientation.tsv"
    for name, path in [("vcf", vcf), ("map", genetic_map), ("orientation", labels)]:
        if digest(path) != meta["sha256"][name]:
            raise ValueError("Saved phase does not match " + name)
    stream = table(labels)
    for marker in table(genetic_map):
        p = np.empty(len(ids))
        for offset, i in enumerate(ids):
            r = next(stream, None)
            if (not r or r["chrom"] != marker["chrom"] or r["pos"] != marker["pos"]
                    or r["child"] != rows[i]["child"] or r["parent1"] != rows[i]["parent1"]):
                raise ValueError("Pedigree or marker order differs from the original phase")
            p[offset] = float(r["posterior"])
        yield p
    if next(stream, None) is not None:
        raise ValueError("Unmatched saved parental assignments")


def phase(families, vcf, map_path, out, min_posterior=.9, switch_rate=.05, joint=None):
    """Change only the ordering of child GT alleles. Strip copy-dependent annotations."""
    out = Path(out)
    rows = score_rows(families)
    people = set(pedigree(rows))
    typed = [r["child"] for r in rows if r["parent1"]]
    out.mkdir(exist_ok=True, parents=True)
    names = ["orientation.tsv", "phased.vcf", "phase.json"]
    if any(Path(src).resolve() in [(out/n).resolve() for n in names] for src in (vcf, families, map_path)
           if not isinstance(src, list)):
        raise ValueError("Choose an output directory separate from the phase inputs")
    with TemporaryDirectory(dir=out) as stage:
        stage = Path(stage)
        labels, target, meta = (stage/n for n in names)
        stats = genotype_orientation(vcf, families, map_path, labels, min_posterior, joint,
                                     include_swap=True, switch_rate=switch_rate)
        evidence = table(labels)
        prev, columns, checks, changed = (0, 0), None, 0, 0
        with read_text(vcf) as inp, target.open("w") as dest:
            for line in inp:
                if line.startswith("##"):
                    if line.startswith(("##fileformat=", "##contig=", "##reference=")):
                        dest.write(line)
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if line.startswith("#CHROM"):
                    selected = [j for j, iid in enumerate(fields[9:], 9) if iid in people]
                    if columns is not None or len(selected) != len(people):
                        raise ValueError("Use a VCF containing all pedigree samples")
                    width = len(fields)
                    columns = {fields[j]: i for i, j in enumerate(selected)}
                    print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">',file=dest)
                    print(*fields[:9], *columns, sep="\t", file=dest)
                    continue
                site = (int(fields[0].removeprefix("chr")), int(fields[1]))
                if (not columns or site <= prev or not 1 <= site[0] <= 22 or site[1] < 1
                        or len(fields) != width or "PS" in fields[8].split(":")):
                    raise ValueError("Use complete phased autosomes in order with no phase-set breaks")
                prev = site
                idx = fields[8].split(":").index("GT")
                gt = [fields[j].split(":")[idx] for j in selected]
                before = [s.count("1") for s in gt]
                for ident in typed:
                    record = next(evidence)
                    if (record["child"],record["chrom"],record["pos"]) != (ident,*fields[:2]):
                        raise ValueError("Orientation order mismatch")
                    if int(record["swap"]):
                        j = columns[ident]
                        gt[j] = gt[j][::-1]
                        changed += int(gt[j][0] != gt[j][2])
                if [s.count("1") for s in gt] != before:
                    raise ValueError("Phase changed an observed dosage")
                checks += len(gt)
                print(*fields[:7], ".", "GT", *gt, sep="\t", file=dest)
        if not checks or next(evidence, None) is not None:
            raise ValueError("Empty phase output or extra evidence")
        result = dict(counts=dict(stats, dosage_checks=checks, changed_het=changed,
                                  unknown_role=sum(r["role1"] not in ("mother","father")
                                                   for r in rows if r["parent1"])),
                      joint=bool(joint), min_posterior=min_posterior, switch_rate=switch_rate,
                      sha256=dict(vcf=digest(target), map=digest(map_path), orientation=digest(labels),
                                  pedigree=_pedigree_digest(rows)))
        meta.write_text(json.dumps(result, indent=2)+"\n")
        for name in names:
            (stage/name).replace(out/name)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(prog="pgs.py --transmission phase", description=__doc__)
    from .native import add_relationships, relationship_rows
    add_relationships(ap, legacy=True)
    for name in ("vcf", "out"):
        ap.add_argument("--"+name, required=True)
    ap.add_argument("--map", dest="map_path", required=True)
    ap.add_argument("--joint", help="Optional SNIPar .ibd.posterior.hdf5 pattern with @")
    ap.add_argument("--min-posterior", type=float, default=.9)
    ap.add_argument("--switch-rate", type=float, default=.05)
    args = ap.parse_args(argv)
    phase(relationship_rows(args, args.vcf), args.vcf, args.map_path, args.out,
          args.min_posterior, args.switch_rate, args.joint)


if __name__ == "__main__":
    main()
