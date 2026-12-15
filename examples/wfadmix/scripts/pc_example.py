"""Derive *synthetic* loading vectors from the independent toy reference."""
import csv
import math
from pathlib import Path

import numpy as np


def write_weights(loadings, target):
    """Use the external panel frequencies with the signed allele in each row."""
    with loadings.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    for pc in ("PC1", "PC3"):
        with (target / f"{pc}.weights.txt").open("w") as out:
            print("SNP b A1 A2 A1_FREQ", file=out)
            for row in rows:
                # The toy VCF IDs have this convention. Match actual IDs for other data.
                sid = ":".join(row[k] for k in ("chrom", "pos", "ref", "alt"))
                a1 = row["a1"]
                a2 = row["alt"] if a1 == row["ref"] else row["ref"]
                p = float(row["p"])
                b = float(row[pc]) / math.sqrt(len(rows) * 2 * p * (1 - p))
                print(sid, b, a1, a2, row["p"], file=out)


def prepare(source, target):
    target.mkdir(parents=True, exist_ok=True)
    with (source / "reference.tsv").open() as stream:
        labels = dict(csv.reader(stream, delimiter="\t"))
    variants, doses = [], []
    with (source / "reference.vcf").open() as stream:
        for line in stream:
            if line.startswith("##"):
                continue
            fields = line.split()
            if fields[0] == "#CHROM":
                source_a = np.array([labels[sample] == "A" for sample in fields[9:]])
                continue
            variants.append((fields[0], fields[1], fields[3], fields[4]))
            doses.append([gt.count("1") for gt in fields[9:]])
    g = np.array(doses).T
    p = g.mean(0) / 2
    z = (g - 2 * p) / np.sqrt(2 * p * (1 - p) * len(p))
    vectors = np.linalg.svd(z, full_matrices=False)[2][[0, 2]]
    # Fix PC1's sign toward panel A. PC3 has no intended source interpretation.
    if (z[source_a] @ vectors[0]).mean() < 0:
        vectors[0] *= -1
    if vectors[1, np.argmax(abs(vectors[1]))] < 0:
        vectors[1] *= -1
    with (target / "loadings.tsv").open("w") as stream:
        print(*"chrom pos ref alt a1 p PC1 PC3".split(), sep="\t", file=stream)
        for j, (c, pos, ref, alt) in enumerate(variants):
            # Exercise both effect allele conventions.
            a1, freq, pair = (ref, 1 - p[j], -vectors[:, j]) if j % 2 else (alt, p[j], vectors[:, j])
            print(c, pos, ref, alt, a1, *(f"{x:.12g}" for x in (freq, *pair)), sep="\t", file=stream)
    write_weights(target / "loadings.tsv", target)
    with (source / "samples.tsv").open() as inp, (target / "parent_phenotypes.tsv").open("w") as out:
        print("parent\ty", file=out)
        for row in csv.DictReader(inp, delimiter="\t"):
            if "_P" in row["id"]:
                print(row["id"], row["y"], sep="\t", file=out)
    with (source / "map.tsv").open() as inp:
        points = list(csv.DictReader(inp, delimiter="\t"))
    for chrom in {r["chrom"] for r in points}:
        with (target / f"map_{chrom}.txt").open("w") as out:
            print("pposition gposition", file=out)
            for r in points:
                if r["chrom"] == chrom:
                    print(r["pos"], r["cm"], file=out)


if __name__ == "__main__":
    prepare(Path("examples/workbench"), Path("examples/pc"))
