"""Expand RFMix v2 forward-backward probabilities in the chr22 comparison only."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from snipar.wfadmix.lai import _output, _open, _header
from snipar.wfadmix.phase import digest


def convert(root, directory):
    """Use nearest CRF point in physical distance. Do not interpolate posterior support."""
    setup = json.loads((directory/"timing.json").read_text())
    vcf = root/setup["condition"]/"phase"/"phased.vcf"
    if setup["method"] != "rfmix" or setup["phased_sha256"] != digest(vcf):
        raise ValueError("Mismatched RFMix run and oriented VCF")
    with _open(vcf) as gt, (root/"map.tsv").open() as table:
        samples, _ = _header(gt)
        positions = [(r["chrom"], int(r["pos"])) for r in csv.DictReader(table, delimiter="\t")]
        if positions != [(v[0], int(v[1])) for v in (line.split("\t", 2) for line in gt)]:
            raise ValueError("Incorrect grid")
    bp = np.array([p for c,p in positions], dtype=int)
    if any(c != "22" for c,p in positions) or np.any(np.diff(bp)<=0):
        raise ValueError("Only the ordered chr22 benchmark grid is supported")
    with (directory/"chr22.fb.tsv").open() as src:
        names = src.readline().rstrip().split("\t")
        labels = names[1:]
        if names[0] != "#reference_panel_population:" or sorted(labels) != ["A","B","C"]:
            raise ValueError("Unexpected reference labels")
        header = src.readline().rstrip().split("\t")
        expected = [f"{s}:::hap{h}:::{k}" for s in samples for h in (1, 2) for k in labels]
        if header[4:] != expected:
            raise ValueError("Inconsistent query sample, haplotype or population order")
        grid, predictions = [], []
        for line in src:
            c, pos, cm, site, vector = line.rstrip().split("\t", 4)
            j = int(site)
            if c != "22" or not 0 <= j < len(bp) or bp[j] != int(pos):
                raise ValueError("RFMix intersected a different marker grid")
            grid.append(int(pos))
            p = np.asarray(vector.split("\t"), float).reshape(len(samples), 2, len(labels))
            if not (((p >= 0) & (p <= 1)).all() and np.max(abs(p.sum(2)-1)) <= .002):
                raise ValueError("Invalid RFMix probabilities")
            best = np.array(labels)[p.argmax(axis=2)]
            conf = p.max(axis=2)
            predictions.append("".join(f"{s}\t{a}\t{b}\t{x:.5f}\t{y:.5f}\n"
                                       for s,(a,b),(x,y) in zip(samples,best,conf)))
    if len(grid) < 2 or np.any(np.diff(grid) <= 0):
        raise ValueError("Missing or unordered CRF points")
    grid = np.asarray(grid)
    idx = np.searchsorted(grid[:-1]+grid[1:], 2*bp, side="left")
    with _output(directory/"calls.tsv.gz") as f:
        f.write("chrom\tpos\tsample\thap1\thap2\tconf1\tconf2\n")
        for marker, nearest in zip(bp, idx):
            prefix = f"22\t{marker}\t"
            f.write(prefix + predictions[nearest][:-1].replace("\n", "\n"+prefix) + "\n")
    return dict(crf_points=len(grid), targets=len(samples), markers=len(bp),
                max_assignment_distance_bp=int(abs(grid[idx]-bp).max()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--directory", type=Path, required=True)
    print(json.dumps(convert(**vars(p.parse_args())), indent=2))
