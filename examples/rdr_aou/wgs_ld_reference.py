"""Write one chromosome of the MAF/LD reference from a QCed unrelated BED panel."""
import argparse

import numpy as np
from bed_reader import open_bed


def reference(bed, tile, *, oriented=False):
    pos = bed.bp_position
    if len(set(bed.chromosome)) != 1 or np.any(np.diff(pos) < 0) or tile < 1:
        raise ValueError("Supply a coordinate-sorted, single-chromosome panel and positive tile size")
    def calls(lo):
        return bed.read(index=np.s_[:, lo:lo+tile], dtype="float32", num_threads=1)

    def normalized(lo):
        x = calls(lo)
        x -= np.nanmean(x, axis=0)
        np.nan_to_num(x, copy=False)
        norm = np.linalg.norm(x, axis=0)
        x /= np.where(norm > 0, norm, 1)
        return x

    n = len(pos)
    maf = np.zeros(n)
    keep = np.zeros(n, dtype=bool)
    frequency = np.zeros(n)
    for lo in range(0, n, tile):
        x = calls(lo)
        p = np.nanmean(x, axis=0) / 2
        m = np.minimum(p, 1-p)
        maf[lo:lo+tile] = m
        frequency[lo:lo+tile] = p
        keep[lo:lo+tile] = (m > .0001) & (np.mean(np.isfinite(x), axis=0) >= .99)

    score = np.zeros(n)
    for lo in range(0, n, tile):
        a = slice(lo, min(lo+tile, n))
        left = normalized(lo)
        for start in range(lo, n, tile):
            if pos[start] - pos[a.stop-1] > 500000:
                break
            b = slice(start, min(start+tile, n))
            right = left if start == lo else normalized(start)
            r2 = np.square(left.T @ right)
            r2 *= (np.abs(pos[a,None] - pos[None,b]) <= 500000)
            r2 *= keep[a,None] & keep[None,b]
            score[a] += r2.sum(axis=1, dtype=float)
            if start != lo:
                score[b] += r2.sum(axis=0, dtype=float)
    result = (bed.sid[keep], maf[keep], score[keep])
    if oriented:
        return zip(*result, bed.allele_1[keep], bed.allele_2[keep], frequency[keep])
    return zip(*result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bed")
    p.add_argument("--tile", type=int, default=128)
    p.add_argument("--no-header", action="store_true")
    args = p.parse_args()
    with open_bed(args.bed, count_A1=True) as bed:
        if not args.no_header:
            print("variant_id", "maf", "ld_score", "a1", "a2", "a1_freq", sep="\t")
        for record in reference(bed, args.tile, oriented=True):
            print(*record, sep="\t")
