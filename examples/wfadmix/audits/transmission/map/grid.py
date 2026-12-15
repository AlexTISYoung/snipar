"""Equal-width markers on the bundled GRCh38 deCODE crossover maps."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

SHA256 = "a035dde4143666ad084f7c553e5c75cd538bf11848c40a10979044c69482a03e"


def maps(source):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Unexpected source table SHA-256")
    table = np.loadtxt(source, skiprows=1)
    for c in range(1, 23):
        a = table[table[:, 0] == c, 1:].copy()
        assert a[0, 0] == 0 and np.all(np.diff(a[:, 0]) == 1000000)
        a[:, 1:] /= 100
        delta = np.diff(a[:, 1:], axis=0)
        assert np.isfinite(a).all() and (delta >= 0).all()
        # Ignore only terminal runs where both maps are flat.
        active = np.flatnonzero(delta.sum(1) > 0)
        yield a[active[0]:active[-1]+2]


def write(source, loci, out):
    curves = list(maps(source))
    span = np.array([a[-1, 0] - a[0, 0] for a in curves], dtype=np.int64)
    n, remainder = np.divmod(loci * span, span.sum())
    n[np.argsort(-remainder, kind="stable")[:loci - n.sum()]] += 1
    if n.min() < 2:
        raise ValueError("At least two loci per autosome are required")
    full = np.zeros(2)
    effective = np.zeros(2)
    out.parent.mkdir(exist_ok=True, parents=True)
    with out.open("w") as f:
        print("chrom", "bp", "morgans", "paternal", "maternal", sep="\t", file=f)
        for c, (a, k) in enumerate(zip(curves, n), 1):
            bp = np.rint(a[0,0] + (np.arange(k) + .5) * span[c-1] / k).astype(int)
            pos = np.array([np.interp(bp, a[:,0], a[:,j]) for j in (1,2)]).T
            assert np.all(np.diff(bp) > 0) and np.all(np.diff(pos, axis=0) >= 0)
            for x, (p, m) in zip(bp, pos):
                print(c, x, f"{(p+m)/2:.12f}", f"{p:.12f}", f"{m:.12f}", sep="\t", file=f)
            full += a[-1,1:] - a[0,1:]
            effective += pos[-1] - pos[0]
    assert n.sum() == loci
    return dict(loci=loci, span_bp=int(span.sum()), counts=n.tolist(),
                width_bp_min_max=[float(min(span/n)), float(max(span/n))],
                full_map_M=[float(full.mean()), *full.tolist()],
                marker_span_M=[float(effective.mean()), *effective.tolist()],
                sha256=hashlib.sha256(out.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="SNIPar util_data/decode_map/crossovers.tsv")
    parser.add_argument("--loci", type=int, default=1408)
    parser.add_argument("--out", type=Path, default=Path("human.tsv"))
    a = parser.parse_args()
    if a.source is None:
        from snipar.sex_maps import TABLE
        a.source = TABLE
    print(json.dumps(write(a.source, a.loci, a.out)))
