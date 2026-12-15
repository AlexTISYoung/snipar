"""Build a paired conditional family experiment on the public chr22 benchmark."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import subprocess
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from experiments.chromosome import _vcf, _weights


def simulate(root, out, seed):
    with np.load(root / "truth/donors.npz", allow_pickle=False) as source:
        grid, cm, donors = source["grid"], source["cm"], source["founder_gt"]
    m, n = donors.shape[:2]
    if n != 150 or m != 10145:
        raise ValueError("Use the default 150-family chromosome simulation and fixed marker panel.")
    pos = grid[:, 0].astype(int)
    weights = _weights(pos)
    distance = np.r_[0., np.diff(cm) / 100.]
    indices = np.arange(m)
    rng = np.random.default_rng(seed)
    truth = np.zeros((m, n, 4, 2), np.uint8)
    gt = np.zeros_like(truth)
    profile = rng.permutation(np.repeat(np.arange(3), 50))
    major = np.empty(n, int)
    for k in range(3):
        major[profile == k] = rng.permutation(np.repeat([0,1], 25))
    for i, regime in enumerate(profile):
        base = major[i]  # A or B
        if regime == 0:
            mosaic = np.zeros((m,4), dtype=np.uint8)
        elif regime == 1:
            # One short tract on one parental copy. Target 0.5-5% of the four copies.
            while True:
                length = rng.uniform(.005, .05) * 4 * (pos[-1]-pos[0])
                start = rng.uniform(pos[0], pos[-1]-length)
                locus = (pos>=start) & (pos<start+length)
                if .005 <= weights[locus].sum()/4 < .05:
                    break
            mosaic = np.zeros((m,4), dtype=np.uint8)
            mosaic[locus,rng.integers(4)] = 1
        else:
            while True:
                q = rng.uniform(.25, .5)
                changes = rng.random((m,4)) < -np.expm1(-8*distance[:,None])
                changes[0] = True
                mosaic = np.column_stack([(rng.random(c.sum())<q)[c.cumsum()-1] for c in changes.T])
                minor = np.sum(weights*mosaic.mean(axis=1))
                if .15 <= minor <= .50:
                    break
        truth[:,i,:2] = (mosaic ^ base).reshape(m,2,2)
        for p in range(2):
            for h in range(2):
                gt[:,i,p,h] = donors[indices,i,p,truth[:,i,p,h],h]
            for kid in range(2,4):
                copy = (rng.integers(2)+rng.poisson(distance).cumsum()) % 2
                truth[:,i,kid,p] = truth[indices,i,p,copy]
                gt[:,i,kid,p] = gt[indices,i,p,copy]
    names = [f"S{i:04d}" for i in range(n*4)]
    _vcf(out / "phased.vcf", names, grid, gt.reshape(m,n*4,2))
    np.savez_compressed(out / "truth.npz", truth=truth, kind=profile, weight=weights, pos=pos)
    return dict(families=n, samples=n*4, markers=m, seed=seed, simulated_generations=8)


def call(root, out, java, jar, em, workers):
    path = Path(jar)
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    args = [java,"-Xmx2g","-jar",str(path),f"gt={out/'phased.vcf'}",
            f"ref={root/'reference.vcf.gz'}",f"ref-panel={root/'reference.tsv'}",
            f"map={root/'plink.map'}",f"out={out/'chr22'}","gen=8",f"em={em}",
            "probs=true","seed=2418","min-maf=0","min-mac=0",f"nthreads={workers}"]
    before = time.monotonic()
    with (out / "caller.log").open("w") as f:
        subprocess.run(args, stdout=f, stderr=subprocess.STDOUT, check=True)
    return dict(flare_sha256=sha, seconds=round(time.monotonic()-before,2),em=em,workers=workers)


def main():
    os.umask(0o077)
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--java", default="java")
    ap.add_argument("--jar", required=True)
    ap.add_argument("--workers", type=int,default=2)
    ap.add_argument("--em", choices=["false","true"],default="true")
    ap.add_argument("--seed", type=int,default=950)
    a = ap.parse_args()
    a.out.mkdir(mode=0o700, parents=True, exist_ok=False)
    report=simulate(a.root,a.out,a.seed)
    print("Generated",report,flush=True)
    report.update(call(a.root,a.out,a.java,a.jar,a.em,a.workers))
    (a.out/"setup.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report,flush=True)


if __name__=="__main__":
    main()
