"""Generate a three-source sparse-covariance regression check. No cohort data."""
import argparse
import csv
import itertools
from pathlib import Path

import numpy as np


def generate(destination, families=240, seed=2940):
    out = Path(destination)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    beta = np.array([.9, -.7, 0.])
    # K = .40 * sibling + .15 * first-child cousin-pair + .45 * I.
    vg, vf, ve = .6, .35, .5
    labels = ["family", "child", "parent1", "parent2", "role1", "role2", "y", "covariate"]
    with (out / "scores.tsv").open("w") as scores, (out / "relatives.seg").open("w") as pairs:
        writer = csv.writer(scores, delimiter="\t", lineterminator="\n")
        writer.writerow(labels + [k+"_"+a for k in ("x", "p1", "p2", "t1") for a in "ABC"])
        print("ID1 ID2 PropIBD", file=pairs)
        for f in range(families):
            family = f"f{f}"
            kind = f % 3  # trio, duo, or full sibs
            count = 2 + int(f % 5 == 0) if kind == 2 else 1 + int(f % 2 == 0)
            children = [f"{family}_C{i}" for i in range(count)]
            for a, b in itertools.combinations(children, 2):
                print(a, b, .4, file=pairs)
            if f % 2 == 0:
                cousin = rng.normal()
            else:
                print(f"f{f-1}_C0", children[0], .15, file=pairs)
            shared = np.sqrt(.4*vg + vf) * rng.normal()
            haplotypes = rng.dirichlet([.7, 1., 1.2], size=(2, 2))
            if f % 10 == 0:
                haplotypes[:] = np.eye(3)[f % 3]
            p1, p2 = haplotypes.mean(axis=1)
            for i, child in enumerate(children):
                t1, t2 = haplotypes[[0,1], rng.integers(2, size=2)] / 2
                x = t1 + t2
                d = [x - (p1+p2)/2, t1 - p1/2, x][kind]
                c = rng.normal()
                mean = 4 + .3*c + d @ beta + .5*p1[0] - (.15*p2[1] if kind==0 else 0)
                genetic = np.sqrt(.15*vg)*(cousin if i==0 else rng.normal())
                y = mean + shared + genetic + np.sqrt(.45*vg+ve)*rng.normal()
                blank = [""]*3
                writer.writerow([family, child, family+"_M" if kind<2 else "", family+"_F" if kind==0 else "",
                                 "mother" if kind<2 else "", "father" if kind==0 else "", y, c,
                                 *x, *(p1 if kind<2 else blank), *(p2 if kind==0 else blank),
                                 *(t1 if kind<2 else blank)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", dest="destination", type=Path, required=True)
    parser.add_argument("--families", type=int, default=240)
    parser.add_argument("--seed", type=int, default=2940)
    generate(**vars(parser.parse_args()))
