"""Compare integrated family contrasts on identical chromosome 22 pedigrees."""
import argparse
import json
from pathlib import Path

import numpy as np

from snipar.wfadmix.estimate import demean, design_masks, load_scores


def contrasts(path, labels):
    rows, y, family, x, p, q, t, cov = load_scores(path, labels[:2], labels[2])
    trio, duo, sibs, _ = design_masks(y, family, x, p, q, t, cov)
    if not np.all(trio | duo | sibs):
        raise ValueError("Requires complete matched designs for all offspring")
    observed = demean(x, family)
    observed[trio] = x[trio] - (p[trio] + q[trio])/2
    observed[duo] = t[duo] - p[duo]/2
    # The omitted third contrast follows from the unit-sum constraint.
    d = np.column_stack((observed, -observed.sum(1)))
    keys = [tuple(r[k] for k in ("family", "child", "parent1", "parent2")) for r in rows]
    masks = {"trios":trio, "duos":duo, "siblings":sibs, "pooled":trio | duo | sibs}
    return keys, family, masks, d


def analyze(root, condition, methods, reps=5000, seed=1561):
    keys, groups, masks, exact = contrasts(root/"truth/scores.tsv", ("A","B","C"))
    if not all(m.any() for m in masks.values()):
        raise ValueError("Expect all three family designs")
    rng = np.random.default_rng(seed)
    # Preserve the number of whole families in each design on every draw.
    counts = np.zeros((reps, groups.max()+1), dtype=int)
    for m in ("trios", "duos", "siblings"):
        ids = np.unique(groups[masks[m]])
        counts[:, ids] = rng.multinomial(len(ids), np.full(len(ids), 1/len(ids)), size=reps)
    sizes = counts @ np.bincount(groups)
    estimates, boot = {}, {}
    for method in methods:
        folder = root/condition/method
        meta = json.loads((folder/"audit.json").read_text())
        if meta["condition"] != condition or meta["label"] != method:
            raise ValueError("Wrong method or condition")
        ids, _, design, pred = contrasts(folder/"scores.tsv", meta["labels_for_ABC"])
        if ids != keys or any(not np.array_equal(design[k], m) for k,m in masks.items()):
            raise ValueError("Family membership, design or order changed")
        loss = ((pred - exact)**2).mean(axis=1)
        estimates[method] = {k:float(np.sqrt(loss[m].mean())) for k,m in masks.items()}
        boot[method] = np.sqrt((counts @ np.bincount(groups, weights=loss))/sizes)
    differences = {}
    for prefix in ("","inferred-"):
        a, b = prefix+"gnomix", prefix+"flare"
        if a in boot and b in boot:
            differences[a+"_minus_"+b] = dict(
                delta=estimates[a]["pooled"]-estimates[b]["pooled"],
                paired_interval=np.quantile(boot[a]-boot[b],[.025,.975]).tolist())
    return dict(condition=condition, repetitions=reps, seed=seed,
                children={k:int(m.sum()) for k,m in masks.items()},
                families=len(np.unique(groups)), rmse=estimates, differences=differences)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--methods", nargs="+", default=["learn","learn_ld","rfmix","flare",
                                                   "gnomix","inferred-flare","inferred-gnomix"])
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    stats = [analyze(args.root, c, args.methods) for c in ("clean","switch")]
    args.out.write_text(json.dumps(stats,indent=2,allow_nan=False)+"\n")
