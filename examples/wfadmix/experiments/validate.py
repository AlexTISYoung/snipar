"""Held-out parent and phase validation on the deterministic Workbench fixture."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from snipar.wfadmix.estimate import pedigree, read_text
from snipar.wfadmix.origin import _markers, _ancestry, _chromosomes, anchors, posterior


def _rows(path):
    with read_text(path) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _ratio(x, y):
    return float(x / y) if y else None


def validate(example, calls):
    root = Path(example)
    prep = root/"prepared"
    rows = _rows(prep/"families.tsv")
    people = pedigree(rows)
    ids = {p: i for i, p in enumerate(people)}
    rows = [r for r in rows if r["parent1"]]
    orientation = {(r["chrom"], int(r["pos"]), r["child"], r["parent1"]): int(r["hap"])
                   for r in _rows(root/"truth_origins.tsv")}
    child, p1, p2 = [np.array([ids.get(r[k], -1) for r in rows])
                     for k in ("child", "parent1", "parent2")]
    trio = p2 >= 0
    data = _chromosomes(prep/"map.tsv", _markers(prep/"phased.vcf", people),
                        _ancestry(calls, people, ["A", "B"], 0))
    truth = _ancestry(root/"truth.tsv", people, ["A", "B"], 0)
    summaries = defaultdict(Counter)
    for chrom, pos, cm, gt, lai, _, _, _ in data:
        exact = np.stack([next(truth)[1] for _ in pos])
        slot = np.array([[orientation[chrom, bp, r["child"], r["parent1"]]
                          for r in rows] for bp in pos])
        target = np.take_along_axis(exact[:, child], (slot-1)[..., None], -1)[..., 0]
        for test in ("original", "injected"):
            # Swap both GT and ancestry order. This isolates orientation error
            # conditional on fixed calls. No LAI model is retrained here.
            swapped = np.zeros_like(slot, bool)
            if test == "injected":
                for i in range(len(rows)):
                    swapped[len(pos)//3+i%(len(pos)//3):, i] = True
            actual = np.where(swapped, 3-slot, slot)
            def flip(arr):
                return np.where(swapped[..., None], arr[:, child, ::-1], arr[:, child])
            geno, ancestry = flip(gt), flip(lai)
            duo, _ = anchors(geno, gt[:, p1])
            base = duo.copy()
            base[:, trio], _ = anchors(geno[:, trio], gt[:, p1[trio]], gt[:, p2[trio]])
            novel = (duo == 0) & (base != 0) & trio
            la, _ = anchors(ancestry, lai[:, p1])
            la[:, trio], _ = anchors(ancestry[:, trio], lai[:, p1[trio]], lai[:, p2[trio]])
            for name, a, rate in (("constant_GT", base, 0), ("switch_GT", base, .05),
                                  ("LAI_only", la, .05), ("masked_parent2", duo, .05)):
                prob = posterior(a, cm, rate)
                confident = np.maximum(prob, 1-prob) >= .90
                choose = np.where(prob >= .5, 1, 2)
                good = choose == actual
                tract = np.take_along_axis(ancestry, (choose-1)[..., None], -1)[..., 0]
                adj = confident[1:] & confident[:-1]
                switches = actual[1:] != actual[:-1]
                errors = (choose[1:] != choose[:-1]) != switches
                inferred_break = (tract[1:] != tract[:-1]) & adj
                true_break = target[1:] != target[:-1]
                stats = summaries[test, name]
                stats.update(n=good.size, called=confident.sum(), correct=(good & confident).sum(),
                             adjacent=adj.sum(), switch_errors=(errors & adj).sum(),
                             brier=((prob - (actual == 1))**2).sum(),
                             anchors=(base != 0).sum(),
                             conflicts=(((base == 1) & (choose == 2) | (base == -1) & (choose == 1))
                                        & confident).sum(),
                             tract_ok=((tract == target) & confident).sum(),
                             inferred_break=inferred_break.sum(), true_break=true_break.sum(),
                             match=(inferred_break & true_break).sum(),
                             heldout=novel.sum(), tested=(novel & confident).sum(),
                             heldout_ok=(good & novel & confident).sum())
    report = []
    for (test, name), s in summaries.items():
        r = dict(test=test, method=name, sites=int(s["n"]), anchors=int(s["anchors"]),
                 called=int(s["called"]), coverage=_ratio(s["called"], s["n"]),
                 origin_accuracy=_ratio(s["correct"], s["called"]),
                 brier=_ratio(s["brier"], s["n"]),
                 anchor_conflicts=int(s["conflicts"]), switch_errors=int(s["switch_errors"]),
                 adjacent_called=int(s["adjacent"]), switch_error_rate=_ratio(s["switch_errors"], s["adjacent"]),
                 transmitted_lai_accuracy=_ratio(s["tract_ok"], s["called"]),
                 boundary_f1=_ratio(2*s["match"], s["inferred_break"]+s["true_break"]))
        if name == "masked_parent2":
            r.update(heldout_sites=int(s["heldout"]), heldout_called=int(s["tested"]),
                     heldout_accuracy=_ratio(s["heldout_ok"], s["tested"]))
        report.append(r)
    return report


def main(argv=None, *, prog=None):
    parser = argparse.ArgumentParser(prog=prog, description=__doc__)
    parser.add_argument("--example", required=True)
    parser.add_argument("--calls", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    args.out.write_text(json.dumps(validate(args.example, args.calls), indent=2)+"\n")


if __name__ == "__main__":
    main()
