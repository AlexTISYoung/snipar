"""Describe which family transmissions carry PC variance on a shared ancestry grid."""
from collections import defaultdict

import numpy as np

from snipar.wfadmix.estimate import pedigree, score_rows


def transmission_variation(rows, pc, ancestry, source):
    """Raw within-family sums of squares. No phenotype-based selection or imputation."""
    reference = score_rows(ancestry)
    pedigree(reference)
    lookup = {r["child"]: r for r in reference}
    if "x_" + source not in reference[0]:
        raise ValueError("Requested --source is absent from the ancestry scores")
    families = defaultdict(list)
    for row in rows:
        a = lookup.get(row["child"])
        if a is None:
            continue
        if any(row[k] != a[k] for k in ("family", "parent1", "parent2")):
            raise ValueError("Ancestry and PC pedigrees disagree")
        families[row["family"]].append((row, a))

    def pair(r, a, prefix):
        raw = [r[prefix+"_"+pc], a[prefix+"_"+source]]
        return np.array([np.nan if t in ("", "NA", ".") else float(t) for t in raw])

    strata = defaultdict(list)
    for block in families.values():
        r, _ = block[0]
        if r["parent2"]:
            key = "trios"
            diffs = [pair(c, a, "x") - .5*(pair(c, a, "p1") + pair(c, a, "p2")) for c, a in block]
        elif r["parent1"]:
            key = "duos"
            diffs = [pair(c, a, "t1") - .5*pair(c, a, "p1") for c, a in block]
        else:
            key = "siblings"
            diffs = [pair(c, a, "x") for c, a in block]
        d = np.asarray(diffs)
        d = d[np.isfinite(d).all(axis=1)]
        if key == "siblings":
            if len(d) < 2:
                continue
            d -= d.mean(axis=0)
        if len(d):
            strata[key].append(d)

    def summary(blocks):
        p, a = np.vstack(blocks).T
        xx, yy, xy = float(p @ p), float(a @ a), float(p @ a)
        result = dict(families=len(blocks), children=len(p), pc_ss=xx, source_ss=yy,
                      cross_product=xy, squared_alignment=xy**2/(xx*yy) if min(xx, yy) > 1e-24 else None)
        # Descriptive only. Grouping by realized transmissions must not become a fit filter.
        near_zero = [float(np.max(np.abs(d[:, 1]))) for d in blocks]
        weights = [float(d[:, 0] @ d[:, 0]) for d in blocks]
        result["by_max_abs_source_contrast"] = [
            dict(at_most=cut, families=sum(x <= cut for x in near_zero),
                 pc_ss_fraction=sum(w for x, w in zip(near_zero, weights) if x <= cut)/xx if xx > 0 else None)
            for cut in (1e-12, .001, .005, .01)]
        return result
    if not strata:
        return {"status": "no complete paired contrasts"}
    return dict(pc=pc, source=source, pooled=summary([d for group in strata.values() for d in group]),
                designs={key: summary(group) for key, group in strata.items()},
                interpretation="Raw contrasts before covariates or outcome filtering. A small realized "
                               "source change does not establish single-source ancestry.")
