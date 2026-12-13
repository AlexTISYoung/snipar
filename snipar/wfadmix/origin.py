"""Genotype anchors, phase-switch posteriors and common-mask ancestry summaries."""
from __future__ import annotations

import csv
import json
from collections import Counter
from itertools import groupby
from pathlib import Path

import numpy as np
from scipy.special import expit

from .estimate import pedigree, read_text

def anchors(child, p1, p2=None):
    """Return +1 if only hap1 can come from p1, -1 if only hap2, 0 otherwise."""
    def compatible(parent, allele):
        return (parent == allele[..., None]).any(-1)
    first = compatible(p1, child[..., 0])
    second = compatible(p1, child[..., 1])
    if p2 is not None:
        first &= compatible(p2, child[..., 1])
        second &= compatible(p2, child[..., 0])
    return first.astype(np.int8) - second, ~(first | second)


def posterior(anchor, cm, switch_rate=.05, error=.001):
    """P(hap1 is from parent1) from a 2-state HMM, columns are children."""
    if not 0 < error < .5 or not 0 <= switch_rate or not np.isfinite(switch_rate):
        raise ValueError("Invalid HMM parameters")
    log_lr = np.log((1-error)/error) * anchor
    if switch_rate == 0:
        return np.broadcast_to(expit(log_lr.sum(0)), anchor.shape)
    p = -.5*np.expm1(-2*switch_rate*np.diff(cm)/100)
    if np.any(p < 0):
        raise ValueError("Map must be nondecreasing")

    def predict(log_odds, prob):
        if prob == 0:
            return log_odds
        same, flip = np.log1p(-prob), np.log(prob)
        return np.logaddexp(log_odds+same, flip)-np.logaddexp(log_odds+flip, same)

    post = log_lr.copy()
    for j in range(1, len(cm)):
        post[j] += predict(post[j-1], p[j-1])
    future = np.zeros_like(post[0])
    for j in range(len(cm)-2, -1, -1):
        future = predict(future + log_lr[j+1], p[j])
        post[j] += future
    return expit(post)


def _markers(path, people):
    with read_text(path) as src:
        fmt = None
        for line in src:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n\r").split("\t")
            if line.startswith("#CHROM"):
                idx = {s: i for i, s in enumerate(fields[9:], 9)}
                if len(idx) != len(fields)-9 or set(people)-idx.keys():
                    raise ValueError("VCF missing pedigree samples or duplicate IDs")
                fmt = [idx[s] for s in people]
                continue
            if fmt is None or fields[6] != "PASS" or "," in fields[4]:
                raise ValueError("Use harmonized PASS biallelic VCF")
            gt = fields[8].split(":").index("GT")
            codes = [fields[i].split(":")[gt] for i in fmt]
            if not set(codes) <= {"0|0", "0|1", "1|0", "1|1"}:
                raise ValueError("Complete phased genotypes required")
            yield (fields[0], int(fields[1])), np.array([(s[0]=="1", s[2]=="1")
                                                        for s in codes], dtype=bool), tuple(fields[2:5])


def _ancestry(path, people, sources, cutoff):
    index = {s: i for i, s in enumerate(sources)}
    with read_text(path) as src:
        for key, group in groupby(csv.DictReader(src, delimiter="\t"),
                                  key=lambda r: (r["chrom"], int(r["pos"]))):
            calls = {}
            for r in group:
                if r["sample"] in calls:
                    raise ValueError("Duplicate ancestry row")
                values = [r["conf1"], r["conf2"]]
                conf = [float(v) if v not in ("", "NA", ".") else -1. for v in values]
                if any(not 0 <= c <= 1 for v, c in zip(values, conf) if v not in ("", "NA", ".")):
                    raise ValueError("Invalid LAI probability")
                if cutoff and min(conf) < 0:
                    raise ValueError("Missing LAI confidence. Use --min-confidence 0 for hard calls.")
                calls[r["sample"]] = (index[r["hap1"]], index[r["hap2"]],
                                      cutoff == 0 or min(conf) >= cutoff, min(conf) < 0)
            if not set(people) <= calls.keys():
                raise ValueError("Missing LAI sample at " + str(key))
            arr = np.array([calls[s] for s in people], dtype=np.int16)
            yield key, arr[:, :2], arr[:, 2].astype(bool), int(arr[:, 3].sum())


def _chromosomes(map_path, vcf, ancestry):
    seen = set()
    with read_text(map_path) as src:
        for chrom, sites in groupby(csv.DictReader(src, delimiter="\t"), key=lambda r: r["chrom"]):
            if chrom in seen or chrom.removeprefix("chr") not in {str(i) for i in range(1, 23)}:
                raise ValueError("Use contiguous, nonrepeated autosomes")
            seen.add(chrom)
            pos, cm, gt, lai, ok, hard, variants = [], [], [], [], [], 0, []
            for site in sites:
                k = (chrom, int(site["pos"]))
                v, a = next(vcf, None), next(ancestry, None)
                if v is None or a is None or v[0] != k or a[0] != k:
                    raise ValueError("VCF, map and LAI coordinates/order differ at " + str(k))
                pos.append(k[1])
                cm.append(float(site["cm"]))
                gt.append(v[1])
                variants.append(v[2])
                lai.append(a[1])
                ok.append(a[2])
                hard += a[3]
            if (len(pos) < 2 or min(pos) < 1 or np.any(np.diff(pos) <= 0) or not
                    np.isfinite(cm).all() or np.any(np.diff(cm) < 0) or cm[-1] <= cm[0]):
                raise ValueError("Invalid or nonmonotone genetic map")
            yield chrom, np.array(pos), np.array(cm), np.stack(gt), np.stack(lai), np.stack(ok), hard, variants
    if not seen or next(vcf, None) is not None or next(ancestry, None) is not None:
        raise ValueError("Missing or extra sites relative to map")


def score(families, vcf, calls, map_path, sources, out, weighting="bp",
          min_confidence=0., min_posterior=.9, min_coverage=.95, switch_rate=.05, joint=None, phase_dir=None):
    from .learn import projection_metadata

    if len(sources) < 2 or len(set(sources)) != len(sources):
        raise ValueError("Use >=2 unique ancestry sources")
    if not (0 <= min_confidence <= 1 and .5 < min_posterior <= 1 and 0 < min_coverage <= 1):
        raise ValueError("Invalid thresholds")
    out = Path(out)
    if phase_dir and Path(phase_dir).resolve() == out.resolve():
        raise ValueError("Keep the original orientation evidence in a separate directory")
    learned = projection_metadata(calls, vcf, map_path, sources)
    out.mkdir(exist_ok=True, parents=True)
    with read_text(families) as src:
        rows = list(csv.DictReader(src, delimiter="\t"))
    people = pedigree(rows)
    index = {s: i for i, s in enumerate(people)}
    fi, inv = np.unique([r["family"] for r in rows], return_inverse=True)
    child, p1, p2 = [np.array([index.get(r[key], -1) for r in rows])
                     for key in ("child", "parent1", "parent2")]
    ids = np.flatnonzero(p1 >= 0)
    trio = p2[ids] >= 0
    cols = ["x_", "p1_", "p2_", "t1_"]
    total = np.zeros((len(rows), 4, len(sources)))
    observed = np.zeros((len(rows), 4))
    span = 0.
    qc, lengths = Counter(), {}
    qc["unknown_parent1_roles"] = sum(rows[i]["role1"] not in ("mother", "father") for i in ids)
    evidence = None
    if phase_dir:
        if joint:
            raise ValueError("Supply joint evidence at phasing time")
        from .phase import aligned_evidence
        evidence = aligned_evidence(phase_dir, vcf, map_path, rows, ids)
    markers = _markers(vcf, people)
    ancestry = _ancestry(calls, people, sources, min_confidence)
    with read_text(out/"orientation.tsv", "wt") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(["chrom", "pos", "child", "parent1", "hap", "posterior"])
        for chrom, pos, cm, gt, lai, ok, hard, variants in _chromosomes(map_path, markers, ancestry):
            gaps = np.diff(pos if weighting == "bp" else cm)
            weight = (np.r_[gaps, 0.] + np.r_[0., gaps])/2
            lengths[chrom] = float(weight.sum())
            span += weight.sum()
            qc.update(markers=len(pos), hard_sample_sites=hard, parent_child_sites=len(pos)*len(ids))
            a, err = anchors(gt[:, child[ids]], gt[:, p1[ids]])
            if trio.any():
                j = ids[trio]
                a[:, trio], err[:, trio] = anchors(gt[:, child[j]], gt[:, p1[j]], gt[:, p2[j]])
            if err.any():
                raise ValueError("Mendelian inconsistency after QC. Resolve before scoring.")
            if evidence is None:
                prob = posterior(a, cm, switch_rate)
            else:
                prob = np.stack([next(evidence) for bp in pos])
            if joint:
                from .joint import joint_origin
                prob, counts = joint_origin(joint, chrom, pos, rows, ids, prob, a, gt, index,
                                            min_posterior, variants)
                qc.update(counts)
            conf = np.maximum(prob, 1-prob)
            orient = np.where(conf >= min_posterior, np.where(prob > .5, 1, 2), 0)
            qc.update(anchors=int((a != 0).sum()), unresolved=int((orient == 0).sum()),
                      switches=int(((orient[1:] * orient[:-1]) == 2).sum()),
                      anchor_conflicts=int((((a == 1) & (orient == 2)) |
                                            ((a == -1) & (orient == 1))).sum()))
            for j, bp in enumerate(pos):
                writer.writerows((chrom, bp, rows[i]["child"], rows[i]["parent1"],
                                  orient[j, z], format(conf[j, z], ".8g")) for z, i in enumerate(ids))

            # One common marker mask for all members of each nuclear family.
            common = np.ones((len(fi), len(pos)), bool)
            for sample in (child, p1, p2):
                has = sample >= 0
                np.logical_and.at(common, inv[has], ok[:, sample[has]].T)
            gam = lai[:, child[ids]]
            unambiguous = (orient != 0) | (gam[:, :, 0] == gam[:, :, 1])
            transmitted = np.where(orient == 2, gam[:, :, 1], gam[:, :, 0])
            qc["parent1_lai_conflicts"] += int(np.sum(unambiguous & ~(
                lai[:, p1[ids]] == transmitted[..., None]).any(-1)))
            qc["assessable_parent1_lai"] += int(unambiguous.sum())
            # Duos need parental orientation, trios and sibships need only dosage.
            # Use the same mask for both the observed parent and its gamete.
            duo_ok = common.copy()
            np.logical_and.at(duo_ok, inv[ids[~trio]], unambiguous[:, ~trio].T)
            enough = duo_ok[inv].T
            for j, sample in enumerate((child, p1, p2)):
                has = sample >= 0
                mask = (enough if j == 1 else common[inv].T)[:, has]
                for k in range(len(sources)):
                    dosage = (lai[:, sample[has]] == k).mean(axis=-1)
                    total[has, j, k] += (weight[:, None] * mask * dosage).sum(axis=0)
                observed[has, j] += (weight[:, None]*mask).sum(axis=0)
            mask = enough[:, ids] & unambiguous
            observed[ids, 3] += (weight[:, None]*mask).sum(axis=0)
            for k in range(len(sources)):
                total[ids, 3, k] += (weight[:, None]*mask*(transmitted == k)).sum(axis=0)/2

    if evidence is not None and next(evidence, None) is not None:
        raise ValueError("Unexpected extra orientation records")
    # A trio's optional transmitted marker set can differ from the full
    # parent's. Only store a paired score if the two spans agree.
    observed[(p2 >= 0) & ~np.isclose(observed[:, 3], observed[:, 1], rtol=1e-12), 3] = 0
    qc["children_failing_coverage"] = int((observed[:, 0]/span < min_coverage).sum())
    qc["duos_failing_coverage"] = int(((p1 >= 0) & (p2 < 0) &
                                        (observed[:, 3]/span < min_coverage)).sum())
    with read_text(out/"scores.tsv", "wt") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(list(rows[0]) + [col+k for col in cols for k in sources] +
                        [col+"coverage" for col in cols])
        for i, row in enumerate(rows):
            result = list(row.values())
            for j in range(4):
                if observed[i, j]/span >= min_coverage:
                    result.extend(total[i, j]/observed[i, j])
                else:
                    result.extend([""]*len(sources))
            writer.writerow(result + list(observed[i]/span))
    report = dict(counts=dict(qc), joint=bool(joint), lengths=lengths, weighting=weighting, sources=sources,
                  switch_rate=switch_rate, min_confidence=min_confidence,
                  min_posterior=min_posterior, min_coverage=min_coverage)
    if learned is not None:
        report["learned_projection"] = learned
    if phase_dir:
        meta = json.loads((Path(phase_dir)/"phase.json").read_text())
        report.update(phase_reused=True, switch_rate=meta["switch_rate"], joint=meta["joint"])
    (out/"diagnostics.json").write_text(json.dumps(report, indent=2)+"\n")
    return report
