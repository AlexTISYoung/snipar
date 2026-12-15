"""Independent reference calculation for checking the synthetic PGS example.

The test uses the generating parental origins on a shared marker grid. Cohort
analyses use pgs.py --robust with external SNP weights.
"""
import csv
import hashlib
import itertools
import math
from collections import Counter
from pathlib import Path

import numpy as np

from snipar.wfadmix.estimate import pedigree, read_text, score_rows, solve
from snipar.wfadmix.phase import table


def write_table(path, names, rows, delimiter="\t"):
    with open(path, "w", newline="") as stream:
        writer = csv.writer(stream, delimiter=delimiter, lineterminator="\n")
        writer.writerow(names)
        writer.writerows(rows)


def locus(chrom, pos):
    c, p = int(chrom.removeprefix("chr")), int(pos)
    if not 1 <= c <= 22 or p < 1:
        raise ValueError("Expected 1-based autosomal coordinates")
    return c, p


def loading_weights(path, pc):
    """Input p and unscaled eigenvector V are expressed for a1, which may be REF."""
    panel = {}
    for row in table(path):
        key = locus(row["chrom"], row["pos"])
        ref, alt, a1 = row["ref"], row["alt"], row["a1"]
        p, v = float(row["p"]), float(row[pc])
        if key in panel or a1 not in (ref, alt) or ref == alt or not 0 < p < 1 or not math.isfinite(v):
            raise ValueError(f"Duplicate or invalid loading at {key}")
        if not all(a and set(a) <= set("ACGT") for a in (ref, alt)):
            raise ValueError("Normalize to forward-strand biallelic DNA alleles")
        panel[key] = (ref, alt, a1, p, v)
    m = len(panel)
    if not m:
        raise ValueError("Empty loading panel")
    return {key: (r, a, e, p, v / math.sqrt(m * 2 * p * (1 - p)))
            for key, (r, a, e, p, v) in panel.items()}


def _orientations(path, parent):
    def key(row):
        return locus(row["chrom"], row["pos"])
    previous = (0, 0)
    for site, group in itertools.groupby(table(path), key):
        if site <= previous:
            raise ValueError("Sort orientations by chromosome and position")
        previous = site
        slots = {}
        for r in group:
            child, h = r["child"], int(r["hap"])
            if child in slots or not r["parent1"] or parent.get(child) != r["parent1"] or h not in (0, 1, 2):
                raise ValueError(f"Invalid orientation or parent ID for {child} at {site}")
            slots[child] = h
        yield site, slots


def _snipar_rows(families):
    """The positional pedigree file requires resolved parental roles."""
    sizes = Counter(r["family"] for r in families)
    rows = []
    for r in families:
        roles = {r["role" + k]: r["parent" + k] for k in "12" if r["parent" + k]}
        if not r["parent1"] and sizes[r["family"]] < 2:
            continue
        if set(roles) - {"mother", "father"} or len(roles) != sum(bool(r["parent"+k]) for k in "12"):
            continue
        rows.append([r["family"], r["child"], roles.get("father", "0"), roles.get("mother", "0")])
    return rows


def project(vcf, families, orientation, loadings, pc, out, min_coverage=0.98):
    """Stream loci and accumulate projected scores on a shared mask per nuclear family."""
    if not 0 < min_coverage <= 1:
        raise ValueError("min_coverage must be in (0,1]")
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rows = score_rows(families)
    ids = pedigree(rows)
    ped = _snipar_rows(rows)
    write_table(out / "pedigree.txt", ["FID", "IID", "FATHER_ID", "MOTHER_ID"], ped, " ")
    panel = loading_weights(loadings, pc)
    fams, group = np.unique([r["family"] for r in rows], return_inverse=True)
    nf = len(fams)
    observed1, observed2 = [np.array([bool(r["parent" + k]) for r in rows]) for k in "12"]
    scores = np.zeros((len(rows), 5))
    used, mass = np.zeros(nf, int), np.zeros(nf)
    orientations = _orientations(orientation, {r["child"]: r["parent1"] for r in rows})
    site, slots = next(orientations, (None, None))
    status, weights, seen = {}, [], set()
    shift = 0.
    previous, index = (0, 0), None
    with read_text(vcf) as stream:
        for line in stream:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.split()[9:]
                index = {s: i for i, s in enumerate(samples)}
                if len(index) != len(samples) or not set(ids) <= set(index):
                    raise ValueError("Duplicate VCF samples or missing family genotypes")
                # Use the child's slot as a vectorization placeholder only. No absent parent is scored.
                child, p1, p2 = [np.array([index[r[k] or r["child"]] for r in rows])
                                 for k in ("child", "parent1", "parent2")]
                probands = np.array([index[r[1]] for r in ped], dtype=int)
                continue
            fields = line.rstrip().split("\t")
            key = locus(*fields[:2])
            if index is None or key <= previous or len(fields) != 9 + len(index):
                raise ValueError("Require a sorted VCF with one variant per position and one GT per sample")
            previous = key
            if key not in panel:
                continue
            ref, alt, a1, p, w = panel[key]
            sid = fields[2] if fields[2] != "." else ":".join(fields[i] for i in (0, 1, 3, 4))
            if fields[6] != "PASS":
                status[key] = "filter"
                continue
            if fields[3:5] != [ref, alt]:
                status[key] = "allele_mismatch"
                continue
            if w == 0:
                status[key] = "zero"
                continue
            if sid in seen:
                raise ValueError("VCF IDs must be unique for snipar scoring")
            seen.add(sid)
            status[key] = "used"
            weights.append((sid, w, a1, ref if a1 == alt else alt))
            while site is not None and site < key:
                site, slots = next(orientations, (None, None))
            h = np.array([slots.get(r["child"], 0) if site == key else 0 for r in rows])
            gt_pos = fields[8].split(":").index("GT")
            gts = [s.split(":")[gt_pos] for s in fields[9:]]
            if any(g not in ("0|0", "0|1", "1|0", "1|1", ".|.", "./.", ".") for g in gts):
                raise ValueError("Expected phased, biallelic GTs or fully missing genotypes")
            a = "1" if a1 == alt else "0"
            dosage = np.array([g.count(a) if "." not in g else -1 for g in gts])
            if len(probands):
                called = dosage[probands]
                if (called >= 0).any():
                    shift += (called[called >= 0].mean() - 2 * p) * w
            d, d1, d2 = dosage[child], dosage[p1], dosage[p2]
            first = np.array([gts[i][0] == a for i in child], dtype=int)
            t1 = np.where(h == 2, d - first, first)
            t2 = d - t1
            # Homozygous children have the same allele on either haplotype.
            ok = (d >= 0) & (d1 >= 0) & (d2 >= 0)
            ok &= ~observed1 | (((h != 0) | (d != 1)) & (abs(d1 - 2*t1) <= 1))
            ok &= ~observed2 | (abs(d2 - 2*t2) <= 1)
            keep = np.bincount(group, weights=~ok, minlength=nf) == 0
            used += keep
            mass += keep * (w*w * 2*p*(1-p))
            values = np.column_stack((d-2*p, d1-2*p, d2-2*p, t1-p, t2-p))
            scores += values * (w * keep[group, None])
    if not weights:
        raise ValueError("No nonzero loading matched the PASS VCF alleles")
    write_table(out / "weights.txt", ["SNP", "b", "A1", "A2"], weights, " ")
    write_table(out / "variants.tsv", ["chrom", "pos", "status"],
                ((c, pos, status.get((c, pos), "absent")) for c, pos in panel))
    requested = sum(w != 0 for *_, w in panel.values())
    total = sum(w*w*2*p*(1-p) for _, _, _, p, w in panel.values())
    keep = (used / requested >= min_coverage) & (mass / total >= min_coverage - 1e-12)
    write_table(out / "coverage.tsv", ["family", "n_used", "loading_mass_fraction", "pass"],
                zip(fams, used, mass / total, keep.astype(int)))
    scores[~keep[group]] = np.nan
    scores[~observed1, 1] = scores[~observed1, 3] = np.nan
    scores[~observed2, 2] = scores[~observed2, 4] = np.nan
    columns = [k + "_" + pc for k in ("x", "p1", "p2", "t1", "t2")]
    for r, values in zip(rows, scores):
        r.update({k: v if np.isfinite(v) else "" for k, v in zip(columns, values)})
    write_table(out / "scores.tsv", rows[0].keys(), (r.values() for r in rows))
    audit = dict(pc=pc, loading_sha256=hashlib.sha256(Path(loadings).read_bytes()).hexdigest(),
                 M=len(panel), requested_nonzero=requested, matched=len(weights), min_coverage=min_coverage,
                 variant_status=dict(Counter(status.get(k, "absent") for k in panel)),
                 families=nf, retained=int(sum(keep)), snipar_eligible=len(ped),
                 snipar_center_shift=float(shift))
    return rows, audit


def parent_model(rows, phenotypes, pc, scale_phen=False):
    """Equal weight per observed parent. Cluster both parents and all siblings together."""
    outcomes = {}
    if isinstance(phenotypes, dict):
        outcomes.update(phenotypes)
    for row in (() if isinstance(phenotypes, dict) else table(phenotypes)):
        if row["y"] in ("NA", "", "."):
            continue
        ident = row["parent"]
        if not ident or ident in outcomes or not math.isfinite(float(row["y"])):
            raise ValueError("Expected one finite outcome per observed parent")
        outcomes[ident] = float(row["y"])
    pairs = []
    for r in rows:
        for k in "12":
            parent = r["parent" + k]
            if parent in outcomes and r[f"t{k}_{pc}"] != "" and r[f"p{k}_{pc}"] != "":
                pairs.append((r["family"], parent, float(r[f"t{k}_{pc}"]),
                              float(r[f"p{k}_{pc}"]), outcomes[parent]))
    if not pairs:
        return {"status": "no matched parental outcomes and transmissions"}
    fam, parent, transmitted, full, y = zip(*pairs)
    counts = Counter(parent)
    scale = np.std(list(dict(zip(parent, full)).values()))
    if not scale > 0:
        return {"status": "no variation between parents"}
    sd = float(np.std(list(dict(zip(parent, y)).values())))
    if scale_phen:
        if not np.isfinite(sd) or sd <= 0:
            raise ValueError("Cannot standardize a constant or invalid parent phenotype")
        y = np.asarray(y) / sd
    weights = np.array([counts[p] ** -0.5 for p in parent])
    design = np.column_stack((np.array(transmitted) / scale, np.array(full) / scale, np.ones(len(y))))
    fit = solve([(design * weights[:, None], weights * y, np.unique(fam, return_inverse=True)[1], 0)])
    fit.pop("children", None)
    fit.update(terms=["transmitted", "parent", "intercept"], parents=len(counts),
               pairs=len(pairs), parent_sd=float(scale), outcome="parent",
               phenotype_sd=sd, scale_phen=scale_phen)
    return fit


def _compare(x, y):
    a, b = np.array(x), np.array(y)
    if not len(a):
        return dict(n=0)
    return dict(n=len(a), r=float(np.corrcoef(a, b)[0, 1]) if np.ptp(a) and np.ptp(b) else None,
                rmse=float(np.sqrt(np.mean((a-b)**2))), max_abs=float(max(abs(a-b))))


def calibration(rows, pc, released=None):
    """Descriptive slope per pair and absolute-scale checks on matching axes."""
    full, transmitted, parents, errors = [], [], {}, []
    for r in rows:
        if r["x_" + pc] == "":
            continue
        for j in "12":
            if r["parent" + j]:
                full.append(float(r[f"p{j}_{pc}"]))
                transmitted.append(float(r[f"t{j}_{pc}"]))
                parents[r["parent" + j]] = full[-1]
        if r["parent2"]:
            errors.append(abs(float(r["x_"+pc]) - sum(transmitted[-2:])))
    slope = None
    if full and np.ptp(full):
        slope = float(np.polyfit(full, transmitted, 1)[0])
    checks = dict(pairs=len(full), transmitted_on_parent=slope,
                  trios=len(errors), max_trio_sum_error=max(errors, default=None))
    if released is not None:
        reference = {}
        for row in table(released):
            if row["id"] in reference or not math.isfinite(float(row[pc])):
                raise ValueError("Released PC table must have unique IDs and finite values")
            reference[row["id"]] = float(row[pc])
        overlap = sorted(reference.keys() & parents.keys())
        checks["parent_vs_release"] = _compare([parents[p] for p in overlap], [reference[p] for p in overlap])
    return checks


def ancestry_correlations(rows, pc, ancestry, source):
    """Descriptive, paired comparisons. A diploid PC has different units from ancestry."""
    reference = list(table(ancestry))
    pedigree(reference)
    other = {r["child"]: r for r in reference}
    comparisons = {k: ([], []) for k in ("child", "transmitted", "transmission_residual")}
    for r in rows:
        a = other.get(r["child"])
        if not a:
            continue
        if any(r[k] != a[k] for k in ("family", "parent1", "parent2")):
            raise ValueError("Ancestry and PC pedigrees disagree")
        for key, fields in (("child", ["x"]), ("transmitted", ["t1"]),
                            ("transmission_residual", ["t1", "p1"])):
            values = [(record[f"{field}_{name}"]) for record, name in [(r, pc), (a, source)] for field in fields]
            if any(v in ("", "NA", ".") for v in values):
                continue
            vals = np.array(values, float).reshape(2, len(fields))
            if np.isfinite(vals).all():
                pair = vals @ np.array([1, -.5][:len(fields)])
                for store, value in zip(comparisons[key], pair):
                    store.append(value)
    return {key: {k: v for k, v in _compare(x, y).items() if k in ("n", "r")}
            for key, (x, y) in comparisons.items()}
