"""Read global ancestry proportions or projected PC scores in GRDR roster order."""

import csv
import gzip
import sqlite3
from pathlib import Path

import numpy as np

from .rdr_inputs import MISSING, pedigree_rows


def _table(path):
    """Accept blank fields in TSV files and explicit NA in whitespace tables."""
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        header = stream.readline()
        if "\t" in header:
            names = next(csv.reader([header], delimiter="\t"))
            rows = csv.reader(stream, delimiter="\t")
        else:
            names = header.split()
            rows = (line.split() for line in stream)
        if not names or not all(names) or len(set(names)) != len(names):
            raise ValueError(f"{path} has missing or duplicate columns")
        yield names
        for line, row in enumerate(rows, 2):
            if not row:
                continue
            if len(row) != len(names):
                raise ValueError(f"{path} has the wrong number of fields on line {line}")
            yield dict(zip(names, row))


def _parents(row, child, a, b):
    pair = tuple(None if row[k] in MISSING else row[k] for k in (a, b))
    if child in pair or (pair[0] and pair[0] == pair[1]):
        raise ValueError(f"Invalid parent IDs for {child}")
    return pair


def _align(home, family, parents, forward, reverse):
    # Family labels need not agree across files. The partitions must agree.
    if (not family or forward.setdefault(home, (family, parents)) != (family, parents)
            or reverse.setdefault(family, home) != home):
        raise ValueError("Inconsistent full-sibship grouping or parent IDs")


def _pedigree(path, index, home):
    result, forward, reverse = {}, {}, {}
    for row in pedigree_rows(path, typed=set(index)):
        child = row["child_id"]
        if child not in index:
            continue
        if child in result:
            raise ValueError(f"Duplicate pedigree child {child}")
        pair = _parents(row, child, "father_id", "mother_id")
        _align(home[index[child]], row["family_id"], pair, forward, reverse)
        result[child] = pair
    if len(result) != len(index):
        raise ValueError("Missing GRDR children in ancestry pedigree")
    return result


def _vector(row, columns, total):
    fields = [row[c] for c in columns]
    missing = [v in ("", ".", "NA", "N/A") for v in fields]
    if all(missing):
        return None
    if any(missing):
        raise ValueError("Incomplete ancestry or PC vector")
    values = np.asarray(fields, float)
    if not np.isfinite(values).all():
        raise ValueError("Expected finite ancestry or PC scores")
    if total is not None:
        if np.any(values < 0) or abs(values.sum() - total) > 1e-5:
            raise ValueError(f"Expected nonnegative ancestry fractions summing to {total}")
        # Keep a different omitted population from changing the fitted span
        # when the input proportions are rounded to a few decimal places.
        values *= total / values.sum()
    return values


def _wfadmix(rows, index, home, ped, fields, total, arrays):
    forward, reverse, seen = {}, {}, set()
    for row in rows:
        child = row["child"]
        if child not in index:
            continue
        i = index[child]
        if child in seen:
            raise ValueError(f"Duplicate WFAdmix child {child}")
        seen.add(child)
        pair = _parents(row, child, "parent1", "parent2")
        if pair[1] and not pair[0]:
            raise ValueError("A single observed parent must be parent1")
        _align(home[i], row["family"], pair, forward, reverse)
        if ped is not None:
            for j, parent in enumerate(pair):
                role = row.get(f"role{j+1}")
                if parent and (parent not in ped[child] or
                               (role in ("father", "mother") and
                                parent != ped[child][int(role == "mother")])):
                    raise ValueError(f"WFAdmix parent disagrees with GRDR pedigree for {child}")
        for key, columns in fields.items():
            amount = .5 if total and key == "t1" else total
            value = _vector(row, columns, amount)
            if value is not None:
                if key != "x" and not pair[int(key == "p2")]:
                    raise ValueError("Supplied a score for an unobserved parent")
                arrays[key][i] = value
        if pair[1]:
            # Never turn a trio that failed parent QC into a single-parent family.
            if np.isnan(arrays["p2"][i, 0]):
                arrays["t1"][i] = np.nan
        elif np.isfinite(arrays["t1"][i, 0]):
            if not np.isfinite(arrays["p1"][i, 0]):
                raise ValueError("A transmitted score requires the observed parent's score")
            if "t1_coverage" in row or "p1_coverage" in row:
                a, b = (float(row.get(k, "nan")) for k in ("p1_coverage", "t1_coverage"))
                if not (0 < a <= 1+1e-8 and 0 < b <= 1+1e-8 and abs(a-b) <= 1e-8):
                    raise ValueError("Duo parent and transmitted scores require matching coverage")


def _trios(design, index):
    """Current IBD designs retain parent keys for complete trios."""
    if design is None:
        return {}
    with sqlite3.connect(Path(design).resolve().as_uri()+'?mode=ro', uri=True) as db:
        if not db.execute("SELECT 1 FROM sqlite_master WHERE name='trio_offspring'").fetchone():
            return {}
        rows = db.execute("""SELECT c.id,p.id,m.id FROM trio_offspring t
                             JOIN trio_members c ON t.k=c.k
                             JOIN trio_members p ON t.p=p.k
                             JOIN trio_members m ON t.m=m.k""")
        return {c: (p,m) for c,p,m in rows if c in index}


def read_scores(path, ids, home, baseline=None, pedigree=None, pcs=False, *, design=None):
    """Align a score table to unique child IDs and their GRDR nuclear families.

    IID files contain one row per person, an optional FID and all K proportions.
    FID is ignored. With a cached trio or GRDR pedigree, two scores give a midparent.
    A global score alone cannot identify which alleles a single parent transmitted.

    WFAdmix scores.tsv contains x_, p1_, p2_ and t1_ fields for every source.
    On the ancestry scale t1 is already a diploid contribution summing to 1/2.
    Projected PCs (pcs=True) are signed and use every axis. Embedded phenotypes
    are ignored. Missing parent or transmission scores remain NaN for the caller
    to fall back to sibling differences when possible.
    """
    index = {child: i for i, child in enumerate(ids)}
    if (not index or len(index) != len(ids) or np.shape(home) != (len(ids),)
            or any(i in MISSING for i in index)):
        raise ValueError("Need unique nonmissing child IDs and one family per child")
    ped = None if pedigree is None else _pedigree(pedigree, index, home)
    rows = _table(path)
    names = next(rows)
    native = {"child", "family", "parent1", "parent2"} <= set(names)
    keys = ("x", "p1", "p2", "t1")
    if native:
        axes = [c[2:] for c in names if c.startswith("x_") and c != "x_coverage"]
        fields = {k: [k+"_"+a for a in axes] for k in keys}
        for key in keys:
            present = {c for c in names if c.startswith(key+"_") and c != key+"_coverage"}
            if set(fields[key]) != present:
                raise ValueError("WFAdmix score axes must agree for x, p1, p2 and t1")
    else:
        iids = [c for c in names if c.lstrip("#").lower() in ("iid", "id")]
        if len(iids) != 1:
            raise ValueError("Supply WFAdmix scores.tsv or a table with an IID column")
        axes = [c for c in names if c not in iids and c.lstrip("#").lower() != "fid"]
    if len(axes) < (1 if pcs else 2) or not all(axes):
        raise ValueError("Supply at least two named ancestry proportions or one projected PC")
    if pcs and baseline is not None:
        raise ValueError("A baseline only applies to ancestry proportions")
    if not pcs:
        baseline = axes[-1] if baseline is None else baseline
        if baseline not in axes:
            raise ValueError(f"Unknown baseline {baseline}, available sources are {axes}")
    total = None if pcs else 1.
    arrays = {k: np.full((len(ids), len(axes)), np.nan) for k in keys}
    if native:
        _wfadmix(rows, index, home, ped, fields, total, arrays)
    else:
        pairs = _trios(design, index)
        if ped is None:
            ped = pairs
        elif any(set(ped[c]) != set(parents) for c,parents in pairs.items()):
            raise ValueError("Ancestry pedigree disagrees with parents in the cached trio design")
        wanted = set(index)
        wanted.update(p for pair in ped.values() for p in pair if p)
        scores = {}
        for row in rows:
            person = row[iids[0]]
            if person not in wanted:
                continue
            if person in scores:
                raise ValueError(f"Duplicate score IID {person}")
            scores[person] = _vector(row, axes, total)
        for child, i in index.items():
            if scores.get(child) is not None:
                arrays["x"][i] = scores[child]
            if child in ped:
                for key, person in zip(("p1", "p2"), ped[child]):
                    if scores.get(person) is not None:
                        arrays[key][i] = scores[person]
    missing = np.isnan(arrays["x"][:, 0])
    if missing.any():
        raise ValueError(f"Missing child scores for {missing.sum()} GRDR IDs")
    if not pcs:
        keep = [j for j, a in enumerate(axes) if a != baseline]
        arrays = {k: v[:, keep] for k, v in arrays.items()}
        axes = [axes[j] for j in keep]
    return dict(arrays, axes=axes, baseline=baseline, format="wfadmix" if native else "iid")
