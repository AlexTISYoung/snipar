"""Read global ancestry proportions or projected PC scores in GRDR roster order."""

import csv
import gzip
import sqlite3
import warnings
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


def read_groups(path, ids):
    """Encode prespecified labels in analysis order. Never subset the fit."""
    rows = _table(path)
    names = next(rows)
    keys = [s for s in names if s.lstrip("#").lower() in ("id", "iid")]
    labels = [s for s in names if s.lower() == "group"]
    if len(keys) != 1 or len(labels) != 1:
        raise ValueError("--ancestry-groups needs an id or IID column and a group column")
    key, label = keys[0], labels[0]
    index = {child: i for i, child in enumerate(ids)}
    codes = np.full(len(ids), -1, dtype=np.intp)
    levels = {}
    for row in rows:
        i = index.get(row[key].strip())
        if i is None:
            continue
        if codes[i] != -1:
            raise ValueError("Duplicate measured participant in --ancestry-groups")
        value = row[label].strip()
        # Numeric zero is a valid group, including for zero-based clusters.
        if value.lower() not in {"", ".", "na", "n/a", "nan", "null", "-9"}:
            codes[i] = levels.setdefault(value, len(levels))
        else:
            codes[i] = -2
    if np.any(codes < 0):
        raise ValueError("--ancestry-groups needs one label per measured participant. "
                         "Use an explicit Unassigned label where appropriate.")
    if len(levels) < 2:
        raise ValueError("--ancestry-groups needs at least two groups in the measured sample")
    return codes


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


_PGS_IDS = {"FID", "IID", "FATHER_ID", "MOTHER_ID"}
_PGS_SCORES = {"proband", "paternal", "maternal"}
_HAPS = {"paternal_haplotype", "maternal_haplotype"}
_SHARED = {"shared_n", "shared_total", "shared_mass", "shared_metric"}


def _pgs_columns(names, path):
    columns = set(names)
    if not (_PGS_IDS | _PGS_SCORES | {"sibship"}) <= columns:
        raise ValueError(f"{path}: supply one pgs.py --robust file per PC, without mixing table formats")
    if columns & _HAPS and not _HAPS <= columns:
        raise ValueError(f"{path}: supply both transmitted-haplotype columns or neither")
    shared = {name for name in names if name.startswith("shared_")}
    phased = _HAPS <= columns
    required = _PGS_SCORES | (_HAPS if phased else set())
    expected = _SHARED | {"shared_"+name for name in required}
    if shared and (not expected <= shared or
                   (not phased and any("shared_"+side in shared for side in _HAPS))):
        raise ValueError(f"{path}: incomplete shared-marker columns. Regenerate with pgs.py --robust")
    return bool(shared), phased


def _coverage(row, stats, axis):
    try:
        used, total = int(row["shared_n"]), int(row["shared_total"])
        mass = float(row["shared_mass"])
    except ValueError:
        raise ValueError(f"{axis}: invalid shared marker counts or mass") from None
    metric = row["shared_metric"]
    if (not 0 <= used <= total or total < 1 or not 0 <= mass <= 1 + 1e-12
            or metric not in ("weight", "loading")
            or stats.setdefault("total_markers", total) != total
            or stats.setdefault("metric", metric) != metric):
        raise ValueError(f"{axis}: invalid or inconsistent shared-marker coverage")
    stats["min_markers"] = min(stats.get("min_markers", total), used)
    stats["min_fraction"] = min(stats.get("min_fraction", 1.), used / total)
    stats["min_mass"] = min(stats.get("min_mass", 1.), mass)
    return used, mass


def _value(row, key):
    raw = row[key]
    if raw in ("", ".", "NA", "N/A", "nan"):
        return np.nan
    try:
        value = float(raw)
    except ValueError:
        raise ValueError(f"Invalid {key} score for {row['IID']}") from None
    if not np.isfinite(value):
        raise ValueError(f"Nonfinite {key} score for {row['IID']}")
    return value


def _pgs_scores(paths, index, home, ped, design, threshold):
    """Align native family scores one axis at a time, preserving the GRDR sample."""
    axes = [Path(p).name.removesuffix(".gz").removesuffix(".bgz").removesuffix(".pgs.txt")
            for p in paths]
    if not all(axes) or len(set(axes)) != len(axes):
        raise ValueError("Use a distinct nonempty file prefix for each PC axis")
    arrays = {k: np.full((len(index), len(paths)), np.nan) for k in ("x", "p1", "p2", "t1")}
    trios = _trios(design, index)
    explicit_threshold = threshold is not None
    threshold = .98 if threshold is None else threshold
    if not 0 < threshold <= 1:
        raise ValueError("--min-pc-coverage must be in (0, 1]")
    coverage, families = {}, {}
    for j, (path, axis) in enumerate(zip(paths, axes)):
        rows = _table(path)
        shared, phased = _pgs_columns(next(rows), path)
        if explicit_threshold and not shared:
            raise ValueError(f"{axis}: --min-pc-coverage requires verified shared markers. "
                             "Regenerate this file with pgs.py --robust")
        prefix = "shared_" if shared else ""
        stats = coverage[axis] = dict(verified=shared, threshold=threshold if shared else None)
        seen = np.zeros(len(index), dtype=bool)
        by_family = {}
        for row in rows:
            child = row["IID"]
            if child not in index:
                continue
            i = index[child]
            if seen[i]:
                raise ValueError(f"{axis}: duplicate PGS IID {child}")
            seen[i] = True
            parents = _parents(row, child, "FATHER_ID", "MOTHER_ID")
            # Parent IDs outside the genotyped roster are masked in .pgs.txt.
            # Different sibships can therefore share both FID and missing parents.
            label = (row["FID"], parents)
            if not row["FID"] or families.setdefault(home[i], label) != label:
                raise ValueError(f"{axis}: inconsistent PGS family or parent IDs for {child}")
            if ped is not None and any(p and p != ped[child][k] for k, p in enumerate(parents)):
                raise ValueError(f"{axis}: PGS parent disagrees with supplied pedigree for {child}")
            # GRDR stores maternal ID first in the complete-trio cache.
            if child in trios and parents[::-1] != trios[child]:
                raise ValueError(f"{axis}: PGS parents disagree with cached trio for {child}")
            if shared:
                covered = _coverage(row, stats, axis)
                if by_family.setdefault(home[i], covered) != covered:
                    raise ValueError(f"{axis}: inconsistent shared-marker coverage within a sibship")

            # Put the one observed parent first regardless of parental sex.
            # For a trio only the two diploid scores are needed. Never downgrade
            # a failed trio to a duo by using a single haplotype column.
            arrays["x"][i, j] = _value(row, prefix+"proband")
            for k, side in enumerate(("paternal", "maternal")):
                parent = _value(row, prefix+side)
                if not parents[k]:
                    if np.isfinite(parent):
                        raise ValueError(f"{axis}: {side} score without a parent ID for {child}")
                    continue
                key = "p2" if k and parents[0] else "p1"
                arrays[key][i, j] = parent
                if phased and not parents[1-k] and np.isfinite(parent):
                    arrays["t1"][i, j] = _value(row, prefix+side+"_haplotype")
        if not seen.all():
            raise ValueError(f"{axis}: missing {(~seen).sum()} GRDR child IDs in robust PGS file")
        if shared and min(stats["min_fraction"], stats["min_mass"]) + 1e-12 < threshold:
            raise ValueError(
                f"{axis}: shared marker coverage below --min-pc-coverage {threshold:g} "
                f"(minimum count fraction {stats['min_fraction']:.5g}, "
                f"minimum {stats['metric']} mass {stats['min_mass']:.5g}). "
                "Check marker matching or use --keep to define a common measured roster.")
        if not np.isfinite(arrays["x"][:, j]).all():
            raise ValueError(f"{axis}: missing proband scores for GRDR children")
    result = dict(arrays, axes=axes, baseline=None, format="pgs", pc_coverage=coverage)
    legacy = [axis for axis, stats in coverage.items() if not stats["verified"]]
    if legacy:
        result["warning"] = ("Legacy robust PGS files lack shared-marker metadata for "
                             + ", ".join(legacy) + ". Coverage cannot be verified for these axes. "
                             "Regenerate with pgs.py --robust before interpreting the PC adjustment.")
        warnings.warn(result["warning"], UserWarning, stacklevel=3)
    return result


def read_scores(path, ids, home, baseline=None, pedigree=None, pcs=False, *, design=None,
                min_pc_coverage=None):
    """Align a score table to unique child IDs and their GRDR nuclear families.

    For projected PCs, pass a list of robust .pgs.txt files, one per axis.
    Shared scores use identical marker sets for relatives in each family.
    Read legacy files with a warning when the marker mask cannot be checked.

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
    paths = list(path) if isinstance(path, (list, tuple)) else [path]
    if not paths:
        raise ValueError("Supply at least one score file")
    if pcs and baseline is not None:
        raise ValueError("A baseline only applies to ancestry proportions")
    rows = _table(paths[0])
    names = next(rows)
    if (len(paths) > 1 or _PGS_IDS <= set(names) or
            "proband" in names or "shared_proband" in names):
        if not pcs:
            raise ValueError("Use --pc-scores for robust PGS files")
        rows.close()
        return _pgs_scores(paths, index, home, ped, design, min_pc_coverage)
    if min_pc_coverage is not None:
        raise ValueError("--min-pc-coverage applies only to robust PGS files")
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
