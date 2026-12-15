"""Private CDR v9 QC for unique people with verified genotyped first-degree relatives."""
import argparse
from collections import Counter
import csv
import gzip
import json
import os
from pathlib import Path

GROUPS = ("AFR", "AMR", "EAS", "EUR", "MID", "SAS", "OTH", "UNASSIGNED", "MISSING")
EMPTY = {"", "NA", "N/A", ".", "-", "-9", "0", "NAN", "NONE", "NULL", "UNKNOWN", "UNASSIGNED"}


def _open(path):
    return (gzip.open if str(path).endswith((".gz", ".bgz")) else open)(path, "rt")


def _rows(path, *schemas):
    with _open(path) as stream:
        data = csv.DictReader(stream, delimiter="\t")
        fields = data.fieldnames or []
        schema = next((s for s in schemas if set(s) <= set(fields)), None)
        if not schema or len(fields) != len(set(fields)):
            raise ValueError("Missing or duplicate TSV columns. Check the selected input schema.")
        for r in data:
            if None in r or None in r.values():
                raise ValueError("Malformed TSV row")
            yield tuple(r[key].strip() for key in schema)


def _roster(families, genotyped):
    roster = None
    if families:
        roster = set()
        for child, a, b in _rows(families, ("child", "parent1", "parent2")):
            if child.upper() in EMPTY:
                raise ValueError("Missing observed child in family roster")
            roster.update(s for s in (child, a, b) if s.upper() not in EMPTY)
    if genotyped:
        with _open(genotyped) as f:
            ids = {s.strip() for s in f if s.strip().upper() not in EMPTY}
        roster = ids if roster is None else roster & ids
    return roster


def _edges(path, roster):
    edges, qc = {}, Counter()
    for a, b, rel in _rows(path, ("ID1", "ID2", "InfType"), ("i.s", "j.s", "king")):
        if rel not in ("PO", "FS"):
            qc["ignored_other_relationship_rows"] += 1
            continue
        if a.upper() in EMPTY or b.upper() in EMPTY or a == b:
            raise ValueError("Invalid or self endpoint on a confirmed first-degree edge")
        if roster is not None and not {a, b} <= roster:
            qc["outside_roster_rows"] += 1
            continue
        key = tuple(sorted((a, b)))
        if key in edges:
            if edges[key] != rel:
                raise ValueError("Conflicting PO and FS classifications for the same pair")
            qc["repeated_pair_rows"] += 1
        edges[key] = rel
    if not edges:
        raise ValueError("No verified PO or FS edges after roster restriction")
    return edges, dict(qc)


def _labels(ancestry, label, people):
    labels = {}
    if label == "research_id":
        raise ValueError("Select an ancestry group field")
    for person, code in _rows(ancestry, ("research_id", label)):
        if person not in people:
            continue
        if person in labels:
            raise ValueError("Duplicate ancestry records for an included person")
        code = code.upper()
        if code in EMPTY:
            code = "UNASSIGNED"
        elif code == "OTHER":
            code = "OTH"
        elif code not in GROUPS[:7]:
            raise ValueError("Unsupported ancestry code. Check the label field and v9 definitions.")
        labels[person] = code
    return {i: labels.get(i, "MISSING") for i in people}


def _distribution(counts, keys):
    n = sum(counts.values())
    return {k: {"count": counts[k], "proportion": counts[k]/n if n else None} for k in keys}


def summarize(pairs, ancestry, label="ancestry_pred_other", families=None, genotyped=None):
    roster = _roster(families, genotyped)
    edges, qc = _edges(pairs, roster)
    people = {i for edge in edges for i in edge}
    labels = _labels(ancestry, label, people)
    kinds = ("same_group", "different_group", "includes_oth", "missing_or_unassigned")
    counts = {s: Counter() for s in ("all", "PO", "FS")}
    for (a, b), relation in edges.items():
        codes = {labels[a], labels[b]}
        if codes & {"MISSING", "UNASSIGNED"}:
            tag = "missing_or_unassigned"
        elif "OTH" in codes:
            tag = "includes_oth"
        else:
            tag = "same_group" if len(codes) == 1 else "different_group"
        for key in ("all", relation):
            counts[key][tag] += 1
    by_relation = {s: dict(unique_pairs=sum(c.values()), composition=_distribution(c, kinds))
                   for s, c in counts.items()}
    return dict(private_workspace_only=True, label_column=label,
                restricted_to_family_roster=bool(families), restricted_to_genotyped_list=bool(genotyped),
                unique_people=len(people), groups=_distribution(Counter(labels.values()), GROUPS),
                unique_pairs=len(edges), pairs=by_relation, qc=qc)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pairs", required=True, type=Path, help="Verified KING PO/FS pairs")
    p.add_argument("--ancestry", required=True, type=Path, help="CDR v9 ancestry_preds.tsv")
    p.add_argument("--label", default="ancestry_pred_other")
    p.add_argument("--families", type=Path, help="Optional WFAdmix families.tsv endpoint restriction")
    p.add_argument("--genotyped", type=Path, help="Optional headerless one-ID-per-line endpoint restriction")
    p.add_argument("--out", required=True, type=Path, help="New private aggregate JSON")
    args = vars(p.parse_args(argv))
    out = args.pop("out")
    report = summarize(**args)
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with os.fdopen(os.open(out, os.O_CREAT | os.O_WRONLY | os.O_EXCL, 0o600), "w") as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
