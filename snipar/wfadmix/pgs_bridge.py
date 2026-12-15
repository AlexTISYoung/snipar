"""Export one two-source ancestry contrast for the native phased robust PGS fit."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import numpy as np

from .estimate import design_masks, load_scores, read_text


_METADATA = ("family", "child", "parent1", "parent2", "role1", "role2", "y")
_PGS = ("FID", "IID", "FATHER_ID", "MOTHER_ID", "proband", "sibship",
        "paternal", "maternal", "paternal_haplotype", "maternal_haplotype")


def _token(value):
    # The native reader splits on whitespace. Its parental status sentinel is NA.
    return (value and value not in {"NA", "N/A", "."} and '"' not in value
            and value.isprintable() and not any(c.isspace() for c in value))


def _check_columns(path, axis, baseline, covariates):
    if isinstance(path, list):
        fields = list(path[0]) if path else []
    else:
        with read_text(path) as src:
            fields = next(csv.reader(src, delimiter="\t"), [])
    if len(fields) != len(set(fields)) or not set(_METADATA).issubset(fields):
        raise ValueError("Expected unique score columns with family, child, parents, roles and y")
    if not _token(axis) or not _token(baseline) or axis == baseline:
        raise ValueError("Provide distinct axis and baseline labels")
    for prefix in ("x_", "p1_", "p2_", "t1_"):
        labels = {c[len(prefix):] for c in fields if c.startswith(prefix)}
        if labels - {"coverage"} != {axis, baseline}:
            raise ValueError("Native robust PGS export requires exactly two ancestry sources "
                             "in all score vectors. Use fit or grm jointly for K > 2.")
    reserved = set(_METADATA) | set(_PGS) | {"intercept"}
    if (len(covariates) != len(set(covariates)) or
            any(not _token(c) or c not in fields or c in reserved or
                c.startswith(("x_", "p1_", "p2_", "t1_")) for c in covariates)):
        raise ValueError("Specify unique additional numeric covariate columns")
    return fields


def _roles(rows):
    seen = {}
    unknown = np.zeros(len(rows), bool)
    for i, r in enumerate(rows):
        if None in r or None in r.values():
            raise ValueError("Malformed score row")
        if any(not _token(r[k]) for k in ("family", "child")):
            raise ValueError("Invalid family or child ID for native PGS")
        roles = (r["role1"], r["role2"])
        if seen.setdefault(r["family"], roles) != roles:
            raise ValueError("Inconsistent parental roles within a family")
        if roles[0] == roles[1] and roles[0] in ("father", "mother"):
            raise ValueError("Two observed parents with the same role")
        for parent, role in zip((r["parent1"], r["parent2"]), roles):
            if parent and (not _token(parent) or parent == "0"):
                raise ValueError("Invalid observed parent ID for native PGS")
            if role not in ("father", "mother", "unknown", "") or (not parent and role):
                raise ValueError("Invalid parental role or role without a parent")
            if parent and role in ("unknown", ""):
                unknown[i] = True
    return unknown


def export_pgs(scores, axis, baseline, out, covariates=(), phenotype=None):
    """Write inputs for pgs.py --robust and the identical retained score rows."""
    covariates = tuple(covariates)
    fields = _check_columns(scores, axis, baseline, covariates)
    rows, y, family, x, p1, p2, t1, cov = load_scores(scores, [axis], baseline, covariates)
    unknown = _roles(rows)
    tri, duo, only, _ = design_masks(y, family, x, p1, p2, t1, cov)
    parent = np.array([bool(r["parent1"]) for r in rows])
    # Never relabel a parent as unobserved to force entry in the sibling design.
    complete = np.isfinite(y) & np.isfinite(x[:, 0]) & np.isfinite(cov).all(axis=1)
    keep = ~unknown & (tri | duo | (only & ~parent))
    counts = np.bincount(family[keep], minlength=family.max() + 1)
    totals = np.bincount(family[keep], weights=x[keep, 0], minlength=len(counts))
    excluded = dict(missing_outcome_proband_or_covariate=int(sum(~complete)),
                    unknown_parent_role=int(sum(complete & unknown)),
                    family_parent_score_or_transmission_qc=int(sum(
                        complete & ~unknown & parent & ~(tri | duo))),
                    no_complete_sibling=int(sum(complete & ~parent & ~only)))
    if not keep.any():
        raise ValueError(f"No eligible native PGS observations. Exclusions {excluded}")

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = ["scores.pgs.txt", "phenotype.txt", "matched.tsv", "covariates.txt", "audit.json"]
    if any((out / path).exists() for path in paths):
        raise FileExistsError("Choose an output directory without previous PGS exports")
    designs = Counter()
    with (out / "scores.pgs.txt").open("w") as pg, (out / "phenotype.txt").open("w") as ph, \
            (out / "matched.tsv").open("w", newline="") as tsv:
        print(*_PGS, file=pg)
        print("FID IID y", file=ph)
        matched = csv.DictWriter(tsv, fields, delimiter="\t", lineterminator="\n")
        matched.writeheader()
        for i in np.flatnonzero(keep):
            r = rows[i]
            f = family[i]
            sib = totals[f] / counts[f] if counts[f] >= 2 else "NA"
            ids = {"father": "NA", "mother": "NA"}
            full = ids.copy()
            hap = ids.copy()
            if tri[i] or duo[i]:
                ids[r["role1"]] = r["parent1"]
                full[r["role1"]] = p1[i, 0]
            if tri[i]:
                ids[r["role2"]] = r["parent2"]
                full[r["role2"]] = p2[i, 0]
                designs["trio"] += 1
            elif duo[i]:
                # Already a contribution to a diploid fraction. Do not double.
                hap[r["role1"]] = t1[i, 0]
                designs["paternal_duo" if r["role1"] == "father" else "maternal_duo"] += 1
            else:
                designs["siblings"] += 1
            print(r["family"], r["child"], ids["father"], ids["mother"], x[i, 0], sib,
                  full["father"], full["mother"], hap["father"], hap["mother"], file=pg)
            print(r["family"], r["child"], y[i], file=ph)
            matched.writerow(r)
    if covariates:
        with (out / "covariates.txt").open("w") as handle:
            print("FID IID", *covariates, file=handle)
            for i in np.flatnonzero(keep):
                print(rows[i]["family"], rows[i]["child"], *cov[i], file=handle)
    audit = dict(axis=axis, baseline=baseline, units="outcome per 1.0 replacement",
                 covariates=list(covariates), input_children=len(rows),
                 retained_children=int(sum(keep)), retained_families=int(sum(counts > 0)),
                 excluded_children=excluded, design_children=dict(designs))
    if phenotype:
        from .native import describe_outcome
        describe_outcome(audit, phenotype)
    (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    return audit


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pgs.py --transmission pgs-export", description=__doc__)
    from .native import add_outcomes, analysis_inputs
    add_outcomes(parser)
    parser.add_argument("--scores", required=True, help="Two-source score TSV from score")
    parser.add_argument("--axis", required=True, help="Source whose fraction increases")
    parser.add_argument("--baseline", required=True, help="Source replaced by the axis")
    parser.add_argument("--covariates", nargs="+", default=[], help="Extra columns to export")
    parser.add_argument("--out", required=True, help="Directory for individual-level inputs")
    args = parser.parse_args(argv)
    rows, covariates, meta = analysis_inputs(args, args.scores)
    print(json.dumps(export_pgs(rows, args.axis, args.baseline, args.out, covariates, meta), indent=2))


if __name__ == "__main__":
    main()
