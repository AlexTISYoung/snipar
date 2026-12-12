"""Prepare a short, locally reviewed record for each pair of traits.

A site maps column names to public trait codes explicitly. Keep the source
files, restart files, labels and diagnostics inside the study environment.
No disclosure control is implied by a successful check.
"""
import argparse
import json
from pathlib import Path
import re
import tempfile

import numpy as np

from .rdr_rg_meta import FIELDS, _rows, unpack
from .rdr_snp_fit import write_table


def code(s):
    if not isinstance(s, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", s):
        raise ValueError(
            "Use short public study, protocol, marker bin and trait codes starting with a letter or digit"
        )
    return s


def translations(path):
    names = {}
    for row in _rows(path):
        if set(row) != {"local", "trait"} or not row["local"].strip():
            raise ValueError("Use columns local and trait to map local columns to public codes")
        if row["local"] in names or row["trait"] in names.values():
            raise ValueError("Each local and public name must appear once")
        names[row["local"]] = code(row["trait"])
    if len(names) < 2:
        raise ValueError("At least two traits must be named")
    return names


def _pair(row, names, seen):
    a, b = names[row["trait1"]], names[row["trait2"]]
    key = frozenset((a, b))
    if len(key) < 2 or key in seen:
        raise ValueError("Repeated pair or an identical pair of traits")
    seen.add(key)
    return dict(trait1=a, trait2=b)


def _count(x, minimum=0):
    if type(x) is not int or x < minimum:
        raise ValueError("Invalid aggregate count or smaller than the specified minimum")
    return x


def inventory(plan, names, minimum):
    data = json.loads(plan.read_text())
    result, seen = [], set()
    for row in data["trait_pairs"]:
        labels = _pair(row, names, seen)
        n = _count(row["measured"], minimum)
        groups = {k: _count(row["groups"][k]["measured"]) for k in "SDT"}
        pairs = _count(row["measured_pairs"])
        if sum(groups.values()) != n:
            raise ValueError("Measured counts do not add up")
        rho = float(row["marker_planning"]["sib_correlation"])
        if not 0 <= rho < 1:
            raise ValueError("Expected sibling correlation in [0, 1)")
        info = row["marker_planning"]["information_times_effective_markers"]
        bounds = [float(info[k]) for k in ("no_one_parent_phase", "complete_one_parent_phase")]
        if not np.isfinite(bounds).all() or not 0 <= bounds[0] <= bounds[1]:
            raise ValueError("Invalid information bounds in pair inventory")
        result.append(
            dict(
                **labels,
                n=n,
                **groups,
                sibling_pairs=pairs,
                assumed_sibling_correlation=rho,
                information_no_phase=bounds[0],
                information_full_phase=bounds[1],
            )
        )
    if not result:
        raise ValueError("Re-run plan with --trait-pairs")
    return result


def coefficients(fit, names, minimum, liability=False):
    meta = json.loads((fit / "qc.json").read_text())
    if meta.get("format") != "snipar-snp-rg-v1" or "report" in meta:
        raise ValueError("Use an original snp-rg output directory")
    options = {k: meta[k] for k in ("common_roster", "fixed_ibd", "between_only")}
    if any(type(x) is not bool for x in options.values()):
        raise ValueError("Malformed correlation settings")
    bins = sorted(code(k) for k in meta["markers"])
    target = meta["target"]
    if not bins or target not in {
        "ibd_only",
        "snp_sum",
        "marker_only",
        "total",
        "residual_ibd",
        *("snp:" + k for k in bins),
    }:
        raise ValueError("Unknown target or missing marker bins")
    seen, rows = set(), []
    converted = set()
    for row in _rows(fit / "correlations.tsv"):
        labels = _pair(row, names, seen)
        if liability:
            affected = [labels["trait" + k] for k in ("1", "2") if row.get("cases" + k)]
            if affected:
                if row.get("liability_method") not in ("local", "between_family"):
                    raise ValueError("Requested liability moments are unavailable for a binary pair")
                converted.update(affected)
                row = dict(row, **{k: row["liability_" + k] for k in FIELDS[3:]})
        _, covariance, n = unpack(row)
        _count(n, minimum)
        se = np.sqrt(np.diag(covariance))
        if np.linalg.eigvalsh(covariance / se[:, None] / se[None, :]).min() <= 1.0e-10:
            raise ValueError("Singular sampling covariance. Check the pair and increase trace accuracy")
        # Re-serialize as numbers so no input text is passed through.
        rows.append(dict(**labels, n=n, **{k: float(row[k]) for k in FIELDS[3:]}))
    if len(rows) != _count(meta["estimated"], 1):
        raise ValueError("Incomplete correlation result")
    if liability:
        if not converted:
            raise ValueError("Expected at least one converted binary outcome")
        options["liability_traits"] = sorted(converted)
    return dict(format=meta["format"], target=target, markers=bins, estimated=len(rows), **options), rows


def run(args):
    if args.out.exists():
        raise FileExistsError("Choose a new local result directory")
    if args.min_n < 0:
        raise ValueError("Use a nonnegative minimum number of participants")
    report = dict(cohort=code(args.cohort), analysis=code(args.analysis), scope=args.scope)
    names = translations(args.names)
    if args.scope == "inventory":
        if getattr(args, "liability", False):
            raise ValueError("Use --liability with a fitted analysis")
        if not args.plan:
            raise ValueError("Use --plan for an inventory")
        rows = inventory(args.plan, names, args.min_n)
        options = dict(format="snipar-snp-rg-inventory-v1", pairs=len(rows))
        file = "inventory.tsv"
    else:
        if not args.fit:
            raise ValueError("Use --fit for a pilot or genome analysis")
        options, rows = coefficients(args.fit, names, args.min_n, getattr(args, "liability", False))
        file = "correlations.tsv"
    args.out.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent, prefix=".snp-rg-report-") as tmp:
        staged = Path(tmp) / "review"
        staged.mkdir(mode=0o700)
        write_table(staged / file, rows)
        (staged / "qc.json").write_text(
            json.dumps(dict(**options, report=report), allow_nan=False, indent=2) + "\n"
        )
        staged.rename(args.out)
    print(f"Prepared {len(rows)} pairs locally. Check the protocol, labels and counts before release.")


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr snp-rg-report", description=__doc__)
    p.add_argument("--cohort", required=True, help="public study code")
    p.add_argument("--analysis", required=True, help="common protocol and panel code")
    p.add_argument("--scope", choices=("inventory", "pilot", "genome"), required=True)
    p.add_argument("--names", type=Path, required=True, help="TSV of local and trait codes")
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--fit", type=Path, help="snp-rg output directory")
    inputs.add_argument("--plan", type=Path, help="plan --trait-pairs JSON")
    p.add_argument(
        "--liability",
        action="store_true",
        help="Use converted signed moments for binary traits. Give the analysis a distinct code",
    )
    p.add_argument("--min-n", type=int, default=0, help="stop if any pair has fewer participants")
    p.add_argument("--out", type=Path, required=True, help="new local review directory")
    try:
        run(p.parse_args(argv))
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError, np.linalg.LinAlgError) as error:
        p.exit(2, f"Could not prepare pair report. {error}\n")
