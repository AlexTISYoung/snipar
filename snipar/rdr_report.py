"""Check a cohort's matched GRDR fits and write one local aggregate summary.

Only fields specified here are serialized. This is not a disclosure-control
procedure. Keep the proposed summary local until the site reviews it.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np

SCHEMA = "snipar-grdr-aggregate-v1"


def _num(x, positive=False):
    value = float(x)
    if not math.isfinite(value) or (positive and value <= 0):
        raise ValueError("Invalid scalar in fitted results")
    return value


def _match(x, y, what):
    if not math.isclose(_num(x), _num(y), abs_tol=2e-7, rel_tol=2e-7):
        raise ValueError(f"Different {what}. Use the same cutoff, roster, outcome and covariates")


def _count(x):
    if type(x) is not int or x < 0:
        raise ValueError("Invalid aggregate count")
    return x


def _rows(file, key):
    with file.open() as f:
        data = {}
        for row in csv.DictReader(f, delimiter="\t"):
            name = row[key]
            if name in data:
                raise ValueError(f"Duplicate {key} in results")
            data[name] = row
    return data


def _fit(prefix):
    return json.loads(Path(str(prefix) + ".qc.json").read_text())


def _inventory(row):
    groups = {
        c: {
            k: _count(row["groups"][c][k])
            for k in ("families", "measured", "measured_sibships", "pairs", "contrasts")
        }
        for c in "SDT"
    }
    if sum(r["measured"] for r in groups.values()) != _count(row["measured"]):
        raise ValueError("Inconsistent measured counts in plan")
    if sum(r["pairs"] for r in groups.values()) != _count(row["measured_pairs"]):
        raise ValueError("Inconsistent sibling pair counts in plan")
    return dict(groups=groups, measured=row["measured"], measured_pairs=row["measured_pairs"])


def _ibd(prefix, trait, replay=None):
    qc = _fit(prefix)
    if replay is not None:
        link = json.loads(replay.read_text())
        digest = hashlib.sha256(Path(str(prefix)+".qc.json").read_bytes()).hexdigest()
        if link["source_sha256"] != digest:
            raise ValueError("Sharing results were recovered from a different IBD fit")
        if link.get("analysis") == "sibling_differences":
            # An explicit quantitative reanalysis can use a seventh equation.
            # Preserve the source estimate under equality and recheck the extra
            # slope, the original six and the paired change before release.
            from .rdr_power.sharing import MEASURED_MODEL, from_qc

            replay_fit = link["sharing_test"]
            if replay_fit.get("model") != MEASURED_MODEL:
                raise ValueError("Expected the measured-sibling comparison")
            new = from_qc(dict(qc, sharing_test=replay_fit))
            old = qc.get("sharing_test", {})
            if old.get("model") == MEASURED_MODEL:
                existing = from_qc(qc)
                for k in ("within_h2", "between_h2", "difference", "working_se", "measured_siblings_h2"):
                    if not math.isclose(new[k], existing[k], abs_tol=2e-8, rel_tol=2e-6):
                        raise ValueError("Replayed sharing comparison disagrees with the saved comparison")
            elif old.get("model") == "sibship" and old.get("available"):
                for k, original in (("within_h2", "within_h2"), ("within_se", "within_se"),
                                    ("original_difference", "difference"), ("original_working_se", "working_se")):
                    if not math.isclose(new[k], old[original], abs_tol=2e-8, rel_tol=2e-6):
                        raise ValueError("Extended comparison disagrees with the original sharing test")
        elif link.get("analysis") == "original_comparison":
            from .rdr_power.sharing import original_comparison

            if link["sharing_test"] != original_comparison(qc):
                raise ValueError("Replayed sharing comparison disagrees with the saved components")
        elif "sharing_test" in qc and qc["sharing_test"] != link["sharing_test"]:
            raise ValueError("Two different sharing summaries supplied for one fit")
        qc["sharing_test"] = link["sharing_test"]
    if qc["trait"] != trait:
        raise ValueError("IBD trait does not match the requested trait")
    if qc["interval_method"] != "working":
        raise ValueError("The cohort summary requires the working IBD interval")
    data = _rows(Path(str(prefix) + ".estimates.tsv"), "method")
    if "joint12" not in data:
        raise ValueError("Expected joint12 in the IBD results")
    estimates = {}
    vp = _num(qc["reference_variance"], True)
    for method in ("joint12", "existing", "joint", "sibling", "rdr"):
        if method not in data:
            continue
        r = data[method]
        h, se = _num(r["h2"]), _num(r["working_se"], True)
        _match(h * vp, r["additive_variance"], "phenotype denominator")
        _match(se, r["interval_se"], "interval SE")
        if r["interval_method"] != "working":
            raise ValueError("Expected working intervals throughout the IBD results")
        estimates[method] = dict(h2=h, working_se=se)
    groups = qc["measured_by_typed_parents"]
    if not isinstance(groups, dict):
        raise ValueError("Parent counts unavailable. Rebuild the IBD design with the current roster")
    counts = {c: _count(groups.get(str(i), {}).get("offspring", 0)) for i, c in enumerate("SDT")}
    if sum(counts.values()) != _count(qc["people"]):
        raise ValueError("Inconsistent genotyped-parent counts in IBD results")
    out = dict(
        measured=qc["people"],
        measured_pairs=_count(qc["sibling_pairs"]),
        measured_by_parents=counts,
        phenotype_variance=vp,
        estimates=estimates,
    )
    # Exclude local identifiers, paths, score labels, weights and working trace matrices.
    if qc.get("sharing_test", {}).get("weights") or ("sharing_test" not in qc and
            "trace_gram" in qc.get("working_component_diagnostics",{}).get("ibd_working_weights",{})):
        from .rdr_power.sharing import from_qc, reviewed
        out["sharing"] = reviewed(from_qc(qc))
    if "existing" in estimates:
        out["precision_ratio"] = (
            estimates["existing"]["working_se"] / estimates["joint12"]["working_se"]
        ) ** 2
    info = qc.get("working_information", {})
    if info.get("available"):
        out["shared_pilot_ratio"] = _num(info["relative_information"], True)
        item = info.get("groups", {}).get("one_parent_between", {})
        if "increment_over_existing" in item:
            out["one_parent_increment_over_existing"] = _num(item["increment_over_existing"])
    return qc, out


def _marker(prefix, trait, ibd, covariates, weighting):
    qc = _fit(prefix)
    if qc["trait"] != trait or qc["covariates"] != covariates:
        raise ValueError("Different trait or covariates in marker fit")
    rows = [r for r in qc["fits"] if r["replicate"] == "full"]
    if len(rows) != 1:
        raise ValueError("Expected one full marker fit")
    fit = rows[0]
    if (
        _count(qc["complete_n"]) != ibd["measured"]
        or _count(fit["n"]) != ibd["measured"]
        or _count(fit["sibling_pairs"]) != ibd["measured_pairs"]
    ):
        raise ValueError("Different sample sizes in marker and IBD fits")
    _match(fit["vp"], ibd["phenotype_variance"], "phenotype denominator")
    anchor = fit.get("native_ibd_grdr") or {}
    if anchor.get("label") != "joint12-native":
        raise ValueError("Use --ibd-anchor joint12-native to match the IBD fit")
    _match(anchor["h2"], ibd["estimates"]["joint12"]["h2"], "IBD estimate")
    _match(anchor["se"], ibd["estimates"]["joint12"]["working_se"], "IBD working SE")
    fc = fit.get("fitted_component_se")
    if not fc or fc.get("fit") not in ("phenotype", "scores"):
        raise ValueError("Use the default fitted genomic SEs for the matched marker fit")
    fitting = fc["fit"]
    point = "h2"
    if weighting == "fitted":
        fc = fc.get("reweighting") or {}
        if not fc.get("rows"):
            raise ValueError(
                "No fitted weights available. Use the standard summary for just-identified fits"
            )
        point = "weighted_h2"
        z = _rows(Path(str(prefix) + ".fitted_weights.tsv"), "parameter")
        r = _rows(Path(str(prefix) + ".weighted_covariance.tsv"), "parameter")
    else:
        z = _rows(Path(str(prefix) + ".fitted_components.tsv"), "parameter")
        r = _rows(Path(str(prefix) + ".fitted_covariance.tsv"), "parameter")
    labels = [k for k in ("rare_snp", "common_snp") if k in z] or ["snp_sum"]
    labels.extend(["residual_ibd", "total"])
    keep = {row["parameter"]: row for row in fc["rows"]}
    if not all(k in keep and k in z and k in r for k in labels):
        raise ValueError("Incomplete joint marker estimates or covariance")
    p = [fc["parameters"].index(k) for k in labels]
    v = np.array([[_num(r[i][j]) for j in labels] for i in labels])
    stored = np.asarray(fc["covariance"], dtype=float)[np.ix_(p, p)]
    if not (np.allclose(v, v.T, atol=1e-10, rtol=1e-7) and np.allclose(v, stored, atol=1e-10, rtol=1e-7)):
        raise ValueError("Marker covariance disagrees with QC or is asymmetric")
    if np.linalg.eigvalsh(v).min() < -1e-7 * max(1e-8, np.abs(v).max()):
        raise ValueError("Indefinite marker covariance. Increase the number of trace probes")
    est = {}
    for i, k in enumerate(labels):
        h = _num(z[k][point])
        se = _num(z[k]["fitted_se"], True)
        _match(h, keep[k][point], "marker estimate")
        _match(se, keep[k]["fitted_se"], "marker SE")
        _match(se, math.sqrt(v[i, i]), "covariance diagonal")
        est[k] = dict(h2=h, fitted_se=se, trace_mcse=_num(z[k]["trace_mcse"]))
    _match(sum(est[k]["h2"] for k in labels[:-1]), est["total"]["h2"], "total")
    if not np.allclose(v[:-1].sum(axis=0), v[-1], atol=1e-8, rtol=1e-6):
        raise ValueError("Covariance of total is inconsistent with the components")
    return dict(
        parameters=labels,
        estimates=est,
        sampling_covariance=v.tolist(),
        covariance_fit=fitting,
        score_weights=weighting,
        between_only=bool(qc["between_only"]),
        variance_covariates=len(qc.get("variance_covariates") or []),
        distance_covariates=len(qc.get("distance_covariates") or []),
    )


def _binary_summary(args, qc, out):
    """Opt in to a second, labelled scale. Do not disclose counts or fitted risks."""
    info = qc.get("liability")
    if not info:
        raise ValueError("No liability fit was available for the requested IBD trait")
    source = info["prevalence_source"]
    if source not in {"sample", "supplied"}:
        raise ValueError("Unknown prevalence source")
    observed = out["ibd"]["estimates"]["joint12"]
    r = _rows(Path(str(args.ibd) + ".estimates.tsv"), "method")["joint12"]
    d = _num(r["liability_response"], True)
    _match(d * _num(r["liability_h2"]), observed["h2"], "liability coefficient")
    method = r["liability_se_method"]
    if method not in {"empirical_sibship", "working"}:
        raise ValueError("Unknown liability standard error method")
    e = _num(r["liability_se"], True)
    _match(
        d * e, r["empirical_sibship_se" if method == "empirical_sibship" else "working_se"], "liability SE"
    )
    _match(info["population_prevalence"], r["population_prevalence"], "population prevalence")
    result = dict(prevalence_source=source, joint12=dict(h2=_num(r["liability_h2"]), se=e, method=method))
    if qc.get("sharing_test",{}).get("liability"):
        from .rdr_power.sharing import from_qc, reviewed
        result["sharing"] = reviewed(from_qc(qc)["liability"])
    if source == "supplied":
        result["population_prevalence"] = _num(info["population_prevalence"], True)
    if args.markers:
        if args.marker_weights != "standard":
            raise ValueError("Use standard marker weights for the liability summary")
        (fit,) = [r for r in _fit(args.markers)["fits"] if r["replicate"] == "full"]
        marker = fit["liability"]
        for k in ("population_prevalence", "sample_fraction", "between_derivative"):
            _match(info[k], marker[k], k)
        if any(info[k] != marker[k] for k in ("model", "prevalence_source", "cases", "controls")):
            raise ValueError("The two analyses used different outcome or prevalence definitions")
        details = fit["fitted_component_se"]
        labels = out["markers"]["parameters"]
        idx = [details["parameters"].index(k) for k in labels]
        cov = np.asarray(details["liability_covariance"])[np.ix_(idx, idx)]
        values = {r["parameter"]: r for r in details["rows"]}
        tab = _rows(Path(str(args.markers) + ".fitted_components.tsv"), "parameter")
        v = _rows(Path(str(args.markers) + ".fitted_liability_covariance.tsv"), "parameter")
        if (
            not np.allclose(cov, [[_num(v[i][j]) for j in labels] for i in labels])
            or not np.allclose(cov, cov.T)
            or not np.allclose(cov[:-1].sum(0), cov[-1])
            or np.linalg.eigvalsh(cov).min() < -1.0e-7 * max(1.0e-8, np.abs(cov).max())
        ):
            raise ValueError("Inconsistent fitted liability sampling covariance")
        estimates = {}
        for i, k in enumerate(labels):
            h, se = _num(tab[k]["liability_h2"]), _num(tab[k]["liability_se"], True)
            _match(h, values[k]["liability_h2"], "marker liability estimate")
            _match(se, values[k]["liability_se"], "marker liability standard error")
            _match(se**2, cov[i, i], "marker liability variance")
            estimates[k] = dict(h2=h, fitted_se=se)
        _match(sum(estimates[k]["h2"] for k in labels[:-1]), estimates["total"]["h2"], "liability total")
        result["markers"] = dict(parameters=labels, estimates=estimates, sampling_covariance=cov.tolist())
    return result


def summarize(args):
    for name in (args.cohort, args.analysis):
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", name):
            raise ValueError("Use short nonidentifying cohort and analysis codes")
    if args.marker_weights == "fitted" and not args.markers:
        raise ValueError("--marker-weights fitted needs a matched marker fit")
    if (args.scope == "inventory") != (args.ibd is None) or (args.markers and not args.ibd):
        raise ValueError("Use only --plan for inventory, and include --ibd for a pilot or genome-wide fit")
    p = json.loads(args.plan.read_text())
    if args.trait not in p["traits"]:
        raise ValueError("Requested trait is missing from plan")
    row = p["traits"][args.trait]
    out = dict(
        schema=SCHEMA,
        cohort=args.cohort,
        analysis=args.analysis,
        scope=args.scope,
        inventory=_inventory(row),
        origin_support_checked=bool(p["origin_support_checked"]),
    )
    if out["origin_support_checked"]:
        out["after_origin_policy"] = _inventory(row["after_origin_policy"])
        if row.get("one_parent_map_coverage") is not None:
            out["one_parent_map_coverage"] = _num(row["one_parent_map_coverage"])
    replay = getattr(args, "sharing", None)
    if replay and not args.ibd:
        raise ValueError("Use --sharing with its original --ibd fit")
    if args.ibd:
        qc, ibd = _ibd(args.ibd, args.trait, replay)
        target = out.get("after_origin_policy", out["inventory"])
        if (
            ibd["measured"] != target["measured"]
            or ibd["measured_pairs"] != target["measured_pairs"]
            or any(ibd["measured_by_parents"][c] != target["groups"][c]["measured"] for c in "SDT")
        ):
            raise ValueError("Different family rosters. Re-run plan with the analysis mask and origins")
        out["ibd"] = ibd
        if args.markers:
            computation = qc.get("working_component_diagnostics", {})
            method = computation.get("pair_evaluation", {}).get("contrast_solver", {}).get("used")
            if method == "controlled_lanczos":
                raise ValueError(
                    "The marker fit uses the exact IBD operator. Repeat joint12 with "
                    "--contrast-solver exact on the same roster for a matched report."
                )
            out["markers"] = _marker(args.markers, args.trait, ibd, qc["covariates"], args.marker_weights)
    if getattr(args, "include_liability", False):
        if not args.ibd:
            raise ValueError("Use --include-liability with a fitted analysis")
        out["liability"] = _binary_summary(args, qc, out)
    return out


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr report", description=__doc__)
    p.add_argument("--cohort", required=True, help="Nonidentifying study code")
    p.add_argument("--analysis", required=True, help="Study-wide outcome and protocol code")
    p.add_argument("--pheno", "--phen", "--trait", dest="trait", required=True, help="Local trait column used in plan and fits")
    p.add_argument("--scope", choices=("inventory", "pilot", "genome"), required=True)
    p.add_argument("--plan", type=Path, required=True, help="JSON from snipar-rdr plan")
    p.add_argument("--ibd", type=Path, help="Prefix of joint12 output")
    p.add_argument("--sharing",type=Path,help="Local .sharing.json replay of this --ibd fit, including an optional measured-sibling comparison")
    p.add_argument("--markers", type=Path, help="Prefix of matched exact snp-fit output")
    p.add_argument(
        "--marker-weights",
        choices=("standard", "fitted"),
        default="standard",
        help="Use fitted_weights.tsv only when fitted weights are requested",
    )
    p.add_argument(
        "--include-liability",
        action="store_true",
        help="Add the converted joint12 and matched marker estimates, SEs and supplied K",
    )
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args(argv)
    try:
        result = summarize(args)
        data = json.dumps(result, indent=2, allow_nan=False)
        args.out.parent.mkdir(exist_ok=True, parents=True)
        with args.out.open("x") as f:
            f.write(data + "\n")
        print(f"Local {args.scope} summary ready for review. Check site disclosure rules before sharing.")
    except (OSError, ValueError, KeyError, TypeError, IndexError, ArithmeticError) as exc:
        p.exit(2, f"Could not prepare aggregate report. {exc}\n")
