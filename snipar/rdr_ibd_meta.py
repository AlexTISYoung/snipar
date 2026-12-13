"""Meta-analysis of IBD heritability from independent cohorts.

Pool each site's pooled GRDR result once under equality. Separately retain
within-sibship estimates, between-family estimates and their paired contrasts.
No ID matching, cross-cohort relatedness, or automatic harmonization is done.
"""

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from .rdr_report import SCHEMA


CI = 1.959963984540054
SOURCES = ("common", "within", "between")
CODE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")


def _numeric(x, *, positive=False):
    x = float(x)
    if not math.isfinite(x) or (positive and x <= 0):
        raise ValueError("Expected finite estimates, positive SEs and finite sampling covariances")
    return x


def _missing(x):
    return x is None or x in ("", ".", "NA")


def _pair(row, name):
    h = row.get(name + "_h2")
    se = row.get(name + "_se")
    if _missing(h) and _missing(se):
        return None
    if _missing(h) or _missing(se):
        raise ValueError(f"Supply both {name}_h2 and {name}_se")
    return _numeric(h), _numeric(se, positive=True)


def _cohort(row):
    """One record per independent study. Keep signed estimates unrestricted."""
    result = {k: v for k in SOURCES if (v := _pair(row, k)) is not None}
    if not result:
        raise ValueError("No informative IBD results in this row")
    paired = "within" in result and "between" in result
    cov, null = row.get("sampling_covariance"), row.get("null_se")
    if not paired:
        if not (_missing(cov) and _missing(null)):
            raise ValueError("An unpaired cohort cannot supply paired statistics")
        if "common" not in result:
            result["common"] = next(iter(result.values()))
        return result
    if _missing(cov):
        raise ValueError("Provide sampling_covariance when both estimates use a cohort")
    w, sw = result["within"]
    b, sb = result["between"]
    cov = _numeric(cov)
    if abs(cov) >= sw * sb:
        raise ValueError("The within/between sampling covariance must be positive definite")
    variance = sw**2 + sb**2 - 2 * cov
    se = math.sqrt(variance)
    result["sampling_covariance"] = cov
    result["paired_difference"] = (w - b, se)
    result["null_se"] = se if _missing(null) else _numeric(null, positive=True)
    if "common" not in result:
        # When a study has no richer pooled fit, use a single constrained GLS estimate.
        alpha = (sb**2 - cov) / variance
        result["common"] = (alpha * w + (1 - alpha) * b, math.sqrt(((sw * sb) ** 2 - cov**2) / variance))
    return result


def _summary(point, se, null_se=None):
    null_se = se if null_se is None else null_se
    z = point / null_se
    return dict(
        estimate=point,
        se=se,
        lower_95=point - CI * se,
        upper_95=point + CI * se,
        null_se=null_se,
        z=z,
        p_two_sided=math.erfc(abs(z) / math.sqrt(2)),
    )


def _pool(studies, label):
    names = [k for k, r in studies.items() if label in r]
    if not names:
        return None
    y, s = np.asarray([studies[k][label] for k in names]).T
    # For the matched comparison the nuisance cohort mean cancels even if
    # differencing two separate meta-analyses would change the cohort mixture.
    s0 = np.array([studies[k]["null_se"] for k in names]) if label == "paired_difference" else s
    p = 1 / (s0 * s0)
    w = p / p.sum()
    mean = float(w @ y)
    se = float(np.linalg.norm(w * s))
    # The homogeneity null can have a common nonzero difference. Estimate
    # its nuisance mean and dispersion with the unrestricted variances.
    p_q = 1 / (s * s)
    mean_q = float(p_q @ y / p_q.sum())
    q = float(p_q @ (y - mean_q) ** 2)
    df = len(names) - 1
    return dict(
        analysis_type=label,
        studies=len(names),
        **_summary(mean, se, float(1 / np.sqrt(p.sum()))),
        q=q,
        q_center=mean_q,
        q_df=df,
        q_p=float(chi2.sf(q, df)) if df else None,
        weights=dict(zip(names, w.tolist())),
    )


def combine(records):
    """Combine aggregate statistics with one independent contribution per cohort."""
    if not records:
        raise ValueError("No reviewed results to pool")
    studies = {}
    seen = set()
    for row in records:
        name = row["cohort"]
        if not isinstance(name, str) or not CODE.fullmatch(name) or name.casefold() in seen:
            raise ValueError(f"Invalid or duplicate cohort {name}. Resolve overlap before pooling")
        seen.add(name.casefold())
        studies[name] = _cohort(row)
    rows = {}
    for label in (*SOURCES, "paired_difference"):
        value = _pool(studies, label)
        if value is not None:
            rows[label] = value
    result = dict(estimates=rows)
    if "within" in rows and "between" in rows:
        w, b = rows["within"], rows["between"]
        shared = w["weights"].keys() & b["weights"].keys()
        result["marginal_sampling_covariance"] = sum(
            w["weights"][k] * b["weights"][k] * studies[k]["sampling_covariance"] for k in sorted(shared)
        )
        result["overlapping_estimate_cohorts"] = len(shared)
    if "paired_difference" in rows:
        a = rows["paired_difference"]["weights"]
        # Report the two sides on exactly the same cohort mixture.
        matched = {}
        for label in ("within", "between"):
            matched[label + "_h2"] = sum(v * studies[k][label][0] for k, v in a.items())
            matched[label + "_se"] = math.sqrt(sum((v * studies[k][label][1]) ** 2 for k, v in a.items()))
        matched["sampling_covariance"] = sum(
            v * v * studies[k]["sampling_covariance"] for k, v in a.items()
        )
        result["matched"] = matched
    return result


def _table(path, required):
    with path.open(encoding="utf-8-sig", newline="") as f:
        data = csv.DictReader(f, delimiter="\t")
        if (
            not data.fieldnames
            or not set(required).issubset(data.fieldnames)
            or len(set(data.fieldnames)) != len(data.fieldnames)
        ):
            raise ValueError(f"Expected unique headers including {', '.join(required)} in {path}")
        for row in data:
            if None in row or None in row.values():
                raise ValueError(f"Unexpected columns on line {data.line_num} of {path}")
            yield row


def _site(path, cohort, scale):
    data = json.loads(path.read_text())
    if data.get("schema") != SCHEMA or data.get("cohort") != cohort or data.get("scope") != "genome":
        raise ValueError("Expected a matching, genome-wide snipar-rdr report for each cohort")
    if scale == "liability":
        if "liability" not in data:
            raise ValueError(f"{cohort} has no reviewed liability-scale result")
        block = data["liability"]
        common = block["joint12"]
        se = common["se"]
    else:
        block = data["ibd"]
        common = block["estimates"]["joint12"]
        se = common["working_se"]
    row = dict(cohort=cohort, analysis=data["analysis"], scale=scale, common_h2=common["h2"], common_se=se)
    sharing = block.get("sharing", {})
    if sharing:
        if sharing["scale"] != scale:
            raise ValueError(f"{cohort} has a different scale for its sharing results")
        for k in ("within_h2", "within_se", "between_h2", "between_se", "sampling_covariance", "null_se"):
            if k in sharing:
                row[k] = sharing[k]
    return row


def analyse(sites=None, estimates=None, scale="observed", panel=False):
    groups = defaultdict(list)
    if sites is not None:
        used = set()
        for r in _table(sites, ["cohort", "report"]):
            filename = (sites.parent / r["report"]).resolve()
            if filename in used:
                raise ValueError("Duplicate report in cohort manifest")
            used.add(filename)
            row = _site(filename, r["cohort"], scale)
            if "analysis" in r and row["analysis"] != r["analysis"]:
                raise ValueError("Mismatch between report and manifest analysis codes")
            groups[row["analysis"]].append(row)
    if estimates is not None:
        for r in _table(estimates, ["cohort", "analysis", "scale"]):
            if r["scale"] != scale:
                raise ValueError("Mixed or incorrect scale in aggregate input")
            groups[r["analysis"]].append(r)
    if not groups:
        raise ValueError("Specify --sites or --estimates with one row per independent study and analysis")
    if len(groups) > 1 and not panel:
        raise ValueError("Multiple analysis codes. Harmonize the trait definitions or supply --panel")
    result = {}
    for name, items in groups.items():
        if not CODE.fullmatch(name):
            raise ValueError("Use a common, nonidentifying trait and protocol code")
        result[name] = combine(items)
    return dict(scale=scale, analysis=result)


def write(out, results):
    out.parent.mkdir(parents=True, exist_ok=True)
    columns = [
        "analysis",
        "scale",
        "analysis_type",
        "studies",
        "estimate",
        "se",
        "lower_95",
        "upper_95",
        "null_se",
        "z",
        "p_two_sided",
        "q",
        "q_center",
        "q_df",
        "q_p",
    ]
    with Path(str(out) + ".ibd_meta.tsv").open("w", newline="") as f, Path(
        str(out) + ".ibd_meta_weights.tsv"
    ).open("w", newline="") as g:
        table = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        table.writeheader()
        weights = csv.writer(g, delimiter="\t", lineterminator="\n")
        weights.writerow(["analysis", "scale", "analysis_type", "cohort", "weight"])
        for name, values in results["analysis"].items():
            for label, row in values["estimates"].items():
                table.writerow(dict(row, analysis=name, scale=results["scale"]))
                for cohort, value in row["weights"].items():
                    weights.writerow([name, results["scale"], label, cohort, value])
    matched_cols = [
        "analysis",
        "scale",
        "studies",
        "within_h2",
        "within_se",
        "between_h2",
        "between_se",
        "sampling_covariance",
        "difference",
        "working_se",
        "lower_95",
        "upper_95",
        "null_se",
        "z",
        "p_two_sided",
    ]
    with Path(str(out) + ".ibd_meta_matched.tsv").open("w", newline="") as f:
        table = csv.DictWriter(f, matched_cols, delimiter="\t", lineterminator="\n")
        table.writeheader()
        for name, values in results["analysis"].items():
            row = values["estimates"].get("paired_difference")
            if row is None:
                continue
            table.writerow(
                dict(
                    analysis=name,
                    scale=results["scale"],
                    studies=row["studies"],
                    **values["matched"],
                    difference=row["estimate"],
                    working_se=row["se"],
                    **{k: row[k] for k in ("lower_95", "upper_95", "null_se", "z", "p_two_sided")},
                )
            )
    Path(str(out) + ".ibd_meta.json").write_text(json.dumps(results, allow_nan=False, indent=2) + "\n")


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr ibd-meta", description=__doc__)
    p.add_argument("--sites", type=Path, help="TSV manifest with cohort and report columns")
    p.add_argument(
        "--estimates", type=Path, help="Additional independent aggregate estimates in TSV format"
    )
    p.add_argument("--scale", choices=("observed", "liability"), default="observed")
    p.add_argument("--panel", action="store_true", help="Pool each public analysis code separately")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args(argv)
    try:
        results = analyse(a.sites, a.estimates, a.scale, a.panel)
        write(a.out, results)
        for name, res in results["analysis"].items():
            counts = ", ".join(f"{k} {r['studies']}" for k, r in res["estimates"].items())
            print(f"{name} ({a.scale}), cohorts contributing to each estimate: {counts}")
            if "paired_difference" not in res["estimates"]:
                print("No cohort has both sharing estimates and their sampling covariance.")
    except (ValueError, KeyError, IndexError, TypeError, OSError, ArithmeticError) as exc:
        p.error(str(exc))
