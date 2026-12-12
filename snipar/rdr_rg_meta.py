"""Pool signed variance and covariance estimates from independent cohorts.

Ratios are formed after combining all three coefficients. Undefined or
out-of-range cohort correlations never determine inclusion. This program
cannot infer participant overlap or harmonize trait units or marker targets.
"""
import argparse
import csv
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.stats import chi2

from .rdr_rg import inference
from .rdr_snp_fit import write_table

COEFFICIENTS = ("h2_1", "c12", "h2_2")
OFF_DIAGONAL = ("cov_h1_c", "cov_h1_h2", "cov_c_h2")
FIELDS = ("trait1", "trait2", "n", *COEFFICIENTS, *("se_" + k for k in COEFFICIENTS), *OFF_DIAGONAL)
TRIU = np.triu_indices(3, 1)


def unpack(row, reverse=False):
    """Read standardized coefficient estimates with their full covariance."""
    point = np.array([float(row[k]) for k in COEFFICIENTS])
    se = np.array([float(row["se_" + k]) for k in COEFFICIENTS])
    c = np.zeros((3, 3))
    c[TRIU] = [float(row[k]) for k in OFF_DIAGONAL]
    c = c + c.T + np.diag(se**2)
    n = int(row["n"])
    if n < 2 or not np.isfinite(point).all() or np.any(se <= 0) or not np.isfinite(c).all():
        raise ValueError("Invalid sample count, coefficient, SE or covariance")
    if reverse:
        point, c = point[::-1], c[::-1, ::-1]
    return point, c, n


def combine(points, covariances, sizes, *, weighting="gls"):
    """Return a pooled estimate, heterogeneity statistics, and weight matrices."""
    y, v, n = (np.asarray(x, dtype=float) for x in (points, covariances, sizes))
    if (
        n.ndim != 1
        or len(n) == 0
        or y.shape != (len(n), 3)
        or v.shape != (len(n), 3, 3)
        or not all(np.isfinite(a).all() for a in (y, v, n))
        or (n < 2).any()
        or not (n == np.floor(n)).all()
        or not np.allclose(v, v.transpose(0, 2, 1), atol=1.0e-12)
    ):
        raise ValueError(
            "Expected a coefficient triple, covariance matrix and sample count for each cohort"
        )
    sd = np.sqrt(np.maximum(0.0, np.diagonal(v, axis1=1, axis2=2)))
    if not np.all(sd > 0) or np.linalg.eigvalsh(v / sd[:, :, None] / sd[:, None, :]).min() <= 1.0e-10:
        raise ValueError(
            "Singular or indefinite sampling covariance. Check the trait pair and use exact traces"
        )
    precision = np.linalg.inv(v)
    prec = np.sum(precision, axis=0)
    gls_weights = np.linalg.inv(prec) @ precision
    gls = np.einsum("kij,kj->i", gls_weights, y)
    residual = y - gls
    q = float(np.einsum("ki,kij,kj->", residual, precision, residual))
    df = 3 * (len(n) - 1)
    if weighting == "gls":
        weights = gls_weights
    elif weighting == "participants":
        weights = np.eye(3) * (n / n.sum())[:, None, None]
    else:
        raise ValueError("Unknown weighting method")
    combined = np.einsum("kij,kj->i", weights, y)
    var = np.sum(weights @ v @ weights.transpose(0, 2, 1), axis=0)
    # Each incoming V already includes the random phenotype denominators.
    # The two nuisance coordinates are fixed at their standardized value.
    results = inference(combined, np.pad(var, ((0, 2), (0, 2))))
    results.update(Q=q, Q_df=df, Q_p=float(chi2.sf(q, df)) if df else None)
    return results, weights


def _rows(path):
    with path.open("rt", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"Missing or repeated column name in {path.name}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Invalid field count in {path.name}")
            yield row


def _check_name(s):
    if not s or s != s.strip() or any(c in s for c in "\r\n\t"):
        raise ValueError("Empty or malformed trait or cohort label")
    return s


def read_sites(manifest):
    manifest = Path(manifest)
    sites, roots, signatures, values, pair_order, qc = set(), set(), set(), {}, {}, {}
    converted = {}
    for row in _rows(manifest):
        if set(row) != {"cohort", "results"}:
            raise ValueError("Expected two columns named cohort and results in site manifest")
        name = _check_name(row["cohort"])
        root = (manifest.parent / row["results"]).resolve()
        key = (root / "correlations.tsv").resolve()
        if name in sites or key in roots:
            raise ValueError("Repeated cohort or results file")
        sites.add(name)
        roots.add(key)
        meta = json.loads((root / "qc.json").read_text())
        if meta.get("format") != "snipar-snp-rg-v1":
            raise ValueError(f"Expected an snp-rg result directory for {name}")
        review = meta.get("report")
        protocol = None
        if review is not None:
            if review["scope"] != "genome":
                raise ValueError("Only genome-wide site reports can be used for meta-analysis")
            if review["cohort"] != name:
                raise ValueError("The cohort name in the site report differs from the manifest")
            protocol = _check_name(review["analysis"])
        signatures.add(
            (
                protocol,
                meta["target"],
                bool(meta["fixed_ibd"]),
                bool(meta["between_only"]),
                bool(meta.get("common_roster", False)),
                tuple(sorted(meta["markers"])),
            )
        )
        fields = (
            "report",
            "target",
            "fixed_ibd",
            "between_only",
            "markers",
            "common_roster",
            "covariates",
            "distance_covariates",
            "variance_covariates",
            "liability_traits",
        )
        qc[name] = {k: meta.get(k) for k in fields}
        visited = set()
        for row in _rows(key):
            if not set(FIELDS).issubset(row):
                raise ValueError(f"Missing coefficient or sampling covariance for {name}")
            pair = tuple(_check_name(row[k]) for k in ("trait1", "trait2"))
            for trait in pair:
                liability = trait in (meta.get("liability_traits") or ())
                if converted.setdefault(trait, liability) != liability:
                    raise ValueError(f"Different observed and liability scales across cohorts for {trait}")
            pair_set = frozenset(pair)
            if len(pair_set) != 2 or pair_set in visited:
                raise ValueError(f"Invalid or duplicate pair in {name}")
            visited.add(pair_set)
            order = pair_order.setdefault(pair_set, pair)
            try:
                entry = unpack(row, reverse=pair != order)
            except (ValueError, OverflowError) as e:
                raise ValueError(f"Invalid coefficient record for {name}, {pair}") from e
            values.setdefault(order, {})[name] = entry
        if not visited or len(visited) != meta["estimated"]:
            raise ValueError(f"Missing or incomplete results for {name}")
    if len(sites) < 2:
        raise ValueError("At least two independent cohorts are required")
    if len(signatures) != 1:
        raise ValueError("Different protocols, targets, bin names or component designs across cohorts")
    return values, qc


def run(args):
    out = Path(args.out)
    if out.exists():
        raise FileExistsError("Choose a new --out directory")
    if args.min_cohorts < 2:
        raise ValueError("Specify two or more contributing cohorts")
    values, qc = read_sites(args.sites)
    results, recorded, dropped = [], [], []
    for (a, b), entries in values.items():
        attr = dict(trait1=a, trait2=b, cohorts=len(entries))
        if len(entries) < args.min_cohorts:
            dropped.append(attr)
            continue
        estimates, covariances, sizes = zip(*entries.values())
        ans, weights = combine(estimates, covariances, sizes, weighting=args.weighting)
        nonpos = sum(min(x[0], x[2]) <= 0 for x in estimates)
        results.append(dict(**attr, n=sum(sizes), nonpositive_sites=nonpos, **ans))
        for name, w, n in zip(entries, weights, sizes):
            record = dict(trait1=a, trait2=b, cohort=name, n=n)
            for i, p in enumerate(COEFFICIENTS):
                for j, k in enumerate(COEFFICIENTS):
                    record[p + "_from_" + k] = float(w[i, j])
            recorded.append(record)
    if not results:
        raise ValueError("No shared pair has enough contributing cohorts")
    out.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".snp-rg-meta-") as tmp:
        stage = Path(tmp) / "results"
        stage.mkdir()
        write_table(stage / "pooled.tsv", results)
        write_table(stage / "weights.tsv", recorded)
        if dropped:
            write_table(stage / "omitted.tsv", dropped)
        state = dict(
            format="snipar-snp-rg-meta-v1",
            weighting=args.weighting,
            min_cohorts=args.min_cohorts,
            cohorts=qc,
        )
        (stage / "qc.json").write_text(json.dumps(state, allow_nan=False, indent=2) + "\n")
        stage.rename(out)
    print(f"Pooled {len(results)} pairs across {len(qc)} cohorts, assuming no sample overlap.")


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr snp-rg-meta", description=__doc__)
    p.add_argument(
        "--sites",
        required=True,
        help="tab-separated cohort and results columns, one independent cohort per line",
    )
    p.add_argument(
        "--weighting",
        choices=("gls", "participants"),
        default="gls",
        help="common standardized genetic moments (gls) or participant-weighted moments",
    )
    p.add_argument("--min-cohorts", type=int, default=2)
    p.add_argument("--out", required=True, help="new result directory")
    run(p.parse_args(argv))
