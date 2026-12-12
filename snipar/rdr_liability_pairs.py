"""Scale signed SNP moments on each trait-pair roster.

A marginal rescaling cancels from an rg restricted to between-family marker
comparisons. An analysis using sibling sharing can require three different
local derivatives. Only a single identifiable genetic direction is converted
in that case. An observed-scale pair result is always retained.
"""
import numpy as np

from . import rdr_liability as liab


COUNTS = ("cases1", "controls1", "cases2", "controls2")
FIELDS = (
    "liability_method",
    "sample_fraction1",
    "sample_fraction2",
    "population_prevalence1",
    "prevalence_source1",
    "population_prevalence2",
    "prevalence_source2",
    "liability_h2_1",
    "liability_c12",
    "liability_h2_2",
    "liability_se_h2_1",
    "liability_se_c12",
    "liability_se_h2_2",
    "liability_cov_h1_c",
    "liability_cov_h1_h2",
    "liability_cov_c_h2",
    "liability_rg",
    "liability_se_rg",
)


def add_pair(row, factors, method):
    a, c, b = factors
    if not np.all(np.isfinite([a, c, b])) or min(a, c, b) <= 0:
        row["liability_method"] = "unidentified"
        return
    row["liability_method"] = method
    for label, d in (("h2_1", a), ("h2_2", b), ("c12", c)):
        for prefix in ("", "se_"):
            row["liability_" + prefix + label] = float(row[prefix + label] / d)
    for label, d in (("cov_h1_c", a * c), ("cov_h1_h2", a * b), ("cov_c_h2", c * b)):
        row["liability_" + label] = float(row[label] / d)
    for label in ("rg", "se_rg"):
        if row[label] is not None:
            row["liability_" + label] = float(row[label] * np.sqrt(a * b) / c)


def cross_response(left, right, pairs, value):
    """Symmetrize A in i with B in j and A in j with B in i."""
    from scipy.optimize import brentq

    n = len(left.status)
    a, b = liab.risk_terms(left), liab.risk_terms(right)
    t = [np.r_[x, y] for x, y in zip(a, b)]
    i, j = pairs
    pair = liab.PairResponse(*t, (np.r_[i, j], np.r_[n + j, n + i]))

    def solve(r):
        return pair.evaluate(r)[0] - value

    if solve(-0.975) > 0 or solve(0.975) < 0:
        return np.nan
    return pair.evaluate(brentq(solve, -0.975, 0.975))[1]


def apply(records, names, y, x, family, bank, options):
    """Reuse case probabilities and sibling products across all requested pairs."""
    prevalences, info, binary = options
    counts = {}
    traits = {}
    warnings = {}
    for i, k in enumerate(names):
        if k not in binary:
            continue
        counts[k] = liab.counts(y[:, i], k, info)
        if prevalences is None:
            continue
        try:
            traits[k] = liab.outcome(y[:, i], x, k, prevalences.get(k), info)
        except liab.RiskFitError as exc:
            warnings[k] = str(exc)
    if warnings:
        bank.qc["liability_warnings"] = warnings
    for row in records:
        for number in ("1", "2"):
            name = row["trait" + number]
            for key, v in counts.get(name, {}).items():
                row[key + number] = v
            if name in warnings:
                row["liability_method"] = "risk_model_failed"
    if not traits:
        return
    u = bank.qc.get("sibling_fraction")
    use_sibs = u is not None and abs(u) > 1e-10
    pairs = liab.full_sibling_pairs(family) if use_sibs else np.empty((2, 0), int)
    i, j = pairs
    z = {}
    meta = {}
    if len(i):
        design = np.column_stack((np.ones(len(y)), x))
        cols = [names.index(k) for k in traits]
        a = y[:, cols]
        e = a - design @ np.linalg.lstsq(design, a, rcond=None)[0]
        z = dict(zip(traits, (e / np.sqrt(np.mean(e * e, axis=0))).T))
    for k, t in traits.items():
        mean = z[k][i] @ z[k][j] / len(i) if len(i) else 0.0
        meta[k] = liab.profile(t, pairs, mean)
    bank.qc["binary_traits"] = meta
    for row in records:
        a, b = row["trait1"], row["trait2"]
        if a in warnings or b in warnings or (a not in meta and b not in meta):
            continue
        val = []
        for number, key in enumerate((a, b), 1):
            if key not in meta:
                val.append((1.0, 1.0))
                continue
            for name in ("sample_fraction", "population_prevalence", "prevalence_source"):
                row[name + str(number)] = meta[key][name]
            val.append(liab.derivatives(meta[key]))
        if u is None:
            row["liability_method"] = "multiple_genetic_directions"
            continue
        (a0, a1), (b0, b1) = val
        if a1 is None or b1 is None:
            row["liability_method"] = "unidentified"
            continue
        c0 = c1 = np.sqrt(a0 * b0)
        if len(i) and a in traits and b in traits:
            r = (z[a][i] @ z[b][j] + z[b][i] @ z[a][j]) / (2 * len(i))
            c1 = cross_response(traits[a], traits[b], pairs, r)
        add_pair(
            row,
            (a0 + u * (a1 - a0), c0 + u * (c1 - c0), b0 + u * (b1 - b0)),
            "local" if len(i) else "between_family",
        )


def align_columns(summaries):
    if any("cases1" in row or "cases2" in row for row in summaries):
        cols = COUNTS + (FIELDS if any("liability_method" in row for row in summaries) else ())
        for row in summaries:
            for key in cols:
                row.setdefault(key, None)
