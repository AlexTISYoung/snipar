"""Local conversion of a GRDR estimate for a case indicator.

Case probabilities refer to an individual, before conditioning on the status
of relatives. The default is an unselected cohort. Supplying a population
prevalence assumes independent sampling within case/control status with a
common sampling odds ratio. Neither model describes recruitment through a
proband. Conversion is conditional on fitted risks and the local derivatives.
"""
from dataclasses import dataclass
from pathlib import Path
import csv
import json
import math
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, logit, ndtri


def probability(value):
    try:
        number = float(value)
    except (ValueError, TypeError):
        number = math.nan
    if not 0 < number < 1:
        raise ValueError("Use a prevalence strictly between 0 and 1, e.g. 0.12 for 12%")
    return number


def add_arguments(parser, *, panel=False):
    choices = parser.add_mutually_exclusive_group()
    if not panel:
        choices.add_argument(
            "--population-prevalence",
            "--prevalence",
            type=probability,
            metavar="K",
            help="Population case fraction for this 0/1 trait, e.g. 0.12. "
            "Assumes sampling within case/control status, independently of relatives.",
        )
    choices.add_argument(
        "--population-prevalences",
        "--prevalence-file",
        type=Path,
        metavar="FILE",
        help="TSV with header trait and prevalence. Unlisted binary traits use their sample fraction.",
    )
    choices.add_argument(
        "--no-liability",
        action="store_true",
        help="Only report observed scales, e.g. for recruitment through an affected relative",
    )


def read_prevalences(file):
    """Read literal phenotype names. Never interpret percentages as fractions."""
    if file is None:
        return {}
    values = {}
    with Path(file).open(newline="", encoding="utf-8-sig") as stream:
        lines = csv.reader(stream, delimiter="\t", strict=True)
        if next(lines, None) != ["trait", "prevalence"]:
            raise ValueError("Expected a tab-separated header with columns trait and prevalence")
        for line, row in enumerate(lines, 2):
            if not row:
                continue
            if len(row) != 2 or not row[0] or row[0] != row[0].strip() or row[0] in values:
                raise ValueError(f"Invalid or duplicate trait on prevalence line {line}")
            try:
                values[row[0]] = probability(row[1])
            except ValueError as exc:
                raise ValueError(f"Prevalence line {line}. {exc}") from exc
    if not values:
        raise ValueError("The prevalence file contains no traits")
    return values


def full_sibling_pairs(family):
    """Indices of full-sibling pairs after the phenotype filter."""
    _, codes, sizes = np.unique(family, return_inverse=True, return_counts=True)
    order = np.argsort(codes, kind="stable")
    starts = np.cumsum(sizes) - sizes
    pair = []
    for size in np.unique(sizes[sizes > 1]):
        base = starts[sizes == size, None]
        i, j = np.triu_indices(int(size), 1)
        pair.append(np.vstack([order[(base + i).ravel()], order[(base + j).ravel()]]))
    return np.hstack(pair) if pair else np.empty((2, 0), int)


def adjustment_path(path):
    """Panel manifest or a named file from the single-trait AoU example."""
    file = Path(path)
    folder_manifest = file.with_name("adjustment.json")
    if file.name == "phenotypes.tsv" and folder_manifest.is_file():
        return folder_manifest
    sidecar = file.with_name(file.name + ".adjustment.json")
    return sidecar if sidecar.is_file() else None


def scale_info(path):
    """Read only a verified local panel written by the standardize command."""
    file = Path(path)
    meta = adjustment_path(file)
    if meta is None:
        return {}
    from .rdr_scale import digest

    info = json.loads(meta.read_text())
    if (
        info.get("version") != 1
        or info.get("phenotype_sha256") != digest(file)
        or info.get("scale") not in ("mean_adjusted", "mean_sd_adjusted", "matched_columns")
        or (
            info["scale"] == "matched_columns"
            and info.get("binary_traits") != ["mean_adjusted", "mean_sd_adjusted"]
        )
    ):
        raise ValueError("Invalid adjustment manifest or modified standardized phenotypes")
    return info


def raw_binary(y):
    y = np.asarray(y)
    return bool(len(y) and np.isin(y, (0, 1)).all() and np.ptp(y) > 0)


@dataclass
class Outcome:
    status: np.ndarray
    probabilities: np.ndarray
    standardized: bool
    population: float | None
    mode: str


class RiskFitError(ValueError):
    """An auxiliary risk fit failed. An observed-scale estimate can still be reported."""


def counts(y, name, info):
    """Count cases even when liability conversion is switched off."""
    if info:
        if name not in info.get("binary_traits", ()):
            return {}
        cases = int(np.count_nonzero(y > 0))
    elif raw_binary(y):
        cases = int(np.count_nonzero(y))
    else:
        return {}
    return {"cases": cases, "controls": len(y) - cases}


def outcome(y, x, name, prevalence=None, info=None):
    """Recover case status and held-out risks without storing another phenotype table.

    For a Pearson residual z, p=1/(1+z²) for a case and z²/(1+z²)
    for a control. For an ordinary residual use p=y-z. Neither identity
    is applied to a generic continuous or externally standardized trait.
    """
    info = info or {}
    y = np.asarray(y, float)
    if not np.isfinite(y).all():
        raise ValueError("Select complete observations before computing the liability scale")
    if prevalence is not None:
        prevalence = probability(prevalence)
    if name in info.get("binary_traits", ()):
        if x.shape[1]:
            raise ValueError("Supply the standardized file without repeating the covariates")
        z = y > 0
        if np.any(y == 0):
            raise ValueError("Zero residual in a standardized binary trait")
        transform = name if info["scale"] == "matched_columns" else info["scale"]
        scaled = transform == "mean_sd_adjusted"
        if scaled:
            small = y * y / (1 + y * y)
            p = np.where(z, 1 / (1 + y * y), small)
        else:
            p = z.astype(float) - y
        mode = "cross_fitted_pearson" if scaled else "cross_fitted_centered"
    elif info or not raw_binary(y):
        if prevalence is not None:
            raise ValueError(f"{name} has a population prevalence but is not a 0/1 outcome")
        return None
    else:
        z = y == 1
        scaled = False
        mode = "binary_indicator"
        if x.shape[1]:
            from .rdr_scale import fit_logit

            design = np.column_stack((np.ones(len(y)), x))
            try:
                p = expit(design @ fit_logit(design, y))
            except (ValueError, np.linalg.LinAlgError) as exc:
                raise RiskFitError(
                    f"{name} could not be converted. Check for separation or "
                    "redundant predictors in the logistic risk model"
                ) from exc
            mode = "binary_linear_residual_logistic_risk"
        else:
            p = np.full(len(y), z.mean())
    if not np.any(z) or np.all(z):
        raise ValueError(f"{name} needs cases and controls in the analysis sample")
    if not np.isfinite(p).all() or np.any((p <= 0) | (p >= 1)):
        raise RiskFitError(f"{name} has invalid predicted risks. Check covariate separation")
    return Outcome(z, p, scaled, prevalence, mode)


def single(args, y, x):
    """Return the conversion model and the counts on the final roster."""
    info = scale_info(args.phenotypes)
    status = counts(y, args.trait, info)
    if status and min(status.values()) == 0:
        raise ValueError(f"{args.trait} needs cases and controls in the analysis sample")
    if getattr(args, "no_liability", False):
        return None, status
    table = read_prevalences(getattr(args, "population_prevalences", None))
    value = table.get(args.trait, getattr(args, "population_prevalence", None))
    if status and table and value is None:
        print(f"No prevalence listed for {args.trait}. Using the analysis case fraction.", file=sys.stderr)
    try:
        return outcome(y, x, args.trait, value, info), status
    except RiskFitError as exc:
        print(f"{exc}. Reporting the observed scale only.", file=sys.stderr)
        return None, dict(status, warning=str(exc))


_NODES, _WEIGHTS = np.polynomial.legendre.leggauss(32)


def risk_terms(trait):
    """Return thresholds and selection weights without exposing them in QC."""
    pi = trait.probabilities
    f = float(np.mean(trait.status))
    k = trait.population if trait.population is not None else f
    # Under individual case/control sampling, logit(pi_i)=logit(p_i)+log(odds).
    offset = logit(f) - logit(k)
    p = pi if offset == 0 else expit(logit(pi) - offset)
    if np.any((p <= 0) | (p >= 1)):
        raise ValueError("Predicted population risks reached zero or one")
    variance = pi * (1 - pi)
    sd = np.sqrt(variance) if trait.standardized else np.sqrt(variance.mean())
    # w1, w0 are the inclusion weights normalized separately for each person.
    w1, w0 = pi / p, (1 - pi) / (1 - p)
    return -ndtri(p), w1 * w0 / sd, w1 - w0


class PairResponse:
    """Expected centered product and derivative of an ascertained binary pair.

    Let C be the population excess joint case probability and delta_i the
    difference in the case and control inclusion weights. The normalizer of
    the selected table is Z=1+delta_i*delta_j*C. The expected scaled product
    is a_i*a_j*C/Z. Its derivative is a_i*a_j*phi2/Z². This reduces to the
    usual bivariate liability calculation for unselected pairs.
    """

    def __init__(self, thresholds, amplitude, selection, pairs):
        i, j = pairs
        ti, tj = thresholds[i], thresholds[j]
        values = np.column_stack(
            (0.5 * (ti * ti + tj * tj), ti * tj, amplitude[i] * amplitude[j], selection[i] * selection[j])
        )
        # Equal risks are common for unadjusted indicators and categorical strata.
        if len(i) and np.all(values == values[0]):
            values = values[:1]
        self.q, self.cross, self.weight, self.shift = values.T

    def density(self, r):
        v = 1 - r * r
        return np.exp((r * self.cross - self.q) / v) / (2 * np.pi * np.sqrt(v))

    def evaluate(self, r):
        prob = np.zeros_like(self.q)
        if r != 0:
            for t, w in zip(_NODES, _WEIGHTS):
                prob += w * self.density(0.5 * r * (1 + t))
            prob *= 0.5 * r
        Z = 1 + self.shift * prob
        if np.any(Z <= 0):
            raise ValueError("Incompatible sampling probabilities for the sibling pairs")
        return float(np.mean(self.weight * prob / Z)), float(
            np.mean(self.weight * self.density(r) / Z**2)
        )


def profile(trait, pairs, sib_product):
    """Compute scale factors on the actual trait-specific analysis roster."""
    thresholds, a, shift = risk_terms(trait)
    slope = float(np.mean(a * np.exp(-0.5 * thresholds**2) / np.sqrt(2 * np.pi)) ** 2)
    p = float(trait.status.mean())
    k = p if trait.population is None else trait.population
    result = dict(
        model=trait.mode,
        scale="residual_liability",
        cases=int(trait.status.sum()),
        controls=int((~trait.status).sum()),
        sample_fraction=p,
        population_prevalence=k,
        prevalence_source="sample" if trait.population is None else "supplied",
        assumption=(
            "unselected cohort"
            if trait.population is None
            else "independent selection within case/control status"
        ),
        between_derivative=slope,
        sibling_derivative=slope,
        sibling_liability_correlation=None,
        sibling_pairs=int(len(pairs[0])),
        uncertainty="Conditional on fitted risks, ascertainment model and derivatives",
    )
    if not np.isfinite(slope) or slope <= 0:
        raise ValueError("Liability slope is not identified at the given prevalence")
    if not len(pairs[0]):
        return result
    pair = PairResponse(thresholds, a, shift, pairs)
    result["observed_sibling_product"] = float(sib_product)

    def root(r):
        return pair.evaluate(r)[0] - sib_product

    lo, hi = -0.975, 0.975
    if root(lo) > 0 or root(hi) < 0:
        result.update(sibling_derivative=None, warning="Sibling product outside the threshold model")
        return result
    r = brentq(root, lo, hi)
    result.update(sibling_derivative=pair.evaluate(r)[1], sibling_liability_correlation=float(r))
    return result


def derivatives(params):
    return params["between_derivative"], params["sibling_derivative"]


def conversion_row(h, se, response, params, method):
    """A conditional Wald interval. Preserve the observed estimate in every case."""
    b, _ = derivatives(params)
    result = dict(
        sample_fraction=params["sample_fraction"],
        population_prevalence=params["population_prevalence"],
        prevalence_source=params["prevalence_source"],
        liability_response=response,
        liability_h2=None,
        liability_se=None,
        liability_lower_95=None,
        liability_upper_95=None,
        liability_se_method=method,
        weak_relationship_h2=float(h / b),
    )
    if response is None or not np.isfinite(response) or response <= 0:
        result["liability_response"] = None
        return result
    point = float(h / response)
    result["liability_h2"] = point
    if se is not None and np.isfinite(se):
        delta = float(se / response)
        result.update(
            liability_se=delta,
            liability_lower_95=point - 1.95996398454 * delta,
            liability_upper_95=point + 1.95996398454 * delta,
        )
    return result
