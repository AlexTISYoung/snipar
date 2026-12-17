"""Paired comparison of direct-variance estimates within and between families.

A common phenotype variance puts both estimates on one scale.  A reduced
score bank makes this calculation possible without fitting contrast REML.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from snipar import rdr_inputs

from .quadratic import covariance_weights
from .measured import LABEL as MEASURED
from .trio_score import DISJOINT, LABEL as ADJUSTED_TT

WITHIN = ("within", "within_sum", "sibship_fisher")
BETWEEN = ("sib_sib", "sib_duo", "sib_trio", "duo_duo", "duo_trio", ADJUSTED_TT)
COLUMNS = (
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
)
NORMAL_975 = 1.959963984540054
MEASURED_MODEL = "sibship_measured_siblings"
MEASURED_FIELDS = (
    "measured_siblings_h2", "measured_siblings_weight", "original_between_h2",
    "original_difference", "original_working_se", "difference_change", "difference_change_se",
)


def _check_covariance(cov):
    if not np.isfinite(cov).all() or not np.allclose(cov, cov.T, atol=1e-13, rtol=1e-7):
        raise ValueError("Missing or asymmetric score covariance")
    sd = np.sqrt(np.maximum(np.diag(cov), 0))
    if np.any(sd <= 0):
        raise ValueError("Nonpositive score variance")
    corr = cov / np.outer(sd, sd)
    if np.linalg.eigvalsh((corr + corr.T) / 2)[0] < -1e-7 * len(sd):
        raise ValueError("Indefinite score covariance. Check the trace calculation")


def sharing_test(labels, values, traces, pilot, *, model="sibship", partial=False):
    """Compare two separate unit-response GLS estimates with their joint SE.

    traces is tr(A_i V A_j V) / V_P^2 including the variance of the phenotype
    in its last row. values are the corresponding numerator estimates / V_P.
    We intentionally exclude both ordinary trio scores and contrast REML:
    they can use both kinds of sharing. Never substitute a raw trio score.
    """
    labels = list(labels)
    v = np.asarray(values, dtype=float)
    g = np.asarray(traces, dtype=float)
    n = len(labels)
    if len(set(labels)) != n or v.shape != (n,) or g.shape != (n + 1, n + 1):
        raise ValueError("A unique label and matching score and trace are required per component")
    if not np.isfinite(pilot):
        raise ValueError("Invalid shared pilot")
    within = [k for k in WITHIN if k in labels]
    between = [k for k in (*BETWEEN, DISJOINT, MEASURED) if k in labels]
    if not within or not between:
        missing = "within-sibship" if not within else "between-family"
        if not partial or not (within or between):
            raise ValueError(f"No informative {missing} scores")
    if DISJOINT in between and ADJUSTED_TT in between:
        raise ValueError("Duplicate adjusted trio equations")
    use = within + between
    indices = [labels.index(k) for k in use]
    v = v[indices]
    if not np.isfinite(v).all():
        raise ValueError("Nonfinite sharing estimate")
    ix = [*indices, n]
    g = g[np.ix_(ix, ix)]
    _check_covariance(g)
    g = (g + g.T) * 0.5
    # Scores are quadratic forms. The factor two is for Gaussian fourth moments.
    cov = 2 * g
    fixed = cov[:-1, :-1] - pilot * (cov[-1, None, :-1] + cov[:-1, -1, None]) + pilot**2 * cov[-1, -1]
    _check_covariance(fixed)
    u = np.zeros((2, len(use) + 1))
    rank = {}
    weights = {}
    for j, (name, group) in enumerate((("within", within), ("between", between))):
        if not group:
            continue
        cols = [use.index(k) for k in group]
        detail = {}
        w = covariance_weights(fixed[np.ix_(cols, cols)], np.ones(len(cols)), detail)
        if not np.isfinite(w).all() or not np.isclose(w.sum(), 1.0):
            raise ValueError(f"Unresolved {name} weights")
        u[j, cols] = w
        weights[name] = dict(zip(group, w.tolist()))
        rank[name] = detail["covariance_rank"]
    h = u[:, :-1] @ v
    u[:, -1] = -h
    joint = u @ cov @ u.T
    if len(weights) == 1:
        name = next(iter(weights))
        j = int(name == "between")
        if joint[j, j] <= 0 or not np.isfinite(joint[j, j]):
            raise ValueError("Nonpositive or invalid variance for the available score")
        result = dict(
            available=False,
            reason=f"No informative {missing} scores",
            model=model,
            scale="observed",
            pilot_h2=float(pilot),
            weights=weights,
            rank=rank,
            trace_labels=[*use, "phenotype_variance"],
            standardized_trace_gram=g.tolist(),
        )
        result[name + "_h2"] = float(h[j])
        result[name + "_se"] = math.sqrt(joint[j, j])
        return result
    d = u[0] - u[1]
    delta = float(h[0] - h[1])
    var = float(d @ cov @ d)
    # At the null both ratios have the same derivative in their common denominator.
    d[-1] = 0.0
    var0 = float(d @ cov @ d)
    if min(var, var0, *np.diag(joint)) <= 0 or not np.isfinite([*h, var, var0, *joint.ravel()]).all():
        raise ValueError("Nonpositive or invalid variance for the comparison")
    se, null_se = math.sqrt(var), math.sqrt(var0)
    z = delta / null_se
    return dict(
        available=True,
        model=model,
        scale="observed",
        pilot_h2=float(pilot),
        within_h2=float(h[0]),
        within_se=math.sqrt(joint[0, 0]),
        between_h2=float(h[1]),
        between_se=math.sqrt(joint[1, 1]),
        sampling_covariance=float(joint[0, 1]),
        difference=delta,
        working_se=se,
        lower_95=delta - NORMAL_975 * se,
        upper_95=delta + NORMAL_975 * se,
        null_se=null_se,
        z=z,
        p_two_sided=math.erfc(abs(z) / math.sqrt(2)),
        weights=weights,
        rank=rank,
        trace_labels=[*use, "phenotype_variance"],
        standardized_trace_gram=g.tolist(),
    )


def _with_sibling_differences(labels, values, traces, pilot):
    """Retain the original comparison on the same working model and phenotype scale."""
    labels = list(labels)
    # Use the same order and dimension as the saved comparison, so replay
    # incurs the same rounding even for nearly redundant equations.
    use = [labels.index(k) for k in (*WITHIN, *BETWEEN, DISJOINT, MEASURED) if k in labels]
    ix = [*use, len(labels)]
    labels = [labels[i] for i in use]
    values = np.asarray(values)[use]
    traces = np.asarray(traces)[np.ix_(ix, ix)]
    traces = (traces + traces.T) * 0.5
    result = sharing_test(labels, values, traces, pilot, model=MEASURED_MODEL)
    result["measured_siblings_h2"] = float(values[labels.index(MEASURED)])
    result["measured_siblings_weight"] = result["weights"]["between"][MEASURED]
    use = [i for i, key in enumerate(labels) if key != MEASURED]
    ix = [*use, len(labels)]
    base = sharing_test(
        [labels[i] for i in use], values[use], traces[np.ix_(ix, ix)], pilot, partial=True
    )
    if base["available"]:
        # W and the pilot cancel in D_extended - D_original = B_original - B_extended.
        change = result["difference"] - base["difference"]
        v = np.array([base["weights"]["between"].get(k, 0) - result["weights"]["between"].get(k, 0)
                      for k in labels] + [-change])
        if not np.isclose(v[:-1] @ values, change, atol=1e-10):
            raise ValueError("The original and extended fits used different sibling estimates")
        var = float(2 * v @ traces @ v)
        if var < -1e-10:
            raise ValueError("Negative variance for change in sharing estimate")
        result.update(
            original_between_h2=base["between_h2"], original_difference=base["difference"],
            original_working_se=base["working_se"], difference_change=change,
            difference_change_se=math.sqrt(max(var, 0.0)),
        )
    return result


def convert_sharing(observed, names, response, covariance, method):
    """Propagate distinct liability derivatives. They are fixed for these working intervals."""
    if method not in ("empirical_sibship", "empirical_sibship_pairs", "working") or names != list(
        observed["weights"]
    ):
        raise ValueError("Invalid liability covariance metadata")
    c = np.asarray(covariance, dtype=float)
    if c.shape != (len(names) + 1, len(names) + 1):
        raise ValueError("Incorrect liability covariance dimensions")
    _check_covariance(c)
    result = dict(
        scale="liability",
        model=method,
        available=len(names) == 2,
        labels=names,
        response=response,
        unscaled_covariance=c.tolist(),
    )
    u = np.zeros((len(names), len(names) + 1))
    for j, name in enumerate(names):
        d = float(response[name])
        if not np.isfinite(d) or d <= 0:
            raise ValueError("Liability response must be positive")
        h = float(observed[name + "_h2"] / d)
        result[name + "_h2"] = h
        u[j, j] = 1 / d
        u[j, -1] = -h
    joint = u @ c @ u.T
    _check_covariance(joint)
    for j, name in enumerate(names):
        result[name + "_se"] = math.sqrt(joint[j, j])
    if len(names) == 2:
        a = u[names.index("within")] - u[names.index("between")]
        delta = result["within_h2"] - result["between_h2"]
        se = math.sqrt(a @ c @ a)
        a[-1] = 0.0
        null_se = math.sqrt(a @ c @ a)
        if min(se, null_se) <= 0:
            raise ValueError("Invalid liability contrast SE")
        z = delta / null_se
        result.update(
            sampling_covariance=float(joint[0, 1]),
            difference=delta,
            working_se=se,
            lower_95=delta - NORMAL_975 * se,
            upper_95=delta + NORMAL_975 * se,
            null_se=null_se,
            z=z,
            p_two_sided=math.erfc(abs(z) / math.sqrt(2)),
        )
    return result


def reviewed(result):
    """Return only the point estimates and paired sampling statistics needed by ibd-meta."""
    return {k: result[k] for k in ("scale", "model", *COLUMNS) if k in result}


def diagnostic(labels, values, traces, pilot, *, model="sibship"):
    """An uninformative contrast must never interrupt a heritability fit."""
    try:
        return sharing_test(labels, values, traces, pilot, model=model, partial=True)
    except (ValueError, np.linalg.LinAlgError, FloatingPointError) as error:
        return dict(available=False, reason=str(error))


def original_comparison(qc):
    """Recreate the original between-family equations from the saved traces."""
    saved = from_qc(qc)
    if saved.get("model") != MEASURED_MODEL:
        return saved
    labels = saved["trace_labels"][:-1]
    use = [i for i, k in enumerate(labels) if k != MEASURED]
    ix = [*use, len(labels)]
    traces = np.asarray(saved["standardized_trace_gram"])[np.ix_(ix, ix)]
    return sharing_test([labels[i] for i in use], [qc["components"][labels[i]] for i in use],
                        traces, qc["h_pilot"], partial=True)


def from_qc(qc):
    """Recompute from current output or a legacy --ibd-working-weights fit."""
    saved = qc.get("sharing_test")
    if saved is not None:
        if not saved.get("available") and not saved.get("weights"):
            raise ValueError(saved["reason"])
        labels = saved["trace_labels"]
        traces = np.asarray(saved["standardized_trace_gram"], dtype=float)
        model = saved["model"]
        pilot = saved["pilot_h2"]
    else:
        fitted = qc.get("working_component_diagnostics", {}).get("ibd_working_weights", {})
        if "trace_gram" not in fitted:
            raise ValueError(
                "This older QC file lacks component traces. Supply the original "
                "--design and --phenotypes for a single pass over the cached scores"
            )
        labels = fitted["trace_labels"]
        vp = float(qc["reference_variance"])
        if not np.isfinite(vp) or vp <= 0:
            raise ValueError("Invalid phenotype variance")
        traces = np.asarray(fitted["trace_gram"], dtype=float) / vp**2
        model = "fitted_ibd"
        pilot = qc["h_pilot"]
    if not labels or labels[-1] != "phenotype_variance":
        raise ValueError("Missing phenotype denominator in saved traces")
    if saved and model == MEASURED_MODEL:
        if qc.get("binary_outcome") or labels[-2] != MEASURED or not np.isclose(pilot, qc["h_pilot"]):
            raise ValueError("Invalid measured-sibling replay")
        extra = saved["measured_siblings_h2"]
        if MEASURED in qc["components"] and not np.isclose(
                extra, qc["components"][MEASURED], rtol=1.e-7, atol=1.e-10):
            raise ValueError("Measured-sibling estimate disagrees with saved components")
        values = [qc["components"][k] for k in labels[:-2]] + [extra]
        result = _with_sibling_differences(labels[:-1], values, traces, pilot)
    else:
        result = sharing_test(
            labels[:-1], [qc["components"][k] for k in labels[:-1]], traces, pilot, model=model, partial=True
        )
    keys = [k for k in (*COLUMNS, *MEASURED_FIELDS) if k in result]
    if saved and not np.allclose(
        [saved[k] for k in keys], [result[k] for k in keys], rtol=1e-7, atol=1e-10
    ):
        raise ValueError("Saved comparison disagrees with the component estimates or covariance")
    if saved and "liability" in saved:
        r = saved["liability"]
        converted = convert_sharing(
            result, r["labels"], r["response"], r["unscaled_covariance"], r["model"]
        )
        if any(
            not np.isclose(converted[k], r[k], rtol=1.0e-7, atol=1.0e-10) for k in COLUMNS if k in converted
        ):
            raise ValueError("Saved liability comparison disagrees with its components")
        if r["model"] == "empirical_sibship_pairs":
            base = r["sibship_only"]
            pair_terms = r["pair_terms"]
            weights = result["weights"]["between"]
            inc = sum(w * w * pair_terms[k] for k, w in weights.items())
            before = np.asarray(base["unscaled_covariance"], dtype=float)
            expected = before.copy()
            k = r["labels"].index("between")
            expected[k, k] += inc
            if (
                base["model"] != "empirical_sibship"
                or base["labels"] != r["labels"]
                or base["response"] != r["response"]
                or set(pair_terms) != set(weights)
                or not np.isclose(inc, r["pair_increment"], rtol=1e-7, atol=1e-12)
                or not np.allclose(expected, r["unscaled_covariance"], rtol=1e-7, atol=1e-12)
            ):
                raise ValueError("Saved liability comparison has inconsistent pair corrections")
            original = convert_sharing(result, r["labels"], r["response"], before, base["model"])
            if any(
                not np.isclose(original[x], base[x], rtol=1.0e-7, atol=1.0e-10)
                for x in COLUMNS
                if x in original
            ):
                raise ValueError("Saved sibship-only liability comparison is inconsistent")
            converted.update(pair_terms=pair_terms, pair_increment=inc, sibship_only=original)
        if "pair_warning" in r:
            converted["pair_warning"] = r["pair_warning"]
        result["liability"] = converted
    if saved and "liability_warning" in saved:
        result["liability_warning"] = saved["liability_warning"]
    return result


def score_bank(
    database,
    edges,
    families,
    trios,
    ids,
    y,
    x,
    *,
    sib_params=(0.4, 0.1, 0.5),
    duo_trio_denominator="qr",
    adjusted=True,
    converged=False,
    converged_kernels=False,
    disjoint=False,
    sibling_differences=False,
):
    """Recompute only the pure scores on a measured roster, with no contrast or trio REML.

    Use the original choice of pilot or converged whole-sibship influence
    under the projected sibship covariance.
    """
    from .bank import BASIC, bank, gls_mean_kernel
    from .sibship import SibshipDesign
    from .trio_score import adjusted_score

    n = len(y)
    x = np.column_stack((np.ones(n), x))
    if n <= x.shape[1] or np.linalg.matrix_rank(x) < x.shape[1]:
        raise ValueError("Insufficient observations or collinear covariates")
    e = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
    vp = float(e @ e / n)
    if not np.isfinite(vp) or vp <= 0:
        raise ValueError("Missing or constant phenotype")
    kernels, den, counts, (si, sj) = bank(
        edges, None, ids, strict=False, duo_trio_denominator=duo_trio_denominator
    )
    rho = float(np.clip((e[si] @ e[sj] / len(si)) / vp, 0, 0.95)) if len(si) else 0.0
    names = [*BASIC, "sibship_fisher", "rdr_fisher", DISJOINT if disjoint else ADJUSTED_TT]
    sib = None
    if len(si):
        try:
            design = SibshipDesign.from_sqlite(database, ids)
            fitted = design.kernel(sib_params)
            sib = gls_mean_kernel(ids, ids, fitted.matrix, fitted.u)
        except (ValueError, np.linalg.LinAlgError):
            if converged or converged_kernels:
                raise
    fit = None
    if (converged or converged_kernels) and sib is not None:
        from .converged import BlockREML

        fit = BlockREML(design.groups, x, y).fit(sib_params, ("a", "h", "e"), return_kernel=converged_kernels)
        if converged_kernels:
            sib = fit["kernel"]
    tt = (
        adjusted_score(trios, ids, families, len(si), comparison_only=disjoint)[0]
        if adjusted or disjoint
        else None
    )
    kernels.extend([sib, None, tt])
    if sibling_differences:
        if "stream" not in edges:
            raise ValueError("For sibling differences use the ordered SQLite design")
        names.append(MEASURED)
    if "stream" in edges:
        from .stream import reduce

        part = reduce(
            edges,
            ids,
            families,
            x,
            e,
            kernels,
            den,
            counts,
            si,
            sj,
            None,
            duo_trio_denominator,
            {},
            scores_only=True,
            sibling_differences=sibling_differences,
        )
        ix = part.available
        values = part.numerators / vp
        g = part.gram
    else:
        from .projected_gram import gram_terms

        ix = [k for k, a in enumerate(kernels) if a is not None]
        ops = [kernels[k] for k in ix]
        values = np.array([a.values(e) for a in ops]) / vp
        g = gram_terms(ops, np.unique(families, return_inverse=True)[1], x if x.shape[1] > 1 else None)
    labels = [names[i] for i in ix]
    if fit is not None:
        values[labels.index("sibship_fisher")] = fit["coefficients"]["a"] / vp
    traces = (1 - rho) ** 2 * g[0] + 2 * rho * (1 - rho) * g[1] + rho * rho * g[2]
    return labels, values, traces, dict(people=n, sibling_pairs=len(si), rho=rho, reference_variance=vp)


def recover(qc, database, phenotypes, trio_grms=None, *, sibling_differences=False, **options):
    """Recover older conventional fits and check the roster against the saved scores."""
    from .cli import read_edges, read_trios
    from ..rdr import load_design, phenotypes as read_traits

    des = load_design(database, memory=False)
    data, fam = read_edges(database, des, stream=True)
    yy, xx = read_traits(des, phenotypes, qc["trait"], qc["covariates"], **options)
    ok = np.isfinite(yy) & np.isfinite(xx).all(axis=1)
    if sibling_differences and (qc.get("binary_outcome") or np.isin(yy[ok], [0.0, 1.0]).all()):
        raise ValueError("Sibling differences currently support quantitative outcomes only")
    saved = qc["components"]
    sibling_differences = sibling_differences or MEASURED in saved
    diagnostics = qc.get("working_component_diagnostics", {})
    labels, vals, traces, check = score_bank(
        database,
        data,
        fam[ok],
        read_trios(trio_grms, des),
        np.asarray(des.ids)[ok],
        yy[ok],
        xx[ok],
        sib_params=qc["working_sib"],
        duo_trio_denominator=qc.get("duo_trio_first_stage", {}).get("method", "qr"),
        adjusted=ADJUSTED_TT in saved,
        disjoint=DISJOINT in saved,
        sibling_differences=sibling_differences,
        converged="converged_components" in diagnostics,
        converged_kernels=diagnostics.get("converged_components", {}).get("converged_kernels", False),
    )
    for k, a in check.items():
        if not np.isclose(qc[k], a, rtol=2e-8, atol=2e-10):
            raise ValueError(f"Cached design or phenotype mismatch for {k}")
    use = set((*WITHIN, *BETWEEN, DISJOINT))
    if use.intersection(saved) != use.intersection(labels):
        raise ValueError("Different informative components in the original and recovered fits")
    for label, v in zip(labels, vals):
        if (label in use or (label == MEASURED and label in saved)) and not np.isclose(v, saved[label], rtol=2e-6, atol=2e-8):
            raise ValueError(f"Cannot reproduce the original {label} component")
    if sibling_differences:
        return _with_sibling_differences(labels, vals, traces, qc["h_pilot"])
    return sharing_test(labels, vals, traces, qc["h_pilot"], partial=True)


def sharing_diagnostics(labels, values, gram, pilot, fit, model, addition, rho, vp, denominators):
    """Try the between-family comparison without perturbing the common fit.

    An uninformative extra equation must not make the main fit fail, and
    previously reproducible scores must remain available in that case.
    """
    if addition is not None:
        try:
            names, v, g = addition.append(labels, values, gram, rho, vp, denominators)
            # If M reproduces an existing equation, retain that equation once.
            comparable = [i for i, k in enumerate(labels) if k in (*BETWEEN, DISJOINT)]
            duplicate = any(
                g[i, i] + g[-2, -2] - 2 * g[i, -2] <= 1e-11 * max(g[i, i], g[-2, -2])
                and np.isclose(v[i], v[-1], atol=1e-10, rtol=1e-8)
                for i in comparable
            )
            if not duplicate:
                test = _with_sibling_differences(names, v, g, pilot)
                bank = component_summary(names, v, g, fit, model)
                # In particular, protect against an under-resolved stochastic
                # trace when the two sibling-contrast scores are very similar.
                _check_covariance(np.asarray(bank["covariance"]))
                return test, bank, None
            reason = "Already represented by an existing between-family score"
        except (ValueError, np.linalg.LinAlgError, FloatingPointError) as exc:
            reason = str(exc)
    else:
        reason = "No additional informative sharing of measured sibling differences"
    return (diagnostic(labels, values, gram, pilot, model=model),
            component_summary(labels, values, gram, fit, model), reason)


def component_summary(labels, values, traces, fit, model):
    """Preserve the covariance of the pooled and comparison-only components.

    An arbitrary fixed linear contrast then needs no new phenotype fit.
    Component-specific ratio gradients reproduce the pooled SE because
    the derivative with respect to V_P is linear in the point estimate.
    """
    names = list(fit["weights"])
    # Keep scores for replay even when their coefficient in the primary
    # estimate is zero. In particular, the within test still uses the
    # sibling difference and the original pilot depends on it.
    # The origin fit uses raw moments with signed derivatives. Retain
    # the pooled terms as well for the separate within/between test.
    between = BETWEEN if "response_weights" in fit else (ADJUSTED_TT,)
    for item in ("within", "trio_rdr", *between, DISJOINT, MEASURED):
        if item in labels and item not in names:
            names.append(item)
    labels = list(labels)
    ix = [labels.index(k) for k in names]
    h = np.asarray(values)[ix]
    keep = [*ix, len(labels)]
    g = np.asarray(traces)[np.ix_(keep, keep)]
    g = (g + g.T) * 0.5
    jac = np.column_stack((np.eye(len(ix)), -h))
    covariance = 2 * jac @ g @ jac.T
    return dict(
        labels=names,
        model=model,
        scale="observed",
        covariance=covariance.tolist(),
        standardized_trace_gram=g.tolist(),
        denominator="phenotype_variance",
    )


def write_components(prefix, qc):
    """Use labelled rows and columns so saved analyses never rely on ordering."""
    bank = qc["component_summary"]
    names = bank["labels"]
    weights = qc["weights"]["joint12"]
    sub = qc.get("sharing_test", {}).get("weights", {})
    path = Path(str(prefix) + ".component_covariance.tsv")
    with path.open("w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["component", *names])
        for name, row in zip(names, bank["covariance"]):
            out.writerow([name, *row])
    origin = qc.get("joint12_estimator") == "origin_resolved"
    response = qc["working_component_diagnostics"]["origin_resolved"]["response"] if origin else {}
    with Path(str(prefix) + ".components.tsv").open("w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(
            [
                "component",
                "h2",
                "working_se",
                "joint12_weight",
                "within_weight",
                "between_weight",
                "model",
                "scale",
                *(["score", "response"] if origin else []),
            ]
        )
        for i, name in enumerate(names):
            v = bank["covariance"][i][i]
            out.writerow(
                [
                    name,
                    "" if origin and ":" in name else qc["components"][name],
                    math.sqrt(v) if v >= 0 else "",
                    weights.get(name, 0.0),
                    sub.get("within", {}).get(name, 0.0),
                    sub.get("between", {}).get(name, 0.0),
                    bank["model"],
                    "origin_moment" if origin and ":" in name else bank["scale"],
                    *([qc["components"][name], response.get(name, 1.0)] if origin else []),
                ]
            )


def write_summary(prefix, trait, result):
    path = Path(str(prefix) + ".sharing.tsv")
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = ["trait", "available", "model", "scale", *COLUMNS, "within_scores", "between_scores", "reason"]
    cols.extend(field for field in MEASURED_FIELDS if field in result)
    if "liability" in result:
        extra = {"liability_" + k: v for k, v in reviewed(result["liability"]).items() if k != "scale"}
        if "sibship_only" in result["liability"]:
            item = result["liability"]
            extra["liability_between_variance_increment"] = (
                item["pair_increment"] / item["response"]["between"] ** 2
            )
            extra["liability_sibship_only_between_se"] = item["sibship_only"]["between_se"]
            if "working_se" in item:
                extra["liability_sibship_only_paired_se"] = item["sibship_only"]["working_se"]
                extra["liability_sibship_only_p"] = item["sibship_only"]["p_two_sided"]
        if "pair_warning" in result["liability"]:
            extra["liability_pair_warning"] = result["liability"]["pair_warning"]
        cols.extend(extra)
        result = dict(result, **extra)
    elif "liability_warning" in result:
        cols.append("liability_warning")
    names = {k + "_scores": ",".join(v) for k, v in result.get("weights", {}).items()}
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        out.writeheader()
        out.writerow(dict(result, trait=trait, **names))


def main(argv=None):
    p = argparse.ArgumentParser(
        prog="snipar-rdr sharing-test",
        description="Compare sibling IBD and segregation between distinct families in a saved IBD fit.",
    )
    p.add_argument("--ibd", type=Path, required=True, help="Prefix of a joint12 fit or its .qc.json file")
    p.add_argument("--design", type=Path, help="Original SQLite design when the requested traces are missing")
    p.add_argument("--phenotypes", "--phenofile", type=Path, help="Original phenotype table when the requested traces are missing")
    p.add_argument("--trio-grms", type=Path, help="Trio file if supplied in the original fit")
    p.add_argument(
        "--sibling-differences", action=argparse.BooleanOptionalAction, default=None,
        help="Include or omit the comparison of measured sibling differences. By default replay the "
             "saved test. Adding it to an older quantitative fit needs --design and --phenotypes.",
    )
    p.add_argument("--out", type=Path, required=True, help="Output prefix for .sharing.tsv")
    rdr_inputs.add_sample_options(p)
    a = p.parse_args(argv)
    path = a.ibd if str(a.ibd).endswith(".qc.json") else Path(str(a.ibd) + ".qc.json")
    try:
        original = path.read_bytes()
        qc = json.loads(original)
        extended = qc.get("sharing_test", {}).get("model") == MEASURED_MODEL
        if a.sibling_differences is not None and Path(str(a.out) + ".qc.json").resolve() == path.resolve():
            raise ValueError("Use a new --out prefix to retain the original sharing test")
        if a.sibling_differences is False and extended:
            result = original_comparison(qc)
        elif a.sibling_differences and not extended:
            if a.design is None or a.phenotypes is None:
                raise ValueError("Adding --sibling-differences needs both --design and --phenotypes")
            result = recover(qc, a.design, a.phenotypes, a.trio_grms, sibling_differences=True, **rdr_inputs.sample_options(a))
        elif "sharing_test" in qc or "trace_gram" in qc.get("working_component_diagnostics", {}).get(
            "ibd_working_weights", {}
        ):
            result = from_qc(qc)
        elif a.design is not None and a.phenotypes is not None:
            result = recover(qc, a.design, a.phenotypes, a.trio_grms, **rdr_inputs.sample_options(a))
        else:
            result = from_qc(qc)
        write_summary(a.out, qc["trait"], result)
        link = dict(source_sha256=hashlib.sha256(original).hexdigest(), sharing_test=result)
        if a.sibling_differences is False and extended:
            link["analysis"] = "original_comparison"
        elif a.sibling_differences:
            link["analysis"] = "sibling_differences"
            print("Also comparing measured sibling differences using sibship covariance")
        Path(str(a.out) + ".sharing.json").write_text(json.dumps(link, indent=2, allow_nan=False) + "\n")
        if not result["available"]:
            print(result["reason"])
            return
        print(
            f"Within minus between = {result['difference']:.5g}, SE = {result['working_se']:.5g}, "
            f"P = {result['p_two_sided']:.5g} ({result['model']})"
        )
    except (OSError, KeyError, TypeError, ValueError, np.linalg.LinAlgError) as err:
        p.error(str(err))
