"""Matched sensitivity analysis for fitted-covariance weighting of SNP scores.

The fitted model determines the covariance of existing estimating equations.
Every added direction has zero response under the joint model. Joint reduced
(SNP-only) comparators keep their original response and are left untouched.
"""
import numpy as np


def controls(white, design):
    """Rows span the estimable directions orthogonal to all kernel responses.

    design is already whitened. Rescaling response columns leaves its column
    space fixed and limits the influence of long or highly variable columns.
    """
    scale = np.linalg.norm(design, axis=0)
    if np.any(scale <= 0):
        raise ArithmeticError("A fitted variance parameter has zero response")
    u, sv, _ = np.linalg.svd(design / scale, full_matrices=True)
    k = design.shape[1]
    if len(sv) < k or sv[-1] <= 1.0e-9 * sv[0]:
        raise ArithmeticError("Insufficient rank for fitted score weighting")
    return u[:, k:].T @ white


def compare(samples, exact, labels, points, nmain, basis, numerators, denom, *, transform=None):
    """Residualize ratio scores on all extra directions at common pilot values.

    samples contains estimates of twice the covariance trace in the basis
    [ordinary delta scores (joint first), controls, phenotype denominator].
    For the SE at each new point apply the new denominator correction too.
    The grouped estimates share one linear rule and remain additive.
    """
    targets = np.asarray(points)
    if transform is None:
        transform = np.eye(len(targets))
    m = transform.shape[1]
    if transform.shape[0] != len(targets) or len(targets) != len(labels):
        raise ValueError("Expected one contrast for each reported parameter")
    r = basis.shape[0]
    if r == 0:
        return dict(status="exactly_identified", extra_directions=0, rows=[])
    if samples.shape[:2] != (m + r + 1, m + r + 1):
        raise ValueError("Incorrect covariance trace dimensions")
    if not np.isclose(denom @ numerators, 1.0, rtol=1.0e-6, atol=1.0e-7):
        raise ArithmeticError("Scores cannot recover the shared phenotype denominator")
    controls = slice(m, m + r)
    u = basis @ numerators
    eye = transform @ np.eye(m + r + 1)[:m]

    def optimal(s):
        b = s[controls, controls]
        sd = np.sqrt(np.maximum(np.diag(b), 0.0))
        if not np.all(sd > 0):
            raise ArithmeticError("Unstable fitted score directions. Increase --component-se-probes")
        corr = b / np.outer(sd, sd)
        lam = np.linalg.eigvalsh(corr)
        if lam[0] <= 1.0e-9 * lam[-1]:
            raise ArithmeticError(
                "Unresolved fitted score directions. Check identification and increase --component-se-probes"
            )
        extra = -np.linalg.solve(corr, s[controls, :nmain] / sd[:, None]).T / sd
        # Grouped sums and differences use the very same weights as the
        # reported components. Reduced (SNP-only) estimates stay fixed.
        extra = transform[:, :nmain] @ extra
        change = extra @ u
        projected = eye.copy()
        projected[:, controls] = extra
        return change, projected

    v = samples.sum(axis=2) if exact else samples.mean(axis=2)
    change, a = optimal(v)
    pilot_var = np.diag(a @ v @ a.T)
    base_var = np.diag(eye @ v @ eye.T)
    # New actual ratio in place of the original pilot, holding coefficients fixed.
    a[:, -1] = -change
    cov = a @ v @ a.T
    joint = np.vstack((eye, a))
    joint = joint @ v @ joint.T
    if not np.all(np.isfinite(cov)) or np.linalg.eigvalsh(joint).min() < -1.0e-8 * joint.diagonal().max():
        raise ArithmeticError(
            "Unstable fitted score covariance. Check the model and increase --component-se-probes"
        )
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    delta_se = np.sqrt(np.maximum(np.diag((a - eye) @ v @ (a - eye).T), 0.0))
    numerical = np.zeros(len(targets))
    se_mc = np.zeros(len(targets))
    if not exact:
        split = np.array_split(samples, 2, axis=2)
        first, second = [optimal(t.mean(axis=2))[0] for t in split]
        numerical = abs(first - second)
        variance_samples = np.einsum("ia,abt,ib->it", a, samples, a)
        se_mc = np.divide(
            variance_samples.std(axis=1, ddof=1),
            2 * se * np.sqrt(samples.shape[2]),
            out=np.zeros_like(se),
            where=se > 0.0,
        )
    rows = []
    for i, label in enumerate(labels):
        point = targets[i] + change[i]
        rows.append(
            dict(
                parameter=label,
                standard_h2=targets[i],
                weighted_h2=point,
                fitted_se=se[i],
                lower_95=point - 1.95996398454 * se[i],
                upper_95=point + 1.95996398454 * se[i],
                change=change[i],
                paired_se=delta_se[i],
                pilot_precision_ratio=(base_var[i] / pilot_var[i] if pilot_var[i] > 0 else None),
                half_probe_difference=numerical[i],
                trace_mcse=se_mc[i],
            )
        )
    return dict(
        status="estimated",
        extra_directions=r,
        rows=rows,
        covariance=cov.tolist(),
        parameters=list(labels),
        correlation=[
            [float(v / (a * b)) if a and b else None for v, b in zip(line, se)] for line, a in zip(cov, se)
        ],
        standard_weighted_covariance=joint.tolist(),
        additional_score_weights=(a[:, controls] @ basis).tolist(),
        half_probe_warning=bool(np.any(numerical > 0.1 * se)),
        interpretation="Fitted working model. Standard errors condition on the chosen weights.",
    )
