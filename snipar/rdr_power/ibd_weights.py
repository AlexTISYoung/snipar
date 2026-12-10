"""Full score covariance under fitted IBD + sibship + residual covariance."""
import numpy as np
from scipy import sparse

from .quadratic import Quadratic, covariance_weights


def _score_apply(score, vectors):
    if isinstance(score, Quadratic):
        result = score.matrix @ vectors
        if score.basis is not None:
            result += score.basis @ (score.correction @ (score.basis.T @ vectors))
        return result
    return score.apply(vectors)


def _projected_bank(model, scores, vectors):
    projected = model.project(vectors)
    return [model.project(_score_apply(score, projected)) for score in scores]


def delta_gram(traces, subset, h, response):
    """Gram of A_j - h d_j I/n for the selected numerators."""
    subset = np.asarray(subset, dtype=int)
    response = np.asarray(response)[subset]
    cross = np.outer(traces[subset, -1], response)
    return (traces[np.ix_(subset, subset)] - h * (cross + cross.T)
            + h * h * traces[-1, -1] * np.outer(response, response))


def _probe_products(left, right):
    # For each probe, all inner products between columns of the two banks.
    left = np.asarray(left).transpose(2, 0, 1)
    right = np.asarray(right).transpose(2, 1, 0)
    products = left @ right
    return (products + products.transpose(0, 2, 1)) / 2


def bank_traces(model, theta, scores, family_grams, probes=128, seed=87131, *, dense_budget_bytes=0):
    """Return tr(A_i V A_j V) including the final common denominator operator.

    Project every operator on the full roster, including score-specific GLS
    kernels. The supplied family_grams contain exact I,I; I,H; H,H traces
    from the same fitted score bank, with its I/n denominator already appended.
    Only terms involving the genome-wide K require numerical traces. Shared
    probes preserve algebraic dependence between channels. Probe-level traces
    permit paired numerical precision checks on the actual fitted combination.
    """
    if probes < 0 or 0 < probes < 16 or seed < 0:
        raise ValueError("Use nonnegative seed and either zero or at least 16 IBD trace probes")
    a, b, e = theta
    # K is typically close to a combination of identity and a sibship kernel.
    # Remove the two exactly traceable directions before the random calculation.
    # Their coefficients use the same fixed-effects-projected design as the scores.
    gram = model.trace_gram
    family_coefs = np.linalg.lstsq(gram[1:, 1:], gram[1:, 0], rcond=1e-12)[0]
    ch, ci = family_coefs
    b, e = b + a*ch, e + a*ci
    baseline = e**2 * family_grams[0] + 2*b*e * family_grams[1] + b**2 * family_grams[2]
    m = len(scores) + 1
    if baseline.shape != (m, m):
        raise ValueError("Working family covariance and fitted score bank differ in size")
    exact = probes == 0 or model.n <= 384
    diagnostics = dict(trace_method="exact" if exact or a == 0 else "Rademacher with exact family terms",
                       probes=0 if exact or a == 0 else probes, probe_seed=None if exact or a == 0 else seed)
    diagnostics["ibd_control_sibship"] = float(ch)
    diagnostics["ibd_control_identity"] = float(ci)
    if not a:
        return baseline, None, diagnostics
    remainder = a * (model.kinship - ch * model.family_kernel - ci * sparse.eye(model.n, format="csr"))
    remainder.eliminate_zeros()
    if not remainder.nnz:
        diagnostics.update(trace_method="exact", probes=0, probe_seed=None)
        return baseline, None, diagnostics
    scores = [*scores, Quadratic(sparse.eye(model.n, format="csr") / model.n)]
    nvec = model.n if exact else probes
    # Limit bank/probe workspace, especially for origin-resolved analyses.
    width = max(1, min(16, (48 * 1024**2) // (8 * model.n * m)))

    def evaluate(matrix, dense):
        rng = np.random.default_rng(seed)
        chunks = []
        total = np.zeros_like(baseline)
        for start in range(0, nvec, width):
            size = min(width, nvec - start)
            if exact:
                z = np.zeros((model.n, size))
                z[start + np.arange(size), np.arange(size)] = 1.
            else:
                z = (2 * rng.integers(0, 2, size=(size, model.n), dtype=np.int8).T - 1).astype(float)
            az = _projected_bank(model, scores, z)
            kz = matrix @ z
            uz = b * (model.family_kernel @ z) + e * z
            # (V A_i z)' A_j V z - (U A_i z)' A_j U z with U the exact control.
            if dense:
                # One matrix sweep for the whole score bank on these same probes.
                bank = matrix @ np.concatenate(az, axis=1)
                left = [bank[:, i*size:(i+1)*size] for i in range(m)]
                del bank
            else:
                left = [matrix @ v for v in az]
            right = _projected_bank(model, scores, kz + uz)
            block = _probe_products(left, right)
            left = [b * (model.family_kernel @ v) + e*v for v in az]
            right = _projected_bank(model, scores, kz)
            block += _probe_products(left, right)
            if exact:
                total += block.sum(axis=0)
            else:
                chunks.append(block)
        if exact:
            return baseline + total, None, diagnostics
        samples = baseline + np.concatenate(chunks, axis=0)
        return samples.mean(axis=0), samples, diagnostics

    if dense_budget_bytes > 0 and 2 * remainder.nnz >= model.n**2:
        from snipar.resources import reserve_dense_workspace
        # Keep the sparse copy available if a dense allocation fails. Each block's
        # joined columns are released before allocating the next concatenation.
        extra = (model.n**2 + 2*model.n*m*width) * remainder.dtype.itemsize
        with reserve_dense_workspace(extra, dense_budget_bytes) as granted:
            if granted:
                try:
                    return evaluate(remainder.toarray(order="C"), True)
                except MemoryError:
                    pass
    return evaluate(remainder, False)


def fit_weights(traces, samples, values, subset, pilot, response, vp):
    """Fit GLS weights at the supplied pilot, then evaluate the ratio SE at the estimate."""
    diagnostic = {}
    subset = np.asarray(subset, dtype=int)
    d = np.asarray(response)[subset]
    gram = delta_gram(traces, subset, pilot, response)
    try:
        w = covariance_weights(gram, d, diagnostic)
    except ValueError as error:
        if samples is None:
            raise
        raise ValueError(f"{error}. Increase --ibd-se-probes or use zero for an exact trace") from error
    estimate, se, ratio = evaluate_weights(traces, samples, values, subset, w, response, vp)
    diagnostic.update(ratio)
    if samples is not None:
        # Equal, disjoint halves estimate the numerical contribution to the point
        # estimate from weight selection. This diagnostic is separate from trait SE.
        halves = np.array_split(samples, 2)
        try:
            splits = [covariance_weights(delta_gram(part.mean(axis=0), subset, pilot, response), d)
                      for part in halves]
        except ValueError as error:
            diagnostic["half_probe_error"] = str(error)
            diagnostic["half_probe_h2_difference"] = None
        else:
            diagnostic["half_probe_h2_difference"] = float((splits[0]-splits[1]) @ values[subset])
    return w, estimate, se, diagnostic


def evaluate_weights(traces, samples, values, subset, w, response, vp):
    """Evaluate a weighted numerator and its joint ratio variance at the supplied weights."""
    estimate = float(w @ values[subset])
    vector = np.zeros(len(traces))
    vector[subset] = w
    vector[-1] = -estimate
    trace = float(vector @ traces @ vector)
    if not np.isfinite(trace) or trace <= 0:
        raise ValueError("Nonpositive fitted ratio variance; inspect the score bank and increase trace precision")
    se = float(np.sqrt(2 * trace) / vp)
    diagnostic = dict(point_h2=estimate, working_se=se, numerical_se_mcse=0., normalization=float(w @ np.asarray(response)[subset]))
    if samples is not None:
        vals = np.einsum("i,pij,j->p", vector, samples, vector)
        diagnostic["numerical_se_mcse"] = float(se * np.std(vals, ddof=1) / (2*trace*np.sqrt(len(vals))))
    return estimate, se, diagnostic
