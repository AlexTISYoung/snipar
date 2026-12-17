"""Li--Stephens forward/backward inference on a single transmitted copy.

A refresh draws a haplotype from the supplied categorical distribution,
including the possibility of drawing the previous haplotype again. All
children inheriting a copy share its mutation but have independent call
errors. Checkpointing keeps the working set O(K sqrt(M)) for K donors and
M markers, in addition to the panel itself.
"""
from typing import NamedTuple

import numpy as np
from numba import njit


class Painting(NamedTuple):
    dose: np.ndarray       # Probability of true allele one
    score: np.ndarray      # Mean of forward and reverse log increments
    starts: np.ndarray     # Expected donor starts, including the first marker


def refresh(cm, rate=90.0):
    """Per-interval reset probabilities for a map in cM and rate per Morgan."""
    cm = np.asarray(cm, dtype=float)
    if (cm.ndim != 1 or not len(cm) or not np.isfinite(cm).all()
            or (np.diff(cm) < 0).any() or not np.isfinite(rate) or rate < 0):
        raise ValueError("Expected a nondecreasing map and nonnegative rate.")
    return np.r_[1.0, -np.expm1(-rate * np.diff(cm) / 100.0)]


def evidence(zeros, ones, mutation, error):
    """Likelihood and conditional dosage by donor allele."""
    if not (0 < mutation < 0.5 and 0 < error < 0.5):
        raise ValueError("Mutation and error probabilities must be in (0, 0.5).")
    zeros = np.asarray(zeros, dtype=float)
    ones = np.asarray(ones, dtype=float)
    e0 = ((1 - error)**zeros * error**ones)[..., None]
    e1 = (error**zeros * (1 - error)**ones)[..., None]
    p = np.array([mutation, 1 - mutation])
    like = (1 - p) * e0 + p * e1
    return like, p * e1 / like


@njit(cache=True)
def _filter(prev, nxt, row, r, weights, emission):
    total = 0.0
    for k in range(len(prev)):
        prior = (1.0 - r) * prev[k] + r * weights[k]
        nxt[k] = prior * emission[row[k]]
        total += nxt[k]
    if total <= 0:
        raise ArithmeticError("Empty donor filter.")
    for k in range(len(prev)):
        nxt[k] /= total
    return total


@njit(cache=True)
def _smooth(ref, rho, weights, like, dose):
    m, n = ref.shape
    block = max(1, int(np.sqrt(m)))
    before = np.empty(((m + block - 1) // block, n))
    alpha = np.empty((block, n))
    previous = weights.copy()
    scales = np.empty(m)
    for t in range(m):
        if t % block == 0:
            before[t // block] = previous
        scales[t] = _filter(previous, previous, ref[t], rho[t], weights, like[t])

    starts = np.zeros(n)
    means = np.empty(m)
    scores = np.empty(m)
    right = np.ones(n)
    for b in range(len(before) - 1, -1, -1):
        lo = b * block
        hi = min(lo + block, m)
        for t in range(lo, hi):
            prev = before[b] if t == lo else alpha[t - lo - 1]
            _filter(prev, alpha[t - lo], ref[t], rho[t], weights, like[t])
        for t in range(hi - 1, lo - 1, -1):
            # right is scaled to have weighted mean one under the prior.
            z, a1, rev = 0.0, 0.0, 0.0
            for k in range(n):
                joint = alpha[t - lo, k] * right[k]
                z += joint
                a1 += joint * ref[t, k]
                right[k] *= like[t, ref[t, k]]
                rev += weights[k] * right[k]
            means[t] = dose[t, 0] + (dose[t, 1] - dose[t, 0]) * (a1 / z)
            scores[t] = 0.5 * (np.log(scales[t]) + np.log(rev))
            r = rho[t]
            scale = r / (scales[t] * z)
            for k in range(n):
                starts[k] += scale * weights[k] * right[k]
                right[k] = r + (1 - r) * (right[k] / rev)
    return means, scores, starts


def paint(ref, rho, zeros, ones, weights, mutation=0.0005, error=0.0005):
    """Paint one copy. Internal interface, assumes a validated binary panel.

    zeros and ones are vectors of observation counts. Set both to zero to
    integrate a masked marker. A zero count is distinct from an observed 0.
    """
    m, k = ref.shape
    weights = np.ascontiguousarray(weights, dtype=float)
    rho = np.ascontiguousarray(rho, dtype=float)
    if (weights.shape != (k,) or not np.isclose(weights.sum(), 1.)
            or np.any(weights < 0) or rho.shape != (m,) or rho[0] != 1
            or not ((rho >= 0) & (rho <= 1)).all()
            or np.shape(zeros) != (m,) or np.shape(ones) != (m,)):
        raise ValueError("Check donor weights, observation counts and reset probabilities.")
    like, dose = evidence(zeros, ones, mutation, error)
    return Painting(*_smooth(ref, rho, weights, like, dose))


@njit(cache=True)
def _exchange(ref, rho, weights, like):
    """Log likelihood ratio for exchanging the two suffixes at each site.

    At t the join likelihood is a forward prediction for the donor at t
    dotted into the corresponding suffix likelihood, which includes t.
    Normalizers from either side cancel in the cross-product ratio.
    """
    m, n = ref.shape
    block = max(1, int(np.sqrt(m)))
    before = np.empty(((m + block - 1) // block, 2, n))
    alpha = np.empty((block, 2, n))
    prev = np.empty((2, n))
    prev[0] = weights
    prev[1] = weights
    for t in range(m):
        if t % block == 0:
            before[t // block] = prev
        for j in range(2):
            _filter(prev[j], prev[j], ref[t], rho[t], weights, like[t, j])

    out = np.zeros(m)
    right = np.ones((2, n))
    for b in range(len(before) - 1, -1, -1):
        lo = b * block
        hi = min(lo + block, m)
        prev[:] = before[b]
        for t in range(lo, hi):
            for j in range(2):
                alpha[t-lo, j] = (1 - rho[t]) * prev[j] + rho[t] * weights
                _filter(prev[j], prev[j], ref[t], rho[t], weights, like[t, j])
        for t in range(hi - 1, lo - 1, -1):
            for j in range(2):
                a, c, z = 0., 0., 0.
                for k in range(n):
                    x = right[j, k] * like[t, j, ref[t, k]]
                    right[j, k] = x
                    a += alpha[t - lo, j, k] * x
                    c += alpha[t - lo, 1 - j, k] * x
                    z += weights[k] * x
                out[t] += np.log(c) - np.log(a)
                right[j] = rho[t] + (1 - rho[t]) * right[j] / z
    return out


def switch_prior(chromosome, rho, mutation, error, switch):
    """Phase-error hazards. None uses the synthetic calibration of decode.py.

    A supplied scalar applies between adjacent heterozygotes. A matrix
    specifies arbitrary interval hazards, including on untyped rows.
    """
    h = chromosome.sibs
    m, n = h.shape[:2]
    het = h[:, :, 0] != h[:, :, 1]
    hazards = np.zeros((m, n))
    if switch is not None:
        q = np.asarray(switch, dtype=float)
        if q.shape not in ((), hazards.shape) or not ((q >= 0) & (q <= 1)).all():
            raise ValueError("Use a switch probability or marker-by-child probabilities.")
        if q.ndim == 2:
            hazards[1:] = q[1:]
        else:
            for j in range(n):
                hazards[np.flatnonzero(het[:, j])[1:], j] = float(q)
        return hazards

    # Logistic fit on independent simulated development intervals. Use an
    # externally calibrated matrix for a different array or phase caller.
    ref = chromosome.ref
    weights = np.full(ref.shape[1], 1.0 / ref.shape[1])
    for j in range(n):
        ix = np.flatnonzero(het[:, j])
        if len(ix) < 2:
            continue
        calls = h[:, j]
        like, _ = evidence(calls == 0, calls == 1, mutation, error)
        score = _exchange(ref, rho, weights, np.ascontiguousarray(like))[ix[1:]]
        g = np.log(np.clip(np.diff(chromosome.cm[ix]) / 0.01, 0.05, 100))
        d = np.log(np.clip(np.diff(chromosome.bp[ix]) / 20000.0, 0.05, 100))
        odds = (-0.915085 + 0.663312 * np.clip(score, -12, 0)
                + 0.403130 * np.clip(score, 0, 10) + 0.040943 * g - 0.069616 * d)
        hazards[ix[1:], j] = 1 / (1 + np.exp(-np.clip(odds, -15, 8)))
    return hazards
