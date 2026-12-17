"""First-cousin extension of the two-child copying approximation.

The hidden state includes a candidate first cousin of the children on
each parental side. This is conditional on the relationships. It does
not search a panel for relatives. The contrast is a constrained linear
update and can lie outside the dosage interval.
"""

from typing import NamedTuple

import numpy as np
from numba import njit
from scipy.special import expit

from ._donors import paint, refresh, evidence


class CousinPrediction(NamedTuple):
    """Posterior dosages and a separate parental-sum score for association."""

    parent: np.ndarray
    child: np.ndarray
    visible: np.ndarray
    contrast: np.ndarray
    p_first_paternal: float

    @property
    def total(self):
        """Expected number of allele-1 copies in both parents (0 to 4)."""
        return self.parent.sum(axis=1)


def _tracks(chromosome, rate, mutation, error, cousin_mutation):
    """Background Li–Stephens likelihoods and candidate-conditioned dosages."""
    h, ref = chromosome.sibs, chromosome.ref
    rho = refresh(chromosome.cm, rate)
    weights = np.full(ref.shape[1], 1.0 / ref.shape[1])
    prior = mutation + (1 - 2 * mutation) * ref.mean(axis=1)

    def counts(allele):
        single = (h == allele).astype(np.uint8)
        paired = single[:, 0, :, None] + single[:, 1, None, :]
        return np.column_stack((single.reshape(-1, 4), paired.reshape(-1, 4)))

    zeros, ones = counts(0), counts(1)
    like, given = evidence(zeros, ones, cousin_mutation, error)
    logs = np.empty_like(zeros, dtype=float)
    dose = np.empty_like(logs)
    for k in range(8):
        fit = paint(ref, rho, zeros[:, k], ones[:, k], weights, mutation, error)
        logs[:, k], dose[:, k] = fit.score, fit.dose
    logs[h[:, 0, 0] == 2] = 0.0
    return logs, dose, prior, like, given


# State = z + 16 * paternal_candidate + 128 * maternal_candidate.
# z encodes sibling disparity for each parent and each child's orientation.
# Each candidate has three bits: parental homolog relative to child 0,
# sharing by descent, and candidate slot on the related lineage.
_STATES = 16 * 8 * 8


@njit(cache=True)
def _toggle(x, mask, p):
    if p > 0:
        bit = mask & -mask
        for i in range(_STATES):
            if not (i & bit):
                j = i ^ mask
                delta = p * (x[j] - x[i])
                x[i] += delta
                x[j] -= delta


@njit(cache=True)
def _collateral(x, stride, stay, change, reset):
    # Symmetric four-state approximation for each fixed cousin slot.
    # The collateral meiosis can change the parental homolog, resetting
    # the sharing indicator. Otherwise sharing retains memory.
    for start in range(0, _STATES, 4 * stride):
        for i in range(start, start + stride):
            a, b, c, d = x[i], x[i + stride], x[i + 2 * stride], x[i + 3 * stride]
            x[i] = stay * a + change * c + reset * (b + d)
            x[i + stride] = stay * b + change * d + reset * (a + c)
            x[i + 2 * stride] = stay * c + change * a + reset * (b + d)
            x[i + 3 * stride] = stay * d + change * b + reset * (a + c)


@njit(cache=True)
def _move(x, transition, reverse):
    phase, paternal, maternal, stay, change, reset = transition
    _toggle(x, 4, phase)
    _toggle(x, 8, phase)
    for j in (0, 1):
        stride = 16 if j == 0 else 128
        r = paternal if j == 0 else maternal
        if reverse:
            _collateral(x, stride, stay, change, reset)
        # Child 0 changes the baseline homolog for the cousin AND
        # sibling disparity. Child 1 changes disparity alone.
        _toggle(x, (1 << j) | stride, r)
        _toggle(x, 1 << j, r)
        if not reverse:
            _collateral(x, stride, stay, change, reset)


@njit(cache=True)
def _emit(x, logs, ratio):
    # Replace a background track likelihood only when a cousin matches
    # a transmitted homolog. A match to an unseen homolog is unobserved.
    factors = np.empty((2, 8, 16))
    for j in (0, 1):
        for z in range(16):
            a, b = ((z >> 2) & 1) ^ j, (z >> 3) ^ j
            different = (z >> j) & 1
            pair = 4 + 2 * a + b
            base = np.exp(logs[a] + logs[2 + b] if different else logs[pair])
            for s in range(8):
                v = base
                if s & 2:
                    if different:
                        v *= ratio[j, s >> 2, 2 + b if s & 1 else a]
                    elif not (s & 1):
                        v *= ratio[j, s >> 2, pair]
                factors[j, s, z] = v
    mass = 0.0
    for i in range(_STATES):
        x[i] *= factors[0, (i >> 4) & 7, i & 15] * factors[1, i >> 7, i & 15]
        mass += x[i]
    if not (mass > 0 and np.isfinite(mass)):
        raise ArithmeticError("Invalid sibling–cousin likelihood.")
    x /= mass
    return np.log(mass)


@njit(cache=True)
def _marginal(f, b):
    # For each sibling state, store its mass and its intersections with
    # the four active cousin matches (slot times homolog) per side.
    joint = np.zeros((16, 9))
    total = 0.0
    for i in range(_STATES):
        v = f[i] * b[i]
        total += v
        z = i & 15
        joint[z, 0] += v
        for j in (0, 1):
            s = (i >> (4 + 3 * j)) & 7
            if s & 2:
                joint[z, 1 + 4 * j + 2 * (s >> 2) + (s & 1)] += v
    if not total > 0:
        raise ArithmeticError("Empty smoothed posterior.")
    return joint / total


@njit(cache=True)
def _contrast_weights(q0, q1, t0, t1):
    # Solve (I - t t') b = q subject to g'b = 0 with g = 1 - q - t.
    # q and t are flanking match probabilities to the unseen and observed
    # homologs. The restriction cancels the first-order response in the
    # idealized model with exogenous flanking probabilities.
    det = 1.0 - t0 * t0 - t1 * t1
    if det <= 1.0e-9:
        return 0.0, 0.0
    a = (t0 * q0 + t1 * q1) / det
    b0, b1 = q0 + t0 * a, q1 + t1 * a
    g0, g1 = 1.0 - q0 - t0, 1.0 - q1 - t1
    k = (t0 * g0 + t1 * g1) / det
    h0, h1 = g0 + t0 * k, g1 + t1 * k
    den = g0 * h0 + g1 * h1
    if den > 1.0e-12:
        factor = (g0 * b0 + g1 * b1) / den
        b0 -= factor * h0
        b1 -= factor * h1
    return b0, b1


@njit(cache=True)
def _readout(joint, ratio, dose, given, alleles, freq, mu):
    # Columns: posterior father and mother, children 0 and 1, parental
    # sum before the hidden-copy update, and the sum with the contrast.
    result = np.zeros(6)
    for j in (0, 1):
        same, visible, den, val = 0.0, 0.0, 0.0, 0.0
        hidden = np.zeros(2)
        flank = np.zeros(2)
        for z in range(16):
            a, b = ((z >> 2) & 1) ^ j, (z >> 3) ^ j
            different = (z >> j) & 1
            pair = 4 + 2 * a + b
            p = joint[z, 0]
            no = p
            if different:
                visible += p * (dose[a] + dose[2 + b])
                result[2] += p * dose[a]
                result[3] += p * dose[2 + b]
            else:
                same += p
                visible += p * (dose[pair] + freq)
                result[2] += p * dose[pair]
                result[3] += p * dose[pair]
            for h in (0, 1):
                for k in (0, 1):
                    mass = joint[z, 1 + 4 * j + 2 * h + k]
                    if not different and k:
                        hidden[h] += mass
                        continue
                    track = (a if not k else 2 + b) if different else pair
                    diff = mass * (given[track, alleles[j, h]] - dose[track])
                    visible += diff
                    if not different or not k:
                        result[2] += diff
                    if not different or k:
                        result[3] += diff
                    if not different:
                        # Divide out only the focal candidate likelihood
                        # ratio. Keep the background sibling evidence.
                        removed = mass / ratio[j, h, track]
                        flank[h] += removed
                        no += removed - mass
            if not different:
                den += no
                val += no * dose[pair]
        x0 = mu + (1.0 - 2.0 * mu) * alleles[j, 0] - freq
        x1 = mu + (1.0 - 2.0 * mu) * alleles[j, 1] - freq
        result[j] = visible + hidden[0] * x0 + hidden[1] * x1
        result[4] += visible
        result[5] += visible
        if den > 1.0e-12 and same > 1.0e-12:
            q0, q1 = hidden[0] / den, hidden[1] / den
            t0, t1 = flank[0] / den, flank[1] / den
            b0, b1 = _contrast_weights(q0, q1, t0, t1)
            centered = val / den - freq
            result[5] += same * (b0 * (x0 - t0 * centered) + b1 * (x1 - t1 * centered))
    return result


@njit(cache=True)
def _smooth(trans, logs, ratio, dose, given, alleles, prior, mu):
    # Checkpoint at block boundaries, then replay one forward block at
    # a time in reverse. Avoid a markers by 1,024 posterior matrix.
    n = len(logs)
    size = int(np.sqrt(n)) + 1
    blocks = (n + size - 1) // size
    boundary = np.empty((blocks, _STATES))
    saved = np.empty((size, _STATES))
    f = np.full(_STATES, 1.0 / _STATES)
    ll = 0.0
    for i in range(n):
        if i % size == 0:
            boundary[i // size] = f
        if i:
            _move(f, trans[i], False)
        ll += _emit(f, logs[i], ratio[i])
    b = np.ones(_STATES)
    out = np.empty((n, 6))
    for block in range(blocks - 1, -1, -1):
        start = block * size
        end = min(start + size, n)
        f[:] = boundary[block]
        for i in range(start, end):
            if i:
                _move(f, trans[i], False)
            _emit(f, logs[i], ratio[i])
            saved[i - start] = f
        for i in range(end - 1, start - 1, -1):
            joint = _marginal(saved[i - start], b)
            out[i] = _readout(joint, ratio[i], dose[i], given[i], alleles[i], prior[i], mu)
            if i:
                _emit(b, logs[i], ratio[i])
                _move(b, trans[i], True)
    return ll, out


def _transitions(chromosome, switch_rate):
    cm, sex = chromosome.cm, chromosome.sex
    d = np.diff(cm, prepend=cm[0])
    sw = -0.5 * np.expm1(-2 * switch_rate * d)
    meiosis = -0.5 * np.expm1(-0.02 * np.diff(sex, axis=1, prepend=sex[:, :1]))
    same = 0.5 * (1.0 + np.exp(-0.02 * d))
    memory = np.exp(-0.05 * d)
    return np.column_stack(
        (sw, meiosis.T, 0.5 * (same + memory), 0.5 * (same - memory), 0.5 * (1.0 - same))
    )


def predict_cousins(
    chromosome,
    cousins,
    *,
    rate=90.0,
    mutation=0.0005,
    error=0.0005,
    cousin_mutation=0.0001,
    switch_rate=0.01,
    order_log_odds=0.0
):
    """Impute from two full siblings with one first cousin on each side.

    Supply fully phased binary cousins (markers, 2 people, 2 haplotypes)
    aligned with chromosome. Both relatives must be excluded from the
    background panel. Each is a first cousin of the children, and the two
    must be on opposite parental sides. The side assignment is unknown.
    order_log_odds is the prior log odds that the first cousin is paternal,
    optionally learned on other chromosomes. switch_rate is the sibling
    phase-switch rate per cM. Cousin phase is assumed fixed.

    Uses a uniform background and bidirectional Li–Stephens track scores
    for each single or shared transmission. Conditional on assignment,
    1,024 hidden states track IBD, sibling phase and cousin sharing. Both
    assignments are averaged by their chromosome likelihoods. The model
    is approximate and does not integrate every pedigree meiosis.

    parent and child are two-column posterior dosages (father first).
    total is the ordinary posterior parental sum. visible uses the
    background frequency for unseen homologs, retaining the evidence
    from relatives on observed copies. contrast replaces the ordinary
    hidden-copy update with a constrained within-cousin contrast. This
    score is deliberately unclipped and may fall outside [0,4]. Its
    constraint alone does not ensure unbiased association estimates.
    """
    chromosome.validate()
    h = chromosome.sibs
    a = np.asarray(cousins)
    if h.shape[1] != 2 or a.shape != h.shape or not np.isin(a, (0, 1)).all():
        raise ValueError("Expected two siblings and two fully phased cousins with 0/1 alleles.")
    if not np.isfinite(switch_rate) or switch_rate < 0 or not np.isfinite(order_log_odds):
        raise ValueError("Check the switch rate and assignment log odds.")
    trans = _transitions(chromosome, switch_rate)
    logs, dose, prior, like, given = _tracks(chromosome, rate, mutation, error, cousin_mutation)

    def assignment(slots):
        slots = np.ascontiguousarray(slots, dtype=np.uint8)
        prob = np.where(slots[:, :, :, None], like[:, None, None, :, 1], like[:, None, None, :, 0])
        ratio = prob * np.exp(-logs[:, None, None, :])
        return _smooth(trans, logs, ratio, dose, given, slots, prior, cousin_mutation)

    ll0, out0 = assignment(a)
    ll1, out1 = assignment(a[:, ::-1])
    p = float(expit((ll0 - ll1) + order_log_odds))
    out = p * out0 + (1.0 - p) * out1
    if not np.isfinite(out).all() or np.any((out[:, :4] < -1.0e-8) | (out[:, :4] > 2.0 + 1.0e-8)):
        raise ArithmeticError("Invalid cousin prediction.")
    return CousinPrediction(
        out[:, :2].clip(0.0, 2.0), out[:, 2:4].clip(0.0, 2.0), out[:, 4], out[:, 5], p
    )
