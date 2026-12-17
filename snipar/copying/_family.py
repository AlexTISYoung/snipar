"""Joint inheritance and phase HMM for two to four full siblings.

The transmissions from each parent are represented relative to the first
child. The first child's own crossover flips *all* relative bits for that
parent. Each child's slot ordering contributes a separate phase-error bit.
This gives 16, 128 or 1,024 states. Conditional entropy in the absolute
parental paths is restored before smoothing the four donor chains.
"""
from functools import lru_cache
from itertools import combinations
from typing import NamedTuple

import numpy as np
from numba import njit


class Layout(NamedTuple):
    masks: np.ndarray
    trans: np.ndarray
    slot: np.ndarray
    code: np.ndarray
    sharing: np.ndarray


@lru_cache(maxsize=3)
def layout(n):
    """Map each state to four ternary carrier groups.

    A ternary digit is zero for a noncarrier and 1 or 2 for the observed
    child slot. Code 0 for a homolog denotes a missing parental copy.
    """
    if n not in (2, 3, 4):
        raise ValueError("Expected two to four full siblings.")
    d = n - 1
    bits = 2 * d + n
    states = np.arange(1 << bits)
    slot = (states[:, None] >> (2 * d + np.arange(n))) & 1
    trans = np.zeros((len(states), 2, n), dtype=np.uint8)
    code = np.zeros((len(states), 4), dtype=np.int32)
    for p in (0, 1):
        trans[:, p, 1:] = (states[:, None] >> (p * d + np.arange(d))) & 1
        for h in (0, 1):
            digits = (trans[:, p] == h) * (1 + (slot ^ p))
            code[:, 2*p + h] = digits @ (3**np.arange(n)) + p * 3**n
    sharing = np.stack([(trans[:, :, i] == trans[:, :, j]).sum(1)
                        for i, j in combinations(range(n), 2)], axis=1)
    masks = np.r_[1 << np.arange(bits), (1 << d) - 1, ((1 << d) - 1) << d]
    return Layout(masks, trans, slot.astype(np.uint8), code, sharing)


def hazards(sex, sw):
    r = -0.5 * np.expm1(-0.02 * np.diff(sex, axis=1)).T
    r = np.vstack((np.zeros((1, 2)), r))
    return np.column_stack((np.repeat(r, sw.shape[1] - 1, axis=1), sw, r))


@njit(cache=True)
def _transition(a, out, mask, p):
    for j in range(len(a)):
        out[j] = (1 - p) * a[j] + p * a[j ^ mask]


@njit(cache=True)
def _emission(e, code, result):
    for j in range(len(result)):
        x = 1.0
        for k in range(4):
            x *= e[code[j, k]]
        result[j] = x


@njit(cache=True)
def _forward(t, previous, dest, e, q, masks, code, buf, emit):
    if t:
        buf[0] = previous
        for j in range(len(masks)):
            _transition(buf[j], buf[j+1], masks[j], q[t, j])
    else:
        buf[-1] = 1.0 / len(emit)
    _emission(e[t], code, emit)
    dest[:] = buf[-1] * emit
    total = dest.sum()
    if not (0.0 < total < np.inf):
        raise ArithmeticError("Degenerate transmission likelihood.")
    dest /= total
    return total


@njit(cache=True)
def _increments(q, masks, out, tmp):
    """Distribution of the XOR between successive relative states."""
    out[0] = 1.
    # Leading masks introduce independent bits. The last two correspond
    # to crossovers in the first sibling and toggle whole groups of bits.
    for j in range(len(masks) - 2):
        bit = masks[j]
        for k in range(bit):
            out[k + bit] = q[j] * out[k]
            out[k] *= 1. - q[j]
    _transition(out, tmp, masks[-2], q[-2])
    _transition(tmp, out, masks[-1], q[-1])


@njit(cache=True)
def _draw_paths(t, filtered, q, masks, sample, uniforms, delta, tmp):
    """Sample each state given the next state using one uniform per marker."""
    last = t + 1 == len(q)
    if not last:
        _increments(q[t+1], masks, delta, tmp)
    for i in range(len(sample)):
        nxt = 0 if last else sample[i, t+1]
        total = 0.0
        for k in range(len(filtered)):
            tmp[k] = filtered[k] * (1.0 if last else delta[k ^ nxt])
            total += tmp[k]
        if not total > 0:
            raise ArithmeticError("Impossible transmission draw.")
        u = uniforms[i, t] * total
        cumulative = 0.0
        chosen = 0
        for k in range(len(filtered)):
            cumulative += tmp[k]
            if tmp[k] > 0:
                chosen = k
            if cumulative > u:
                break
        sample[i, t] = chosen


@njit(cache=True)
def _pass(e, dose, q, masks, trans, slot, code, sharing, uniforms):
    """Scaled filter and backward messages, with exact marginal switch odds.

    Store only square-root-spaced checkpoints of the forward filter. During
    the reverse sweep replay one block and use the individual transition
    factors to calculate edge marginals and sample whole paths.
    """
    m, n = len(q), slot.shape[1]
    s, d = len(slot), len(masks)
    block = max(1, int(np.sqrt(m)))
    before = np.empty(((m + block - 1) // block, s))
    f = np.empty((block + 1, s))
    buf = np.empty((d + 1, s))
    emit = np.empty(s)
    ll = 0.0
    f[0] = 1.0 / s
    for t in range(m):
        if t % block == 0:
            before[t // block] = f[0]
        total = _forward(t, f[0], f[0], e, q, masks, code, buf, emit)
        ll += np.log(total)

    side = np.zeros((m, n))
    change = np.zeros((m, n))
    ibd = np.zeros((m, sharing.shape[1], 3))
    parent = np.zeros((m, 2))
    child = np.zeros((m, n))
    count = uniforms.shape[0]
    sample = np.empty((count, m), np.int32)
    delta = np.empty(s)
    right = np.ones(s)
    work = np.empty(s)
    for t in range(m - 1, -1, -1):
        lo = (t // block) * block
        if t == m-1 or (t+1) % block == 0:
            f[0] = before[t // block]
            for v in range(lo, t+1):
                _forward(v, f[v-lo], f[v-lo+1], e, q, masks, code, buf, emit)
        if count:
            _draw_paths(t, f[t-lo+1], q, masks, sample, uniforms, delta, work)
        z = f[t-lo+1] * right
        z /= z.sum()
        for j in range(s):
            mass = z[j]
            for a in range(sharing.shape[1]):
                ibd[t, a, sharing[j, a]] += mass
            for a in range(n):
                side[t, a] += mass * (1 - slot[j, a])
            for p in range(2):
                u, v = code[j, 2*p], code[j, 2*p+1]
                parent[t, p] += mass * (dose[t, u] + dose[t, v])
                for a in range(n):
                    child[t, a] += mass * dose[t, code[j, 2*p + trans[j, p, a]]]
        if not t:
            break

        _emission(e[t], code, emit)
        right *= emit
        buf[0] = f[t-lo]
        for j in range(d):
            _transition(buf[j], buf[j+1], masks[j], q[t, j])
        for j in range(d - 1, -1, -1):
            r, bit = q[t, j], masks[j]
            if r == 0:
                continue
            if 2*n - 2 <= j < 3*n - 2:
                on, norm = 0., 0.
                for k in range(s):
                    on += buf[j, k ^ bit] * right[k]
                    norm += buf[j+1, k] * right[k]
                change[t, j - (2*n - 2)] = r * on / norm
            _transition(right, work, bit, r)
            right, work = work, right
        right /= right.max()
    return ll, parent, child, ibd, side, change, sample


class Fit(NamedTuple):
    ll: float
    parent: np.ndarray
    child: np.ndarray
    ibd: np.ndarray
    side: np.ndarray
    change: np.ndarray
    sample: np.ndarray


def smooth(table, dose, sex, sw, uniforms):
    if uniforms.ndim != 2 or uniforms.shape[1] != len(sw):
        raise ValueError("Provide one random draw per path and marker.")
    st = layout(sw.shape[1])
    return Fit(*_pass(table, dose, hazards(sex, sw), *st, uniforms))


def lift(st, sample, sex, rng):
    """Restore absolute homolog paths conditional on relative paths."""
    tr = st.trans[sample]
    r = -0.5 * np.expm1(-0.02 * np.diff(sex, axis=1)).T
    n = tr.shape[2]
    k = (tr[1:] != tr[:-1]).sum(axis=2)
    same = r**k * (1 - r)**(n-k)
    flip = r**(n-k) * (1 - r)**k
    if (same + flip == 0).any():
        raise ArithmeticError("Impossible relative transmission path.")
    probability = np.vstack(([0.5, 0.5], flip / (same + flip)))
    toggles = rng.random(probability.shape) < probability
    return tr ^ (np.cumsum(toggles, axis=0)[:, :, None] % 2).astype(np.uint8)


@njit(cache=True)
def decode(side, change, heterozygous, penalty=0.15):
    """Minimize expected switch loss plus a penalty for incorrect side."""
    m, n = side.shape
    result = np.zeros((m, n), np.uint8)
    for i in range(n):
        trace = np.zeros((m, 2), np.uint8)
        cost = np.zeros(2)
        for t in range(m):
            p = change[t, i]
            current = np.empty(2)
            for j in range(2):
                stay = cost[j] + p
                flip = cost[1-j] + 1-p
                trace[t, j] = 1-j if flip < stay else j
                loss = side[t, i] if j else 1-side[t, i]
                current[j] = min(stay, flip) + penalty * loss * heterozygous[t, i]
            cost = current
        state = int(cost[1] < cost[0])
        for t in range(m - 1, -1, -1):
            result[t, i] = state
            state = trace[t, state]
    return result
