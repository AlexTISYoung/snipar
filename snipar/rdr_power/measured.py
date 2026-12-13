"""Extra *between-family* slope from differences of measured siblings.

With a common transmission reference Z_i = G_i - H_f in family f, subtracting
the mean of the measured children cancels H_f. For an eligible family pair,
M = C Q C = C R C, where C subtracts these means and Q is the signed,
unadjusted transmission sharing in the design. Thus <M,R> = <M,M>.
Excluded family blocks remain zero. No complete copy of M, R or Q is needed.
"""

import numpy as np
from numba import njit


LABEL = "measured_siblings"


@njit(cache=True)
def _add(i, j, channel, q, home, sizes, seen, sums, block, norm, covariates, action):
    # For each rectangular block B of Q, ||C_f B C_g||^2 is ||B||^2
    # minus the squared row sums / n_g and column sums / n_f, plus
    # the squared grand sum / (n_f n_g). A new entry v changes s^2 by
    # v(2s+v). Keep the running sums across SQL batches. Use one triangle.
    for k in range(len(i)):
        l, h = i[k], j[k]
        nl, nh = sizes[home[l]], sizes[home[h]]
        if nl == 1 or nh == 1:
            continue
        key = home[l] * len(home) + home[h]
        if key != block[0]:
            block[0], block[1] = key, 0.0
        if seen[l] != key:
            seen[l], sums[l] = key, 0.0
        if seen[h] != key:
            seen[h], sums[h] = key, 0.0
        v = q[k]
        change = v * (v - (2 * sums[l] + v) / nh - (2 * sums[h] + v) / nl
                      + (2 * block[1] + v) / (nl * nh))
        c = channel[k]
        # Compensated sum. A constant block can have large nonzero entries
        # but no information after removing the two family means.
        delta = change - norm[c, 1]
        new = norm[c, 0] + delta
        norm[c, 1] = (new - norm[c, 0]) - delta
        norm[c, 0] = new
        norm[c, 2] += v * v
        block[1] += v
        sums[l] += v
        sums[h] += v
        for col in range(covariates.shape[1]):
            action[l, col] += v * covariates[h, col]
            action[h, col] += v * covariates[l, col]


class MeasuredSiblings:
    """Accumulate one projected score in storage linear in the sample size."""

    def __init__(self, f, home, sizes, u, e, other):
        if np.count_nonzero(sizes > 1) < 2:
            raise ValueError("Sibling differences need at least two families with measured siblings")
        self.f, self.home, self.sizes = f, home, sizes
        self.rank = u.shape[1]
        inputs = [u, e[:, None]]
        first = self.rank + 1
        self.slices = {}
        for k, a in other.items():
            if a.basis is not None:
                width = a.basis.shape[1]
                self.slices[k] = slice(first, first + width)
                first += width
                inputs.append(a.basis)
        self.variables = np.ascontiguousarray(self.center(np.column_stack(inputs)))
        self.action = np.zeros_like(self.variables)
        self.norm = np.zeros((7, 3))
        self.sums = np.zeros(len(e))
        self.seen = np.full(len(e), -1, dtype=np.int64)
        self.block = np.array([-1.0, 0.0])
        self.trio = {}

    def center(self, x):
        return x - self.f @ ((self.f.T @ x) / self.sizes[:, None])

    def add(self, i, j, c, q):
        _add(i, j, c, q, self.home, self.sizes, self.seen, self.sums, self.block,
             self.norm, self.variables, self.action)

    def add_trio(self, key, axis, u, v, q, left, right):
        # Contract Q against C A C for the sparse part A of a symmetric
        # trio score. The caller already looked up A, AF and F'AF.
        if axis == 0:
            values = left + right
        elif axis == 1:
            values = -2 * (left / self.sizes[v] + right / self.sizes[u])
        else:
            values = (left + right) / (self.sizes[u] * self.sizes[v])
        self.trio[key] = self.trio.get(key, 0.0) + q @ values

    def finish(self, raw, ab, numerators, e, other, channels, denominators, slot):
        # M F = 0. Only the independent-residual trace is nonzero before
        # projection. Since the six classes are disjoint by family pair,
        # <M,Q_j> is the squared norm for class j.
        ss = self.norm[:, 0]
        tol = 1e-11 * self.norm[:, 2]
        if np.any(ss < -tol):
            raise ValueError("Negative norm for centered sibling sharing. Check the family order")
        ss = np.where(ss > tol, ss, 0.0)
        denom = 2 * ss.sum()
        if denom < 1e-14:
            raise ValueError("No informative between-family sharing of measured sibling differences")
        action = self.center(self.action) / denom
        numerators[slot] = e @ action[:, self.rank]
        u = action[:, :self.rank]
        ab[slot] = np.column_stack([u, np.zeros_like(u)])
        raw[0, slot, slot] = 1 / denom
        for k in channels:
            raw[0, slot, k] = ss[k] / (denom * denominators[k])
        for k, a in other.items():
            overlap = self.trio.get(k, 0.0) / denom
            if a.basis is not None:
                overlap += np.sum((a.basis @ a.correction) * action[:, self.slices[k]])
            raw[0, slot, k] = overlap
        raw[:, :, slot] = raw[:, slot, :]
