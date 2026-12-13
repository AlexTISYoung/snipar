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
            raise NoInformation("No informative between-family sharing of measured sibling differences")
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
        return denom


class NoInformation(ValueError):
    """There are no contrasts between the eligible measured sibships."""


class Addition:
    """One extra numerator with its trace row, separate from the pooled fit."""

    def __init__(self, numerator, denominator, row):
        self.numerator = float(numerator)
        self.denominator = float(denominator)
        # Columns are the original equations, M and VP in that order.
        self.row = row

    def append(self, labels, values, totals, rho, vp, denominators):
        """Insert M immediately before VP in a copy of the working Gram.

        If A is the lifted sibling-contrast score, C A C = A. Hence
        tr(A C Q C) = tr(A Q). The implementation already evaluated
        tr(A Q_j / (2 d_j)) in each raw channel, *before* replacing the
        complete-trio channel with its adjusted slope. The identity still
        holds after projection of covariates in the contrast space.
        """
        from .bank import BASIC

        n = len(labels)
        gram = np.zeros((n + 2, n + 2))
        src = [*range(n), n + 1]
        gram[np.ix_(src, src)] = totals
        a, b, c = self.row
        row = (1-rho)**2 * a + 2*rho*(1-rho) * b + rho**2 * c
        if "contrast_reml" in labels:
            if labels[-1] != "contrast_reml" or row.size != n + 1:
                raise ValueError("Unexpected contrast position in the sharing calculation")
            # Each channel has a single upper-triangle denominator d_j,
            # whereas the slope for M uses the squared norm of both triangles.
            trace = sum(
                2 * denominators[j] * totals[labels.index(BASIC[j]), n-1]
                for j in range(1, 7) if BASIC[j] in labels
            ) / self.denominator
            row = np.insert(row, n - 1, trace)
        if row.size != n + 2:
            raise ValueError("Inconsistent labels and trace products in the sharing calculation")
        gram[n] = gram[:, n] = row
        return [*labels, LABEL], np.r_[values, self.numerator / vp], gram


def explicit_bytes(home, pairs):
    """Conservative sparse workspace for an explicitly requested score bank.

    An observed pair can fill its two entire sibship rectangles. The
    production streamed path never allocates these sparse products.
    """
    sizes = np.bincount(home)
    m = int(sizes[sizes > 1].sum())
    largest = int(sizes.max(initial=0))
    entries = min(m * m, 2 * int(pairs) * largest**2)
    return 96 * int(pairs) + 64 * entries + 64 * int(sizes @ sizes) + 256 * len(home)


def materialize(edges, ids, home, denominators):
    """Direct reference for runs already fitting explicit score matrices."""
    from scipy import sparse
    from .quadratic import Quadratic

    n = len(ids)
    sizes = np.bincount(home)
    if np.sum(sizes > 1) < 2:
        return None
    lookup = {x: j for j, x in enumerate(ids)}
    index = np.asarray([lookup.get(x, -1) for x in edges["ids"]])
    i, j = index[edges["i"]], index[edges["j"]]
    use = (i >= 0) & (j >= 0)
    # A singleton contributes zero after centering. Avoid expanding any
    # of its incident edges, including in large duo-heavy designs.
    multi = sizes[home] > 1
    use &= multi[i] & multi[j]
    q = edges["q"][use]
    channel = edges["chan"][use]
    if np.any(denominators[channel] == 0):
        # No raw trace is available for the affected channel.
        return None
    f = sparse.csr_matrix((np.ones(n), (np.arange(n), home)))
    c = sparse.eye(n, format="csr") - f @ sparse.diags(1. / sizes) @ f.T
    upper = sparse.csr_matrix((q, (i[use], j[use])), shape=(n, n))
    raw = upper + upper.T
    del i, j, upper, q, channel, use
    a = (c @ raw @ c).tocsr()
    a.sum_duplicates()
    den = a.data @ a.data
    if den <= max(1.e-14, 1.e-11 * (raw.data @ raw.data)):
        return None
    return Quadratic(a / den), den
