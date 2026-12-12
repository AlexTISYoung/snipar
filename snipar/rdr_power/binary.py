"""Within-sibship entries of projected variance scores for binary IBD GRDR.

Only the diagonal and one entry for each measured sibling pair are needed.
All other entries still contribute to the original Gaussian variance. Collect
the entries in the same pass as the ordinary fit, without a second GRM.
"""
import numpy as np
from scipy import sparse

from .. import rdr_liability


class FamilyEntries:
    def __init__(self, n, pairs):
        self.n = n
        self.i, self.j = pairs
        self.scores = []
        self.contrast = None
        self.variance = None

    def take(self, a):
        off = np.asarray(a[self.i, self.j]).ravel() if len(self.i) else np.empty(0)
        return np.r_[a.diagonal(), off]

    def product(self, x, y):
        """Selected entries of X Y', without ever forming that matrix."""
        d = np.einsum("ij,ij->i", x, y)
        pair = np.empty(len(self.i))
        width = max(1, 2**19 // max(1, x.shape[1]))
        for start in range(0, len(pair), width):
            sl = slice(start, start + width)
            pair[sl] = np.einsum("ij,ij->i", x[self.i[sl]], y[self.j[sl]])
        return np.r_[d, pair]

    def projected(self, op, u):
        matrix, basis, small = op.projected(u)
        return self.take(matrix) + self.product(basis @ small, basis)

    def collect_streamed(self, order, other, u, actions):
        # Off-block scores B have no raw within-family entries. Use B U
        # already accumulated in the sparse pass to get the projection.
        values = []
        for key in order:
            if key in other:
                values.append(self.projected(other[key], u))
                continue
            a = actions[key][:, : u.shape[1]]
            values.append(self.product(u @ (u.T @ a) - a, u) - self.product(u, a))
        self.variance = values.pop()
        self.scores = values

    def collect_explicit(self, scores, x, influence=None):
        from .quadratic import Quadratic

        u = np.linalg.qr(x, mode="reduced")[0]
        self.scores = [self.projected(a, u) for a in scores]
        self.variance = self.projected(Quadratic(sparse.eye(self.n, format="csr") / self.n), u)
        if influence is not None:
            self.spectral(influence.contrasts, influence.modes, influence.weights)

    def spectral(self, t, modes, c):
        if modes is None:
            self.contrast = self.take((t.T @ sparse.diags(c) @ t).tocsr())
            return
        result = np.zeros(self.n + len(self.i))
        # Bound the temporary even on a large projected contrast problem.
        width = max(1, min(96, 2**20 // self.n))
        for start in range(0, len(c), width):
            sl = slice(start, start + width)
            directions = t.T @ modes[:, sl]
            result += self.product(directions * c[sl], directions)
        self.contrast = result

    def lanczos(self, t, derivative):
        """Reuse the exact controls and the residual probes of the trace fit."""
        c = derivative
        # Helmert rows from the same sibship overlap on its first child.
        # Select just those entries of the centered contrast covariance.
        mask = abs(t)
        ij = (mask @ mask.T).tocoo()
        v = np.asarray(c.kin[ij.row, ij.col]).ravel()
        local = sparse.csr_matrix((v, (ij.row, ij.col)), shape=c.kin.shape)
        base = t.T @ (c.c0 * t + c.c1 * (local @ t))
        out = self.take(base.tocsr())
        if c.u.shape[1]:
            u = t.T @ c.u
            a = t.T @ c.ku
            out -= c.c0 * self.product(u, u)
            out += c.c1 * (self.product(u @ c.uku - a, u) - self.product(u, a))
        # Symmetrize. The residual already includes division by probe count.
        for k in range(0, c.z.shape[1], 32):
            x = t.T @ c.z[:, k : k + 32]
            y = t.T @ c.residual[:, k : k + 32]
            out += 0.5 * (self.product(x, y) + self.product(y, x))
        self.contrast = out

    def empirical_variance(self, entries, group, z, rho, gaussian):
        """Replace Gaussian within-sibship variation by squared block residuals."""
        i, j, n = self.i, self.j, self.n
        d, o = entries[:n], entries[n:]
        row = d + np.bincount(i, weights=o, minlength=n) + np.bincount(j, weights=o, minlength=n)
        block = np.bincount(group, weights=row)
        residual = np.bincount(group, weights=d * (z * z - 1))
        residual += np.bincount(group[i], weights=2 * o * (z[i] * z[j] - rho), minlength=len(block))
        norm = d @ d + 2 * (o @ o)
        original = 2 * (
            (1 - rho) ** 2 * norm + 2 * rho * (1 - rho) * (row @ row) + rho**2 * (block @ block)
        )
        # Tiny negative off-block variance is possible with numerical trace error.
        outside = gaussian - original
        if outside < -1.0e-5 * max(gaussian, original):
            return None
        return float(max(0.0, outside) + residual @ residual)

    def summarize(self, outcome, family, z, raw, rho, labels, estimates, *, gaussian=True):
        """Add a second scale only. The fitted weights and original results are unchanged."""
        group = np.unique(family, return_inverse=True)[1]
        i, j = self.i, self.j
        r = float(z[i] @ z[j] / len(i)) if len(i) else 0.0
        profile = rdr_liability.profile(outcome, (i, j), r)
        b, s = rdr_liability.derivatives(profile)
        scores = self.scores if self.contrast is None else [*self.scores, self.contrast]
        if len(scores) != len(labels):
            raise ValueError("Mismatched local score bank for binary analysis")
        for name, row in estimates.items():
            weights = row["weights"]
            h = row["h2"]
            operator = np.zeros_like(self.variance)
            for label, a in zip(labels, scores):
                operator += weights.get(label, 0.0) * a
            u = float(2 * operator[self.n :] @ (raw - 0.5))
            response = b if abs(u) < 1.0e-10 else (None if s is None else b + (s - b) * u)
            row["sibling_response"] = u
            work = row["working_se"]
            value = (
                self.empirical_variance(operator - h * self.variance, group, z, rho, work**2)
                if gaussian
                else None
            )
            use = value is not None and value > 0
            row["empirical_sibship_se"] = float(np.sqrt(value)) if use else None
            row.update(
                rdr_liability.conversion_row(
                    h,
                    row["empirical_sibship_se"] if use else work,
                    response,
                    profile,
                    "empirical_sibship" if use else "working",
                )
            )
        return profile
