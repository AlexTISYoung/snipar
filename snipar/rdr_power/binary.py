"""Fourth-moment terms for binary IBD GRDR.

Collect projected within-sibship entries and the leading same-pair term
for distinct families during the ordinary fit, without a second GRM.
"""
import numpy as np
from scipy import sparse

from .. import rdr_liability


def squared_pair_sum(operator, t):
    """Sum (2 A_ij)^2 t_i t_j over distinct-family pairs, i<j.

    A = M + U H U' is symmetric, with zero within-family entries. Expand
    2 tr(diag(t) A diag(t) A) before residual projection. Account for
    every entry of the rank correction, including pairs absent from M.
    """
    m = operator.matrix.tocsr()
    t = np.asarray(t, dtype=float)
    if not m.has_canonical_format:
        m = m.copy()
        m.sum_duplicates()
    value = 0.0
    for start in range(0, m.nnz, 262144):
        end = min(start + 262144, m.nnz)
        sl = slice(start, end)
        low = np.searchsorted(m.indptr, start, side="right") - 1
        high = np.searchsorted(m.indptr, end, side="left")
        counts = np.diff(np.clip(m.indptr[low : high + 1], start, end))
        left = np.repeat(t[low:high], counts)
        value += (left * t[m.indices[sl]]) @ (m.data[sl] ** 2)
    if operator.basis is not None:
        u, h = operator.basis, operator.correction
        v = t[:, None] * u
        b = h @ (u.T @ v)
        value += 2 * np.sum((v @ h) * (m @ v)) + np.sum(b * b.T)
    return 2.0 * value


class FamilyEntries:
    def __init__(self, n, pairs):
        self.n = n
        self.i, self.j = pairs
        self.scores = []
        self.contrast = None
        self.variance = None
        self.centered_squares = None
        self.pair_variance = None

    def prepare_pairs(self, z):
        """Center the individual residual squares once before reading family pairs."""
        self.centered_squares = np.asarray(z, dtype=float) ** 2 - 1.0
        self.stream_pairs = np.zeros(7)

    def observe_pairs(self, i, j, channel, q):
        """Cross-family columns 1 through 5 have disjoint supports. In a
        streamed fit, aggregate the unnormalized terms before freeing Q.
        The complete-trio column is handled separately after adjustment.
        """
        t = self.centered_squares
        if t is not None:
            self.stream_pairs += np.bincount(channel, q * q * t[i] * t[j], minlength=7)

    def collect_pairs(self, labels, kernels, denominators, between_weights):
        from .bank import BASIC

        self.pair_variance = {}
        for name in between_weights:
            k = labels.index(name)
            a = kernels[k]
            if a is not None:
                value = squared_pair_sum(a, self.centered_squares)
            else:
                # The adjusted trio score is always explicit. A streamed
                # channel contributes Q_ij e_i e_j / denominator once.
                j = BASIC.index(name)
                value = self.stream_pairs[j] / denominators[j] ** 2
            self.pair_variance[name] = float(value)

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

    def _family_parts(self, entries, group, z, rho):
        i, j, n = self.i, self.j, self.n
        d, o = entries[:n], entries[n:]
        row = d + np.bincount(i, weights=o, minlength=n) + np.bincount(j, weights=o, minlength=n)
        block = np.bincount(group, weights=row)
        residual = np.bincount(group, weights=d * (z * z - 1))
        residual += np.bincount(group[i], weights=2 * o * (z[i] * z[j] - rho), minlength=len(block))
        return d, o, row, block, residual

    def empirical_variance(self, entries, group, z, rho, gaussian):
        """Replace Gaussian within-sibship variation by squared block residuals."""
        d, o, row, block, residual = self._family_parts(entries, group, z, rho)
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

    def sharing(self, observed, profile, family, z, raw, rho, labels, *, gaussian=True):
        """Carry the two response factors and the shared denominator through one covariance."""
        weights = observed["weights"]
        names = list(weights)
        scores = self.scores if self.contrast is None else [*self.scores, self.contrast]
        original = np.asarray(observed["standardized_trace_gram"])
        keys = observed["trace_labels"]
        # Collapse the unscaled numerators before forming any variance ratios.
        projection = np.zeros((len(names) + 1, len(keys)))
        projection[-1, -1] = 1
        local = []
        b, s = rdr_liability.derivatives(profile)
        response = {}
        for k, name in enumerate(names):
            operator = np.zeros_like(self.variance)
            for key, a in weights[name].items():
                operator += a * scores[labels.index(key)]
                projection[k, keys.index(key)] = a
            u = float(2 * operator[self.n :] @ (raw - 0.5))
            d = b if abs(u) < 1.0e-10 else (None if s is None else b + (s - b) * u)
            if d is None or not np.isfinite(d) or d <= 0:
                raise ValueError(f"No positive liability response for the {name} estimate")
            response[name] = float(d)
            local.append(operator)
        local.append(self.variance)
        cov = 2 * projection @ original @ projection.T
        method = "working"
        if gaussian:
            # Under the sibling working model all non-Gaussian fourth moments
            # are confined to a single sibship. Replace those blocks jointly,
            # including the phenotype denominator and both cross covariances.
            group = np.unique(family, return_inverse=True)[1]
            parts = [self._family_parts(op, group, z, rho) for op in local]
            diag, off, rows, blocks, errors = (np.stack(x) for x in zip(*parts))
            within = 2 * (
                (1 - rho) ** 2 * (diag @ diag.T + 2 * off @ off.T)
                + 2 * rho * (1 - rho) * (rows @ rows.T)
                + rho**2 * (blocks @ blocks.T)
            )
            outside = cov - within
            if np.linalg.eigvalsh(outside).min() >= -1.0e-5 * max(1.0e-16, np.max(cov.diagonal())):
                proposal = outside + errors @ errors.T
                if np.linalg.eigvalsh(proposal).min() > 0:
                    cov = proposal
                    method = "empirical_sibship"
        from .sharing import convert_sharing

        result = convert_sharing(observed, names, response, cov, method)
        if method == "empirical_sibship" and self.pair_variance:
            # Unprojected pure between-family scores use disjoint pairs.
            # This leading fourth-moment term only affects the between
            # entry. Never add it to a fitted IBD covariance.
            k = names.index("between")
            inc = sum(w * w * self.pair_variance[key] for key, w in weights["between"].items())
            proposal = cov.copy()
            proposal[k, k] += inc
            if np.isfinite(proposal).all() and np.linalg.eigvalsh(proposal).min() > 0:
                try:
                    updated = convert_sharing(
                        observed, names, response, proposal, "empirical_sibship_pairs"
                    )
                except ValueError:
                    pass
                else:
                    updated["pair_increment"] = float(inc)
                    updated["pair_terms"] = self.pair_variance
                    updated["sibship_only"] = result
                    return updated
            result["pair_warning"] = "Unstable empirical pair correction. Retained the sibship covariance."
        return result
