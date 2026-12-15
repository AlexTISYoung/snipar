"""Randomized moment equations for family-based SNP analyses.

The randomness here concerns matrix products, never the genotypes, roster,
IBD estimate, phenotype products, or choices of eligible pairs. Based on
randomized HE (Wu & Sankararaman, Bioinformatics 2018, bty253). See
docs/rdr_randomized.rst for family-block controls and limitations.
"""
from collections import Counter

import numpy as np
from scipy import sparse

from .rdr_snp_blocks import _operators
from .rdr_snp_fit import (
    RHO,
    add_reduced,
    family_layout,
    fixed_effects,
    sibling_pairs,
    solve_gmm,
    working_statistics,
)
from .rdr_snp_stream import _product, _read, _sibling, _slabs


def _power(layout, exponent):
    labels, _, group, counts = layout
    base = (1 - RHO) ** exponent
    extra = ((1 - RHO + RHO * counts) ** exponent - base) / counts
    n = len(group)
    f = sparse.csr_matrix((np.ones(n), (np.arange(n), group)), shape=(n, len(labels)))
    return (base * sparse.eye(n) + f @ sparse.diags(extra) @ f.T).tocsr()


def _support(layout, excluded):
    labels, _, group, _ = layout
    index = dict(zip(labels, range(len(labels))))
    pairs = {
        tuple(sorted((index[a], index[b]))) for a, b in excluded if a != b and a in index and b in index
    }
    keep = sparse.eye(len(labels), format="lil", dtype=bool)
    for a, b in pairs:
        keep[a, b] = keep[b, a] = True
    # Only evaluate the upper triangle once. Every family block, including
    # the diagonal and all within-family pairs, is in this mask.
    mask = sparse.triu(keep.tocsr()[group][:, group], format="coo")
    # SciPy can return an unsorted COO triangle. The diagonal entries
    # must follow the measured roster for the dense rowwise update.
    order = np.lexsort((mask.col, mask.row))
    return mask.row[order], mask.col[order], len(pairs)


def _symmetric(i, j, values, n):
    m = sparse.csr_matrix((values, (i, j)), shape=(n, n))
    return (m + sparse.triu(m, 1).T).tocsr()


def _probe_inner(a, b):
    return np.einsum("ij,ij->j", a, b)


class _Moments:
    """Products of a single feature block, never the full kernel."""

    def __init__(self, rhs, rows, cols):
        self.rhs = rhs
        self.action = np.zeros_like(rhs, dtype=float)
        self.rows, self.cols = rows, cols
        self.pairs = np.zeros(len(rows))
        self.diag = rows == cols
        self.off = np.flatnonzero(~self.diag)

    def add(self, m, constant=None):
        # Columns of m are standardized SNPs. The same sample mask and
        # denominator are used in the actions and the exact pair terms.
        if not np.isfinite(m).all():
            raise ValueError("Nonfinite features in randomized marker fit")
        if constant is not None:
            constant = np.asarray(constant, dtype=m.dtype)
            if constant.shape != (m.shape[1],) or not np.isfinite(constant).all():
                raise ValueError("Expected one finite reference dosage per marker")
            delta = m - constant
            if np.count_nonzero(delta) < 0.015 * delta.size:
                # Rare-allele carriers plus a rank-one centering correction.
                # A mean-imputed entry (m=0) is retained by delta=-constant.
                r = sparse.csr_matrix(delta)
                a = r.T @ self.rhs + constant[:, None] * self.rhs.sum(0, dtype=float)
                self.action += r @ a + constant @ a
                shift = r @ constant.astype(float) + 0.5 * (constant.astype(float) @ constant)
                self.pairs += shift[self.rows] + shift[self.cols]
                self.pairs += np.asarray(r[self.rows].multiply(r[self.cols]).sum(1, dtype=float)).ravel()
                return
        self.action += m @ (m.T @ self.rhs)
        # Limit temporary copies when a roster has large family blocks.
        batch = max(1, (1 << 20) // m.shape[1])
        self.pairs[self.diag] += np.einsum("ij,ij->i", m, m, dtype=np.float64)
        for start in range(0, len(self.off), batch):
            sl = self.off[start : start + batch]
            self.pairs[sl] += np.einsum("ij,ij->i", m[self.rows[sl]], m[self.cols[sl]], dtype=np.float64)

    def finish(self, count):
        self.action /= count
        self.pairs /= count
        return self.action, _symmetric(self.rows, self.cols, self.pairs, len(self.rhs))


class _StoredKernels:
    """Apply normalized K/Q in bounded slabs, in the measured family order."""

    def __init__(self, bins, order):
        self.bins = {name: (k, q) for name, k, q in bins}
        self.order = order
        # Read contiguous rows in file order. Permute only the thin right
        # sides and outputs, never a whole offspring-by-offspring matrix.
        self.perm = np.argsort(order)
        self.index = order[self.perm]
        self.width = max(1, min(512, (128 << 20) // (8 * len(order))))

    def _tile(self, source, rows, cols):
        if len(self.index) == len(source):
            return source[rows, cols]
        return source[np.ix_(self.index[rows], self.index[cols])]

    def _validate(self, source, rows, sl):
        if not np.isfinite(rows).all():
            raise ValueError("Nonfinite SNP matrix entries")
        # Compare each off-diagonal tile once. Comparing a whole row slab
        # against its transpose strides across the entire file per row.
        for j in range(0, sl.start + 1, self.width):
            col = slice(j, j + self.width)
            block = rows[:, col]
            mirror = block.T if j == sl.start else self._tile(source, col, sl).T
            if not np.array_equal(block, mirror) and not np.allclose(
                block, mirror, atol=1e-7, rtol=1e-6
            ):
                raise ValueError("Asymmetric SNP matrix")

    def apply(self, matrix, rhs, *, validate=False):
        # snp-grm writes symmetric column-major arrays. Take the contiguous
        # orientation and check its mirror on the first pass.
        source = matrix.T if matrix.flags.f_contiguous else matrix
        right = np.ascontiguousarray(rhs[self.perm])
        out = np.empty(rhs.shape, dtype=float)
        for first in range(0, len(self.index), self.width):
            sl = slice(first, first + self.width)
            rows = self._tile(source, sl, slice(None))
            if validate:
                self._validate(source, rows, sl)
            out[self.perm[sl]] = np.asarray(rows, dtype=rhs.dtype, order="C") @ right
        return out

    def moments(self, matrix, rhs, rows, cols):
        exact = matrix[self.order[rows], self.order[cols]].astype(float)
        return self.apply(matrix, rhs, validate=True), _symmetric(rows, cols, exact, len(self.order))


class RandomizedFit:
    """Accumulate bin-labelled marker blocks on a fixed measured roster.

    y, x, family and ibd=(K, anchor) are in *measured* input order. For
    each retained marker call add(name, X, Z) on the standardized genotype
    and observable transmission features (markers by measured participants).
    Form Z before dropping any unmeasured genotyped siblings. Use finish()
    exactly once. Supply fitted_se and a replay function to add sampling
    intervals under the fitted genomic covariance in a second scan. With
    use_matrices(), both stages use the saved normalized kernels instead.
    """

    def __init__(
        self,
        y,
        x,
        family,
        names,
        *,
        excluded=(),
        ibd=None,
        probes=128,
        seed=81721,
        between_only=False,
        precision="double",
        _orthogonal_check=False,
        fitted_se=None,
    ):
        self.names = tuple(names)
        if not self.names or len(set(names)) != len(self.names):
            raise ValueError("Expected distinct, nonempty SNP bin names")
        if probes < 16 or seed < 0:
            raise ValueError("Use at least 16 probes and a nonnegative seed")
        if precision not in ("double", "single"):
            raise ValueError("Choose double or single precision")
        self.dtype = np.float64 if precision == "double" else np.float32
        self.between_only = between_only
        self.sort = order = np.argsort(family, kind="stable")
        self.n = n = len(y)
        if (
            n < 3
            or np.shape(family) != (n,)
            or np.ndim(x) != 2
            or len(x) != n
            or np.shape(y) != (n,)
            or not np.isfinite(y).all()
            or not np.isfinite(x).all()
        ):
            raise ValueError("Expected complete, finite phenotype and covariate records")
        self.layout = layout = family_layout(np.asarray(family)[order])
        self.u, self.e, self.vp = fixed_effects(np.asarray(y)[order], np.asarray(x)[order])
        self.home, self.w, self.prec, self.ff = _operators(layout, n)
        self.root = _power(layout, 0.5)
        self.inv = _power(layout, -0.5)
        self.rows, self.cols, self.excluded = _support(layout, excluded)
        self.H = np.column_stack((self.u, self.w @ self.u))
        self.seed = seed
        self.check = _orthogonal_check
        if self.check:
            if n > 1024:
                raise ValueError("An exact basis is only supported for small tests")
            r = np.eye(n) * np.sqrt(n)
        else:
            # Probe sequence is unchanged if the number of probes increases.
            r = np.random.default_rng(seed).choice([-1.0, 1.0], size=(probes, n)).T
        self.probes = r.shape[1]
        self.lr = self.inv @ r
        self.wr = self.root @ r
        self.krhs = np.column_stack((self.lr, self.u, np.ones(n))).astype(self.dtype)
        self.qrhs = np.column_stack((self.lr, self.prec @ self.H, self.prec @ self.e)).astype(self.dtype)
        self.ibd = ibd
        self.count = Counter()
        self.matrices = None
        self.X = {}
        self.Z = {}
        self.done = False
        self.traces = None
        if fitted_se is not None:
            from .rdr_snp_rhe_cov import FittedTraces

            self.traces = FittedTraces(self, *fitted_se)
            self.krhs = np.column_stack((self.krhs, self.traces.krhs)).astype(self.dtype, copy=False)
            self.qrhs = np.column_stack((self.qrhs, self.prec @ self.traces.qrhs)).astype(
                self.dtype, copy=False
            )

    def use_matrices(self, bins, counts, keep):
        """Select measured offspring from an intact snp-grm bundle."""
        if self.done or self.count or self.matrices is not None:
            raise ValueError("Choose either marker blocks or stored SNP matrices before fitting")
        if tuple(name for name, _, _ in bins) != self.names or set(counts) != set(self.names):
            raise ValueError("SNP matrices do not match the requested bins")
        keep = np.asarray(keep)
        if (keep.shape != (self.n,) or not np.issubdtype(keep.dtype, np.integer)
                or keep.min() < 0 or len(np.unique(keep)) != self.n):
            raise ValueError("Invalid measured offspring indices")
        for name, k, q in bins:
            if (k.ndim != 2 or k.shape != q.shape or k.shape[0] != k.shape[1]
                    or k.shape[0] <= keep.max() or k.dtype.kind != "f" or q.dtype.kind != "f"
                    or counts[name] <= 0):
                raise ValueError(f"Invalid stored SNP matrices for bin {name}")
        self.matrices = _StoredKernels(bins, keep[self.sort])
        self.count.update(counts)

    def add(self, name, x, z, *, major=None):
        if self.done:
            raise RuntimeError("The marker fit has already finished")
        if self.matrices is not None:
            raise ValueError("Cannot add markers to a stored-matrix fit")
        if name not in self.names:
            raise ValueError(f"Unknown marker bin {name}")
        if np.ndim(x) != 2 or np.shape(x) != np.shape(z) or np.shape(x)[1] != self.n or not len(x):
            raise ValueError("Expected nonempty markers by measured offspring")
        if self.traces is not None:
            from .rdr_snp_rhe_cov import checksum

            self.traces.checksum = checksum(self.traces.checksum, name, x, z)
        if name not in self.X:
            self.X[name] = _Moments(self.krhs, self.rows, self.cols)
            self.Z[name] = _Moments(self.qrhs, self.rows, self.cols)
        for store, source, base in ((self.X, x, major), (self.Z, z, np.zeros(len(z)))):
            m = np.asarray(source).T[self.sort].astype(self.dtype, copy=False)
            store[name].add(m, base)
        self.count[name] += len(x)

    def _anchor(self):
        """Only IBD rows are read. Both IBD self-products remain exact."""
        kin, score = self.ibd
        n, p = self.n, self.probes
        if kin.shape != (n, n) or score.shape != (n, n):
            raise ValueError("Supply the IBD kernel and score in measured roster order")
        # Read the optional external IBD matrices in family-aligned row slabs.
        k = np.empty(self.krhs.shape)
        a = np.empty(self.qrhs.shape)
        rhs = np.column_stack((self.wr, self.H, self.e))
        if self.traces is not None:
            rhs = np.column_stack((rhs, self.traces.qrhs))
        d00 = g00 = 0.0
        i, j = self.sort[self.rows], self.sort[self.cols]
        if hasattr(score, "products"):
            from .rdr_snp_rhe_cov import _apply

            original = np.empty_like(rhs)
            original[self.sort] = rhs
            result, masked, d00, g00 = score.products(original, i, j, RHO)
            a = result[self.sort]
            k = _apply(kin, self.sort, self.krhs)
        elif all(sparse.issparse(v) and v.nnz < 0.04 * n * n for v in (kin, score)):
            for v in (kin, score):
                if not np.isfinite(v.data).all() or abs(v - v.T).max() > 1.0e-7:
                    raise ValueError("Expected finite, symmetric IBD matrices")
            v, b = (matrix[self.sort][:, self.sort].tocsr() for matrix in (kin, score))
            k = v @ self.krhs
            a = b @ rhs
            d00 = _product(v, b)
            g00 = _product(b, self.w @ b @ self.w)
        else:
            for sl in _slabs(self.layout[3], max(192, int(max(self.layout[3])))):
                v = _read(kin, self.sort, sl, True)
                b = _read(score, self.sort, sl, True)
                k[sl] = v @ self.krhs
                a[sl] = b @ rhs
                d00 += _product(v, b)
                g00 += _product(b, self.w[sl, sl] @ (self.w @ b.T).T)

        def keep(source):
            return _symmetric(self.rows, self.cols, np.asarray(source[i, j]).reshape(-1), n)

        ke = keep(kin)
        ae = _symmetric(self.rows, self.cols, masked, n) if hasattr(score, "products") else keep(score)
        if self.traces is not None:
            k = self.traces.take_k("residual_ibd", k)
            a = self.traces.take_a("ibd_anchor", a)
        projected, offk = self._off_kin(k, ke)
        offa = self.root @ (a[:, :p] - ae @ self.wr)
        return (
            (ke, k[:, p:-1], k[:, -1], offk, projected),
            (ae, a[:, p:-1], self.e @ a[:, -1], offa),
            d00,
            g00,
        )

    def _masked_projection(self, exact, ku):
        u = self.u
        h = ku - 0.5 * u @ (u.T @ ku)
        i, j = self.rows, self.cols
        low = np.einsum("ij,ij->i", h[i], u[j]) + np.einsum("ij,ij->i", u[i], h[j])
        return exact - _symmetric(i, j, low, self.n)

    def _off_kin(self, k, exact):
        # Sketch P K P directly. Otherwise a large ancestry axis can add
        # Monte Carlo error even when fixed effects remove it exactly.
        p, u = self.probes, self.u
        ku = k[:, p:-1]
        h = ku - 0.5 * u @ (u.T @ ku)
        projected = self._masked_projection(exact, ku)
        action = k[:, :p] - h @ (u.T @ self.lr) - u @ (h.T @ self.lr)
        return projected, self.inv @ (action - projected @ self.lr)

    def _terms(self):
        # Each term carries its exact entries on the family mask, its actions
        # on fixed effects and the phenotype, and its between-family products.
        kernels, scores = [], []
        knames, snames = [], []
        n, p = self.n, self.probes
        pairs = sibling_pairs(self.layout)
        siblings = bool(pairs.shape[1])

        def block(name, matrix):
            scores.append((matrix, matrix @ self.H, self.e @ (matrix @ self.e), None))
            snames.append(name)

        if self.ibd is not None:
            k, a, self.kk, self.gg = self._anchor()
            kernels.append(k)
            scores.append(a)
            knames.append("residual_ibd")
            snames.append("ibd_anchor")
        for name in self.names:
            if self.matrices is None:
                k, ke = self.X.pop(name).finish(self.count[name])
                q, qe = self.Z.pop(name).finish(self.count[name])
            else:
                # The builder already divided each matrix by its own marker count.
                kin, score = self.matrices.bins[name]
                k, ke = self.matrices.moments(kin, self.krhs, self.rows, self.cols)
                q, qe = self.matrices.moments(score, self.qrhs, self.rows, self.cols)
            if self.traces is not None:
                k = self.traces.take_k("snp:" + name, k)
            projected, offk = self._off_kin(k, ke)
            kernels.append((ke, k[:, p:-1], k[:, -1], offk, projected))
            knames.append("snp:" + name)
            # Q has zero weight everywhere on the family mask. Subtract
            # the *full* masked Q before applying the family precision.
            q -= qe @ self.qrhs
            if self.traces is not None:
                q = self.traces.take_a("between:" + name, q, qe)
            offq = self.inv @ q[:, :p]
            bh = self.prec @ q[:, p:-1]
            obs = self.e @ (self.prec @ q[:, -1])
            scores.append((None, bh, obs, offq))
            snames.append("between:" + name)
            if siblings and not self.between_only:
                block("sibling:" + name, _sibling(ke, np.arange(n), pairs, n))
        self.ngen = len(kernels)
        ident = sparse.eye(n, format="csr")
        kernels.append((ident, self.u, np.ones(n), None, None))
        knames.append("individual_residual")
        block("individual_residual", self.prec)
        if siblings:
            kernels.append((self.home, self.home @ self.u, self.home @ np.ones(n), None, None))
            knames.append("sibship")
            block("sibship", self.ff)
        self.kernel_names, self.score_names = knames, snames
        self.pairs = pairs.shape[1]
        return kernels, scores

    def _equations(self, *, binary=False):
        if self.done:
            raise RuntimeError("The marker fit has already finished")
        if any(self.count[name] == 0 for name in self.names):
            raise ValueError("No retained markers in a requested bin")
        self.done = True
        kernels, scores = self._terms()
        b, k, r = len(scores), len(kernels), self.probes
        d = np.zeros((b, k))
        g = np.zeros((b, b))
        rd = np.zeros((b, k, r))
        rg = np.zeros((b, b, r))
        num = np.array([a[2] for a in scores])
        scales = np.array(
            [(a.diagonal().sum() - ones.mean()) / self.n for a, _, ones, _, _ in kernels[: self.ngen]]
        )
        if not (np.isfinite(scales).all() and (scales > 0).all()):
            raise ArithmeticError("Nonpositive centered genetic kernel scale")
        w, u = self.w, self.u
        for i, (a, _, _, ar) in enumerate(scores):
            for j, (v, _, _, vr, projected) in enumerate(kernels):
                if i == j == 0 and self.ibd is not None:
                    d[i, j] = self.kk
                    continue
                if a is not None:
                    d[i, j] = _product(a, projected if ar is not None and vr is not None else v)
                if ar is not None and vr is not None:
                    rd[i, j] = _probe_inner(ar, vr)
            waw = (w @ a @ w).tocsr() if a is not None else None
            for j, (v, _, _, vr) in enumerate(scores[: i + 1]):
                if i == j == 0 and self.ibd is not None:
                    g[i, j] = self.gg
                    continue
                if waw is not None and v is not None:
                    g[i, j] = g[j, i] = _product(waw, v)
                if ar is not None and vr is not None:
                    rg[i, j] = rg[j, i] = _probe_inner(ar, vr)
        # Project both sides exactly. The random vectors enter only the
        # off-mask trace products above.
        ku = np.stack([x[1] for x in kernels])
        bh = np.stack([x[1] for x in scores])
        p = u.shape[1]
        bu = bh[:, :, :p]
        if binary:
            # Sibling entries and fixed-effect actions are already exact.
            # No additional scan, dense relationship matrix or probes.
            from .rdr_liability_markers import SiblingResponse

            blocks = SiblingResponse(sibling_pairs(self.layout), b, self.ngen)
            blocks.slab(slice(0, self.n), [term[0] for term in kernels])
            for index, (local, _, _, _) in enumerate(scores):
                if local is not None:
                    blocks.score(index, local)
            self.sibling_response = blocks.finish(scales, self.ibd is not None, u, bu)
        correction = -2 * np.einsum("aip,bip->ab", bu, ku)
        correction += np.einsum("apq,bqp->ab", u.T @ bu, u.T @ ku)
        for i, (_, _, _, ar) in enumerate(scores):
            if ar is not None:
                # The projected kernel was already applied above.
                start = int(i == 0 and self.ibd is not None)
                correction[i, start : self.ngen] = 0.0
        d += correction
        d[:, : self.ngen] /= scales
        rd[:, : self.ngen] /= scales[:, None]
        c = np.block([[u.T @ (w @ u), -np.eye(p)], [-np.eye(p), np.zeros((p, p))]])
        bc = bh @ c
        small = c @ (self.H.T @ bh)
        for i in range(b):
            wb = w @ bh[i]
            for j in range(i + 1):
                g[i, j] += 2 * _product(wb, bc[j]) + _product(small[i], small[j].T)
                g[j, i] = g[i, j]
        self.scales = scales
        if self.traces is not None:
            self.traces.prepare(kernels, scores)
        return num, d, g, rd, rg

    def finish(
        self, common=(), also_snp_only=False, *, rare=(), replay=None, reweight=False, liability=None
    ):
        """Return estimates, working covariance and *numerical* uncertainty.

        The probe-batch calculation measures only integration error and
        never leaves participants out of a fit. It does not correct for a
        poorly identified or misspecified covariance model.
        """
        if self.matrices is not None and replay is not None:
            raise ValueError("Stored matrices do not use marker replay")
        if self.matrices is None and (self.traces is None) != (replay is None):
            raise ValueError("Supply a replay callback for a two-scan fitted SE analysis")
        if reweight and self.traces is None:
            raise ValueError("Fitted score weights require fitted SEs")
        common = list(common)
        if len(set(common)) != len(common) or not set(common) <= set(self.names):
            raise ValueError("Choose distinct common-marker bins from the requested bins")
        rare = list(rare)
        if len(set(rare)) != len(rare) or not set(rare) <= set(self.names) - set(common):
            raise ValueError("Use distinct rare-marker bins disjoint from common-marker bins")
        if also_snp_only and self.ibd is None:
            raise ValueError("The reduced estimator requires a joint fit")
        num, d, g, rd, rg = self._equations(binary=liability is not None)
        names = self.kernel_names

        def fit(response, gram):
            active = gram.diagonal() > 0
            if not active.any():
                raise ArithmeticError("No estimable score")
            try:
                v, audit = solve_gmm(gram[np.ix_(active, active)], response[active], num[active])
            except ArithmeticError as exc:
                raise ArithmeticError(f"{exc}. Inspect the exact design and increase --probes") from exc
            out = dict(zip(names[: self.ngen], v[: self.ngen] / self.vp))
            out["snp_sum"] = sum(out["snp:" + n] for n in self.names)
            if common:
                out["common_snp"] = sum(out["snp:" + n] for n in common)
            if rare:
                out["rare_snp"] = sum(out["snp:" + n] for n in rare)
            if self.ibd is not None:
                out["total"] = out["snp_sum"] + out["residual_ibd"]
            audit.update(
                response=response.tolist(),
                working_gram=gram.tolist(),
                numerators=num.tolist(),
                kernel_names=names,
                score_names=self.score_names,
                vp=self.vp,
                n=self.n,
                variance_components=dict(zip(names, v)),
            )
            if also_snp_only:
                add_reduced(out, audit, common)
                if rare:
                    out["snp_only_rare"] = sum(out["snp_only:" + n] for n in rare)
            if liability is not None:
                from .rdr_liability_markers import prepare

                audit["scales"] = dict(zip(names, self.scales))
                prepare(audit, liability, self.sibling_response, also_snp_only)
            return out, audit

        h, qc = fit(d + rd.mean(axis=2), g + rg.mean(axis=2))
        rows, vc, corr = working_statistics(h, qc, common, rare=rare)
        transformed = None
        if liability is not None:
            from .rdr_liability_markers import transform_rows, heads

            transformed = transform_rows(qc, rows, h, vc, common, rare)

        def points(estimates, audit):
            raw = [estimates[k] for k in h]
            if transformed is None:
                return np.asarray(raw)
            info = audit["liability"]
            if "inverse_response" not in info:
                raise ArithmeticError("Unstable liability response for a probe group. Increase --probes")
            maps = heads(info, common, rare)
            observed = [estimates[k] for k in info["parameters"]]
            return np.r_[raw, np.vstack([maps[k] for k in h]) @ observed]

        if self.check:
            count = len(h) * (2 if transformed is not None else 1)
            mc = np.zeros((count, count))
            groups = 0
        else:
            groups = min(16, self.probes // 2)
            # Unequal groups avoid a two-group error estimate when the
            # probe count has few divisors. Group pseudo-values approximate
            # independent averages with variance proportional to 1/size.
            fractions, pseudo = [], []
            full = points(h, qc)
            for sel in np.array_split(np.arange(self.probes), groups):

                def without(z):
                    return (z.sum(2) - z[:, :, sel].sum(2)) / (self.probes - len(sel))

                alt = points(*fit(d + without(rd), g + without(rg)))
                fraction = len(sel) / self.probes
                fractions.append(fraction)
                pseudo.append((full - (1 - fraction) * alt) / fraction)
            delta = np.asarray(pseudo) - np.average(pseudo, axis=0, weights=fractions)
            mc = (delta.T * fractions) @ delta / (groups - 1)
        if transformed is not None:
            numerical = mc[len(h) :, len(h) :]
            qc["liability_covariance"] = transformed.tolist()
            qc["liability_numerical_covariance"] = numerical.tolist()
            mc = mc[: len(h), : len(h)]
            for row, err in zip(rows, np.sqrt(np.maximum(0.0, np.diag(numerical)))):
                row["liability_numerical_se"] = float(err)
        for row, err in zip(rows, np.sqrt(np.maximum(np.diag(mc), 0.0))):
            row["numerical_se"] = float(err)
            row["numerical_over_sampling"] = float(err / row["se"]) if row["se"] else None
        qc.update(
            backend="randomized_family_blocks",
            probes=self.probes,
            probe_seed=self.seed,
            probe_groups=groups,
            marker_counts=dict(self.count),
            sibling_pairs=self.pairs,
            exact_upper_pairs=len(self.rows),
            families=len(self.layout[0]),
            excluded_distinct_family_pairs=self.excluded,
            scales=dict(zip(names, self.scales)),
            precision=np.dtype(self.dtype).name,
            working_rows=rows,
            working_covariance=vc.tolist(),
            numerical_covariance=mc.tolist(),
            comparison="exact_basis" if self.check else "independent_probe_groups",
        )
        if self.traces is not None:
            qc["fitted_component_se"] = self.traces.inference(h, qc, common, rare, replay, reweight)
        if self.matrices is not None:
            qc.update(input_mode="matrices", marker_scans=0, matrix_passes=2 if self.traces else 1)
        return h, qc
