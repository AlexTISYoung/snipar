"""Exact row-slab evaluation of SNP and SNP + IBD score equations.

Only a family-aligned set of rows of each measured kernel is in the dense
workspace. No n-by-n projected scores or reordered SNP copies are written.
An optional native IBD anchor is computed upstream and supplied in measured
order. The tile budget excludes its construction, inputs, sparse matrices,
O(n p) corrections and O(n m) trace-probe vectors.
"""
import numpy as np
from scipy import sparse
from scipy.optimize import nnls

from .rdr_snp_blocks import _operators
from .rdr_snp_fit import RHO, family_layout, fixed_effects, sibling_pairs, solve_gmm


def _product(a, b):
    if sparse.issparse(a):
        if sparse.issparse(b):
            return float(a.multiply(b).sum())
        coo = a.tocoo()
        return float(coo.data @ b[coo.row, coo.col])
    if sparse.issparse(b):
        return _product(b, a)
    return float(np.einsum("ij,ij->", a, b))


def _slabs(counts, width):
    start = stop = 0
    for size in counts:
        if size > width:
            raise ValueError("Increase --tile-mib to accommodate the largest measured sibship")
        if stop + size > start + width:
            yield slice(start, stop)
            start = stop
        stop += int(size)
    yield slice(start, stop)


def phenotype_nnls(raw, rhs, vp, scales):
    """Fit the auxiliary variance model from projected kernel products."""
    sd = np.sqrt(np.diag(raw))
    if not (np.isfinite(sd).all() and (sd > 0).all()):
        raise ArithmeticError("Nonpositive covariance kernel norm")
    val, vec = np.linalg.eigh(raw / np.outer(sd, sd))
    use = val > 1.0e-10 * val[-1]
    if not np.all(use):
        raise ArithmeticError("Unidentified phenotype covariance kernels")
    sol = nnls(np.sqrt(val)[:, None] * vec.T, vec.T @ (rhs / sd / vp) / np.sqrt(val))[0] / sd
    sol[: len(scales)] *= scales
    return sol


def _read(source, order, sl, validate):
    """Read float64 rows without a full matrix copy, including for sparse IBD."""

    def take(transpose):
        x = source.T if transpose else source
        if sparse.issparse(x):
            return x[order[sl]].tocsr()[:, order].toarray().astype(float, copy=False)
        return np.asarray(x[np.ix_(order[sl], order)], dtype=float, order="C")

    rows = take(False)
    if validate:
        if not np.isfinite(rows).all():
            raise ValueError("Nonfinite genotype kernel")
        if not np.allclose(rows, take(True), atol=1.0e-7, rtol=1.0e-6):
            raise ValueError("Asymmetric genotype/score kernel")
    return rows


def _sibling(k, order, pairs, n, distance_basis=None):
    i, j = pairs
    first, second = order[i], order[j]
    get = lambda a, b: np.asarray(k[a, b], dtype=float).reshape(-1)
    distance = 0.5 * (get(first, first) + get(second, second)) - get(first, second)
    if distance_basis is None:
        centered = distance - distance.mean()
    else:
        centered = distance - distance_basis @ (distance_basis.T @ distance)
    weights = 0.5 * centered
    ii = np.r_[i, j, i, j]
    jj = np.r_[i, j, j, i]
    return sparse.csr_matrix((np.r_[weights, weights, -weights, -weights], (ii, jj)), shape=(n, n))


def variance_basis(x, pairs, columns):
    """Nonnegative diagonal weights spanning an affine residual variance.

    Graded or discrete family backgrounds are admissible. Each column is
    rescaled to [0,1]. A shared divisor keeps their sum at most one.
    The first column is the remaining mass. This changes the basis of the
    point equations only. The positive fit for SEs uses the resulting cone.
    """
    columns = tuple(columns)
    if len(set(columns)) != len(columns) or any(k < 0 or k >= x.shape[1] for k in columns):
        raise ValueError("Invalid residual-variance columns")
    a = np.array(x[:, list(columns)], dtype=float)
    i, j = pairs
    if not np.allclose(a[i], a[j], rtol=0.0, atol=1.0e-10):
        raise ValueError("Variance covariates must be constant within each measured sibship")
    low = a.min(axis=0)
    span = a.max(axis=0) - low
    if (span <= 0.0).any() or not np.isfinite(a).all():
        raise ValueError("A variance covariate is constant or nonfinite")
    scaled = (a - low) / span
    mass = float(np.max(scaled.sum(axis=1)))
    scaled /= mass
    weights = np.column_stack((np.maximum(1.0 - scaled.sum(axis=1), 0.0), scaled))
    if np.linalg.matrix_rank(weights) != len(columns) + 1:
        raise ValueError("Linearly dependent variance covariates. Omit a reference category.")
    return weights, dict(
        columns=[int(j) for j in columns], minimum=low.tolist(), span=span.tolist(), divisor=mass
    )


class SlabFit:
    """Row iterator and low-rank fixed-effect corrections shared by both passes."""

    def __init__(
        self,
        y,
        x,
        family,
        bins,
        order,
        excluded,
        ibd,
        between_only,
        tile_bytes,
        distance_columns,
        variance_columns=(),
    ):
        self.n = n = len(y)
        self.sort = np.argsort(family, kind="stable")
        xs = np.asarray(x)[self.sort]
        self.u, self.e, self.vp = fixed_effects(np.asarray(y)[self.sort], xs)
        names, starts, codes, counts = self.layout = family_layout(np.asarray(family)[self.sort])
        self.families = len(names)
        self.pairs = pairs = sibling_pairs(self.layout)
        siblings = pairs.shape[1] > 0
        self.kin, self.anchor = ibd if ibd is not None else (None, None)
        self.bins = bins
        self.order = np.asarray(order)[self.sort]
        if (
            not np.issubdtype(self.order.dtype, np.integer)
            or np.any(self.order < 0)
            or len(np.unique(self.order)) != n
        ):
            raise ValueError("Invalid or repeated measured indices for the SNP matrices")
        for _, k, q in bins:
            if (
                k.ndim != 2
                or k.shape != q.shape
                or k.shape[0] != k.shape[1]
                or k.shape[0] <= self.order.max()
            ):
                raise ValueError("Invalid SNP matrices or measured indices")
        if ibd is not None and (self.kin.shape != (n, n) or self.anchor.shape != (n, n)):
            raise ValueError("IBD anchor and IBD kernel must follow the measured roster")
        # Allow room for K, Q, W^-1 Q W^-1, plus validation, gathered
        # slabs, sparse-matrix products and temporary BLAS arrays.
        self.row_bytes = 8 * n * (3 * len(bins) + 3 * int(ibd is not None) + 12)
        self.width = min(n, tile_bytes // self.row_bytes)
        self.slices = list(_slabs(counts, self.width))
        self.home, self.w, self.prec, self.ff = _operators(self.layout, n)
        self.ident = sparse.eye(n, format="csr")
        m = {label: j for j, label in enumerate(names)}
        self.excluded = {tuple(sorted((m[a], m[b]))) for a, b in excluded if a != b and a in m and b in m}
        stop = starts + counts
        masks = [[slice(start, end)] for start, end in zip(starts, stop)]
        for a, b in self.excluded:
            masks[a].append(slice(starts[b], stop[b]))
            masks[b].append(slice(starts[a], stop[a]))
        self.mask = []
        for sl in self.slices:
            self.mask.append(
                [
                    (slice(starts[j] - sl.start, stop[j] - sl.start), masks[j])
                    for j in range(codes[sl.start], codes[sl.stop - 1] + 1)
                ]
            )
        self.kernel_names = (["residual_ibd"] if ibd is not None else []) + [
            "snp:" + row[0] for row in bins
        ]
        self.ngen = len(self.kernel_names)
        self.variance_spec = None
        self.variance_extra = []
        self.block_kernels = [self.ident] + ([self.home] if siblings else [])
        self.kernel_names += ["individual_residual"] + (["sibship"] if siblings else [])
        if variance_columns:
            weights, self.variance_spec = variance_basis(xs, pairs, variance_columns)
            self.block_kernels[0] = sparse.diags(weights[:, 0], format="csr")
            for j, name in enumerate(variance_columns):
                d = sparse.diags(weights[:, j + 1], format="csr")
                self.variance_extra.append((f"variance:{name}", d))
                self.block_kernels.append(d)
                self.kernel_names.append(f"variance:{name}")
        self.score_names = ["ibd_anchor"] if ibd is not None else []
        self.blocks = {}
        distance_basis = None
        if distance_columns:
            if between_only or not siblings:
                raise ValueError("Distance adjustment needs within-sibship SNP comparisons")
            a, b = pairs
            basis = xs[:, list(distance_columns)]
            if not np.allclose(basis[a], basis[b], rtol=0.0, atol=1.0e-10):
                raise ValueError("Distance covariates must be constant within each measured sibship")
            distance_basis, sd, _ = np.linalg.svd(
                np.column_stack((np.ones(len(a)), basis[a])), full_matrices=False
            )
            r = int(sum(sd > sd[0] * np.finfo(float).eps * max(len(a), len(distance_columns) + 1)))
            if r >= len(a):
                raise ValueError("Distance covariates exhaust the sibling comparisons")
            distance_basis = distance_basis[:, :r]
        self.distance_rank = int(distance_basis.shape[1]) if distance_basis is not None else 0
        for name, k, _ in bins:
            self.score_names.append("between:" + name)
            if siblings and not between_only:
                self.blocks[len(self.score_names)] = _sibling(k, self.order, pairs, n, distance_basis)
                self.score_names.append("sibling:" + name)
        self.blocks[len(self.score_names)] = self.prec
        self.score_names.append("individual_residual")
        if siblings:
            self.blocks[len(self.score_names)] = self.ff
            self.score_names.append("sibship")
        # Retain the ordinary individual and sibship scores so their
        # linear combination still measures the phenotype denominator.
        for name, d in self.variance_extra:
            self.blocks[len(self.score_names)] = d
            self.score_names.append(name)
        self.wa = {i: (self.w @ a @ self.w).tocsr() for i, a in self.blocks.items()}

    def kernels(self, sl, validate=False):
        result = [_read(self.kin, self.sort, sl, validate)] if self.kin is not None else []
        result.extend(_read(k, self.order, sl, validate) for _, k, _ in self.bins)
        result.extend(a[sl] for a in self.block_kernels)
        return result

    def scores(self, index, validate=False):
        """Yield rows of B and W B W. No family is split across slabs."""
        sl = self.slices[index]
        if self.anchor is not None:
            a = _read(self.anchor, self.sort, sl, validate)
            yield a, self.w[sl, sl] @ (self.w @ a.T).T if validate else None
        j = int(self.anchor is not None)
        for _, _, q in self.bins:
            raw = _read(q, self.order, sl, validate)
            for rows, columns in self.mask[index]:
                for cols in columns:
                    raw[rows, cols] = 0.0
            a = self.prec[sl, sl] @ (self.prec @ raw.T).T
            yield a, raw
            j += 1
            if j in self.blocks and self.score_names[j].startswith("sibling:"):
                yield self.blocks[j][sl], self.wa[j][sl]
                j += 1
        for i in range(j, len(self.score_names)):
            yield self.blocks[i][sl], self.wa[i][sl]

    def equations(self, phenotype_covariance, *, residuals=None, sibling_response=False):
        """Optionally collect multi-trait products in the same two matrix reads."""
        u, e, n, w = self.u, self.e, self.n, self.w
        p = u.shape[1]
        m, k = len(self.score_names), len(self.kernel_names)
        # P W P = W + H C H'. This applies whether or not covariates
        # vary between members of a sibship.
        wu = w @ u
        H = np.column_stack((u, wu))
        C = np.block([[u.T @ wu, -np.eye(p)], [-np.eye(p), np.zeros((p, p))]])
        bh = np.empty((m, n, 2 * p))
        ku = np.empty((k, n, p))
        gram = np.zeros((m, m))
        d = np.zeros((m, k))
        obs = np.zeros(m)
        if sibling_response:
            from .rdr_liability_markers import SiblingResponse

            response_blocks = SiblingResponse(self.pairs, m, self.ngen)
        scales = np.zeros(self.ngen)
        raw = np.zeros((k, k))
        rhs = np.zeros(k)
        if residuals is not None:
            t = residuals.shape[1]
            self.score_products = np.zeros((m, t, t))
            self.kernel_products = np.zeros((k, t, t))
        for b, sl in enumerate(self.slices):
            kernels = self.kernels(sl, validate=True)
            if sibling_response:
                response_blocks.slab(sl, kernels)
            for j, a in enumerate(kernels):
                ku[j, sl] = a @ u
                if residuals is not None:
                    self.kernel_products[j] += residuals[sl].T @ (a @ residuals)
                if j < self.ngen:
                    scales[j] += np.trace(a[:, sl]) / n - np.sum(a, dtype=float) / (n * n)
                if phenotype_covariance:
                    rhs[j] += e[sl] @ (a @ e)
                    for l in range(j + 1):
                        raw[j, l] += _product(a, kernels[l])
            weighted = []
            for i, (a, waw) in enumerate(self.scores(b, validate=True)):
                if sibling_response:
                    response_blocks.score(i, a)
                bh[i, sl] = a @ H
                if residuals is not None:
                    self.score_products[i] += residuals[sl].T @ (a @ residuals)
                obs[i] += e[sl] @ (a @ e)
                for j, v in enumerate(kernels):
                    d[i, j] += _product(a, v)
                weighted.append(waw)
                for j, v in enumerate(weighted):
                    gram[i, j] += _product(a, v)
            del weighted, kernels, a, waw
        if not (np.isfinite(scales).all() and (scales > 0).all()):
            raise ValueError("Nonpositive centered scale for a requested genetic kernel")
        # Each raw response is tr(B K). The correction accounts for P on both sides.
        bu = bh[:, :, :p]
        d -= 2 * np.einsum("aip,bip->ab", bu, ku)
        d += np.einsum("apq,bqp->ab", u.T @ bu, u.T @ ku)
        d[:, : self.ngen] /= scales
        bc = bh @ C
        reduced = C @ (H.T @ bh)
        for i in range(m):
            wbi = w @ bh[i]
            for j in range(i + 1):
                gram[i, j] += 2 * _product(wbi, bc[j]) + _product(reduced[i], reduced[j].T)
                gram[j, i] = gram[i, j]
        self.scales = scales
        if sibling_response:
            self.sibling_response = response_blocks.finish(scales, self.kin is not None, u, bu)
        if phenotype_covariance:
            # Nonnegative least squares of residual products on P K P.
            # The fit determines only the SEs. Point estimates stay signed.
            raw += np.tril(raw, -1).T
            raw -= 2 * np.einsum("aip,bip->ab", ku, ku)
            raw += np.einsum("apq,bqp->ab", u.T @ ku, u.T @ ku)
            self.phenotype_fit = phenotype_nnls(raw, rhs, self.vp, scales)
            if residuals is not None:
                scale = np.r_[scales, np.ones(k - self.ngen)]
                self.kernel_gram = raw / np.outer(scale, scale)
                self.kernel_products /= scale[:, None, None]
        else:
            self.phenotype_fit = None
        return obs, d, gram

    def covariance_times(self, v, theta):
        factors = theta[: self.ngen] / self.scales
        out = np.zeros_like(v, dtype=float)
        for op, value in zip(self.block_kernels, theta[self.ngen :], strict=True):
            if value:
                out += value * (op @ v)
        for sl in self.slices:
            total = np.zeros((sl.stop - sl.start, self.n))
            for a, b in zip(self.kernels(sl)[: self.ngen], factors):
                if b:
                    total += b * a
            out[sl] += total @ v
        return out

    def scores_times(self, v, active, weights):
        v = v - self.u @ (self.u.T @ v)
        out = np.zeros((len(weights), self.n, v.shape[1]))
        for b, sl in enumerate(self.slices):
            # Combine rows before applying multiple probe vectors.
            operators = np.zeros((len(weights), sl.stop - sl.start, self.n))
            j = 0
            for i, (a, _) in enumerate(self.scores(b)):
                if j >= len(active) or i != active[j]:
                    continue
                if sparse.issparse(a):
                    s = a.tocoo()
                    for h, coeff in enumerate(weights[:, j]):
                        operators[h, s.row, s.col] += coeff * s.data
                else:
                    for h, coeff in enumerate(weights[:, j]):
                        operators[h] += coeff * a
                j += 1
            out[:, sl] = operators @ v
            del operators
        out -= self.u @ (self.u.T @ out)
        return out


def estimate(
    y,
    x,
    family,
    bins,
    order,
    excluded,
    common,
    ibd,
    between_only,
    ibd_anchor_h2,
    fitted_se,
    tile_bytes,
    covariance_fit="scores",
    fitted_total=False,
    distance_columns=(),
    also_snp_only=False,
    variance_columns=(),
    reweight=False,
    probe_buffer_mib=2048,
    liability=None,
):
    session = SlabFit(
        y,
        x,
        family,
        bins,
        order,
        excluded,
        ibd,
        between_only,
        tile_bytes,
        distance_columns,
        variance_columns,
    )
    num, d, gram = session.equations(covariance_fit == "phenotype", sibling_response=liability is not None)
    if ibd_anchor_h2 is not None:
        if not np.isclose(num[0] / session.vp, ibd_anchor_h2, atol=2.0e-5, rtol=2.0e-5):
            raise ValueError("The IBD influence and supplied converged estimate disagree")
        num[0] = ibd_anchor_h2 * session.vp
    active = np.diag(gram) > 0
    names = session.kernel_names
    if not active.any():
        raise ArithmeticError("No nonzero segregation or nuisance score available")
    try:
        coef, qc = solve_gmm(gram[np.ix_(active, active)], d[active], num[active])
    except ArithmeticError as exc:
        raise ArithmeticError(f"{exc}. Requested kernels include {', '.join(names)}") from exc
    h = dict(zip(names[: session.ngen], coef[: session.ngen] / session.vp))
    h["snp_sum"] = sum(h["snp:" + b[0]] for b in bins)
    if common:
        h["common_snp"] = sum(h["snp:" + name] for name in common)
    if ibd is not None:
        h["total"] = h["snp_sum"] + h["residual_ibd"]
    qc.update(
        n=session.n,
        vp=session.vp,
        families=session.families,
        sibling_pairs=session.pairs.shape[1],
        excluded_distinct_family_pairs=len(session.excluded),
        covariate_rank=session.u.shape[1],
        scales=dict(zip(names, session.scales)),
        score_names=session.score_names,
        kernel_names=names,
        zero_score_directions=[label for label, ok in zip(session.score_names, active) if not ok],
        numerators=num.tolist(),
        response=d.tolist(),
        working_gram=gram.tolist(),
        variance_components=dict(zip(names, coef)),
        backend="family_aligned_slabs",
        tile_bytes=tile_bytes,
        tile_rows=session.width,
        tiles=len(session.slices),
        distance_adjustment_rank=session.distance_rank,
        variance_basis=session.variance_spec,
    )
    if also_snp_only:
        from .rdr_snp_fit import add_reduced

        add_reduced(h, qc, common)
    if liability is not None:
        from .rdr_liability_markers import prepare

        prepare(qc, liability, session.sibling_response, also_snp_only)
    if fitted_se is not None:
        from .rdr_snp_uncertainty import fitted_inference

        rare, probes, seed = fitted_se
        qc["fitted_component_se"] = fitted_inference(
            qc,
            rare,
            common,
            h,
            probes,
            seed,
            session.covariance_times,
            session.scores_times,
            phenotype_fit=session.phenotype_fit,
            total=fitted_total,
            reweight=reweight,
            probe_buffer_mib=probe_buffer_mib,
        )
    return h, qc
