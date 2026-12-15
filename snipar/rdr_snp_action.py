"""Apply the projected IBD score without an offspring-by-offspring buffer.

The pooled fit already calculated all three working Gram matrices and the
sibling error contrasts. Keep their small numerical weights. Reread the
observed pairs for each matrix action. Exact support entries, the inner
product with diploid IBD and the working norm are needed only once.
"""
from contextlib import closing

import numpy as np
from numba import njit
from scipy import sparse

from . import rdr_blocks
from .rdr_power.bank import BASIC
from .rdr_power.stream import BATCH, _read


@njit(cache=True)
def _value(indptr, indices, data, i, j):
    lo, end = indptr[i], indptr[i + 1]
    hi = end
    while lo < hi:
        m = (lo + hi) // 2
        if indices[m] < j:
            lo = m + 1
        else:
            hi = m
    return data[lo] if lo < end and indices[lo] == j else 0.0


@njit(cache=True)
def _accumulate(
    left, right, channels, values, index, scale, rhs, target, collect, roster, kin, mask, support
):
    inner = 0.0
    for h in range(len(values)):
        i, j = index[int(left[h])], index[int(right[h])]
        if i < 0 or j < 0:
            continue
        v = scale[int(channels[h])] * values[h]
        if not v:
            continue
        for k in range(rhs.shape[1]):
            target[i, k] += v * rhs[j, k]
            target[j, k] += v * rhs[i, k]
        if collect:
            inner += 2 * v * _value(kin[0], kin[1], kin[2], roster[i], roster[j])
            slot = int(_value(mask[0], mask[1], mask[2], min(i, j), max(i, j)))
            if slot:
                support[slot - 1] += v
    return inner


@njit(cache=True)
def _inner(ptr, col, data, roster, kin):
    value = 0.0
    for i in range(len(roster)):
        for k in range(ptr[i], ptr[i + 1]):
            j = col[k]
            value += data[k] * _value(kin[0], kin[1], kin[2], roster[i], roster[j])
    return value


def _vectors(csr):
    if not csr.has_canonical_format:
        csr.sum_duplicates()
    return csr.indptr, csr.indices, csr.data


def _row_products(left, right, i, j):
    out = np.empty(len(i))
    for start in range(0, len(out), 8192):
        sl = slice(start, start + 8192)
        out[sl] = np.einsum("ij,ij->i", left[i[sl]], right[j[sl]])
    return out


class ProjectedScore:
    """Apply the pooled score in measured roster order.

    The design and fitted contrast suffice for matmat. Marker products
    also require the external diploid CSR used to fit the eigenmodes, so
    the contrast derivative has trace one against that same IBD matrix.
    """

    def __init__(self, edges, ids, x, scores, labels, weights, denominator, gram, contrast, source):
        self.path = edges["stream"]
        self.metadata = edges.get("metadata", {})
        self.n = len(ids)
        self.shape = (self.n, self.n)
        self.u = np.linalg.qr(x, mode="reduced")[0]
        if source is None:
            self.source = None
            self.order = np.empty(0, dtype=np.int64)
        else:
            self.source, lookup = source
            if not sparse.issparse(self.source) or self.source.format != "csr":
                raise ValueError("Applying pooled IBD scores requires a CSR relatedness matrix")
            self.order = np.asarray([lookup[k] for k in ids], dtype=np.int64)
        positions = dict(zip(ids, range(self.n)))
        self.index = np.array([positions.get(k, -1) for k in edges["ids"]], dtype=np.int64)
        self.scale = np.zeros(7)
        for j in range(1, 7):
            if weights.get(BASIC[j], 0.0):
                self.scale[j] = weights[BASIC[j]] / (2 * denominator[j])
        self.parts = [
            (weights[label], score)
            for label, score in zip(labels, scores)
            if weights.get(label, 0.0) and score is not None
        ]
        self.wc = weights.get("contrast_reml", 0.0)
        self.contrast = contrast if self.wc else None
        vector = np.array([weights.get(label, 0.0) for label in labels] + [0.0])
        self.norms = np.array([vector @ a @ vector for a in gram])

    def _raw(self, rhs, *, rows=None, cols=None):
        collect = rows is not None
        if collect:
            if self.source is None:
                raise ValueError("Marker products require an external diploid IBD matrix")
            src = _vectors(self.source)
            out = np.zeros(len(rows))
            slots = sparse.csr_matrix(
                (np.arange(1, len(out) + 1), (np.minimum(rows, cols), np.maximum(rows, cols))),
                shape=self.shape,
            )
            if slots.nnz != len(rows):
                raise ValueError("Repeated unordered pair in marker mask")
        else:
            # Numba needs typed arguments even when no marker trace or
            # support entries are requested. Neither CSR is indexed here.
            src = _vectors(sparse.csr_matrix((0, 0)))
            out = np.empty(0)
            slots = sparse.csr_matrix((0, 0), dtype=np.int64)
        mask = _vectors(slots)
        rhs = np.ascontiguousarray(rhs, dtype=float)
        target = np.zeros_like(rhs)
        trace = 0.0
        if self.scale.any():
            with closing(_read(self.path)) as db:
                if rdr_blocks.is_packed(self.metadata):
                    batches = (x[:4] for x in rdr_blocks.blocks(db, self.metadata))
                else:
                    q = db.execute("SELECT i,j,channel,q FROM cross_pairs ORDER BY rowid")
                    batches = (
                        np.asarray(rows, dtype=float).T for rows in iter(lambda: q.fetchmany(BATCH), [])
                    )
                for chunk in batches:
                    trace += _accumulate(
                        *chunk, self.index, self.scale, rhs, target, collect, self.order, src, mask, out
                    )
        for w, op in self.parts:
            a = op.matrix
            target += w * (a @ rhs)
            if collect:
                trace += w * _inner(*_vectors(a), self.order, src)
                out += w * np.asarray(a[rows, cols]).reshape(-1)
            if op.basis is not None:
                b = op.basis
                v = b @ op.correction
                target += w * (v @ (b.T @ rhs))
                if collect:
                    trace += w * np.einsum("ij,ij->", self._kin(b), v)
                    out += w * _row_products(v, b, rows, cols)
        if self.wc:
            c = self.contrast
            target += self.wc * c.apply(rhs)
            if collect:
                # The centered derivative has c'1=0 and c'lambda=1.
                trace += self.wc
                for a in range(0, len(c.weights), 64):
                    sl = slice(a, a + 64)
                    v = c.contrasts.T @ c.modes[:, sl]
                    out += self.wc * _row_products(v * c.weights[sl], v, rows, cols)
        return target, out, trace

    def _kin(self, rhs):
        extended = np.zeros((self.source.shape[0], rhs.shape[1]))
        extended[self.order] = rhs
        return (self.source @ extended)[self.order]

    def matmat(self, rhs):
        """Product with the projected score P A P."""
        u = self.u
        a, _, _ = self._raw(rhs - u @ (u.T @ rhs))
        return a - u @ (u.T @ a)

    def products(self, rhs, rows, cols, rho):
        """Compute P A P times rhs, masked entries, tr(P A P K), tr(P A P W P A P W)."""
        u = self.u
        m = u.shape[1]
        a, values, trace = self._raw(np.column_stack((u, rhs - u @ (u.T @ rhs))), rows=rows, cols=cols)
        au, av = a[:, :m], a[:, m:]
        # P A P = A - u D' - D u', where D = Au - u(u'Au)/2.
        d = au - 0.5 * u @ (u.T @ au)
        values -= _row_products(u, d, rows, cols) + _row_products(d, u, rows, cols)
        trace -= 2 * np.einsum("ij,ij->", self._kin(u), d)
        norm = np.array([(1 - rho) ** 2, 2 * rho * (1 - rho), rho**2]) @ self.norms
        return av - u @ (u.T @ av), values, trace, float(norm)
