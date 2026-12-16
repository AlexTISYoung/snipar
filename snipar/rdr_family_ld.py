"""Local LD of observable transmissions for GRDR marker stratification."""
from collections import deque
from operator import index

import numpy as np
from numba import njit
from scipy.sparse import csr_matrix, issparse


@njit(cache=True)
def _normalizers(rows, codes, ptr, col, val, width):
    support = np.zeros(width, dtype=np.int64)
    last = np.full(width, -1, dtype=np.int64)
    total = np.zeros(width)
    before = np.zeros(width)
    diag = np.zeros(width)
    for i in rows:
        f = codes[i]
        for a in range(ptr[i], ptr[i + 1]):
            j = col[a]
            if last[j] != f:
                support[j] += 1
                last[j] = f
                before[j] = total[j]
            x = np.float64(val[a]) ** 2
            diag[j] += 2 * before[j] * x
            total[j] += x
    inv = np.zeros(width)
    for j in range(width):
        if diag[j] > 0:
            inv[j] = 1.0 / np.sqrt(diag[j])
    return support, inv


@njit(cache=True)
def _accumulate(rows, codes, ptr, col, val, other_ptr, other_col, other_val,
                low, same, inv, other_inv, scores, other_scores):
    # Process contiguous pedigrees. On entry to pedigree f, before[j,k] is
    # the sum of c_gjk over g < f. Every cross-pedigree product is counted
    # once in each direction, including when a pedigree contains many sibships.
    shape = (len(inv), len(other_inv))
    last = np.full(shape, -1, dtype=np.int64)
    total = np.zeros(shape)
    before = np.zeros(shape)
    u = np.zeros(shape)
    for i in rows:
        start, end = other_ptr[i], other_ptr[i + 1]
        if start == end:
            continue
        f = codes[i]
        for a in range(ptr[i], ptr[i + 1]):
            j = col[a]
            if inv[j] == 0:
                continue
            # Marker indices are sorted within each row of both CSR arrays.
            while start < end and other_col[start] < low[j]:
                start += 1
            x = np.float64(val[a])
            for b in range(start, end):
                k = other_col[b]
                if same and k >= j:
                    break
                if last[j, k] != f:
                    last[j, k] = f
                    before[j, k] = total[j, k]
                prod = x * other_val[b]
                u[j, k] += before[j, k] * prod
                total[j, k] += prod
    for j in range(len(inv)):
        for k in range(low[j], j if same else len(other_inv)):
            cross = 2 * u[j, k] * inv[j] * other_inv[k]
            scores[j] += cross
            other_scores[k] += cross


class _Tile:
    def __init__(self, pos, z, order, codes):
        self.pos = pos.copy()
        # Keep nonzero deviations, grouped by pedigree, for one local window.
        x = csr_matrix(z.T)[order]
        x.sum_duplicates()
        x.eliminate_zeros()
        x.sort_indices()
        if not np.isfinite(x.data).all():
            raise ValueError("Family LD requires finite transmission deviations")
        self.rows = np.flatnonzero(np.diff(x.indptr))
        self.csr = x.indptr, x.indices, x.data
        self.support, self.inv = _normalizers(self.rows, codes, *self.csr, len(pos))
        self.scores = np.where(self.inv > 0, 1., np.nan)

    def add(self, older, codes, radius):
        rows = self.rows if len(self.rows) <= len(older.rows) else older.rows
        low = np.searchsorted(older.pos, self.pos - radius)
        _accumulate(rows, codes, *self.csr, *older.csr, low, self is older,
                    self.inv, older.inv, self.scores, older.scores)


def stream_family_ld(tiles, blocks, radius=500000):
    """Yield (LD score, informative pedigree count) per marker on one chromosome.

    Each tile contains sorted base positions and a marker-by-offspring matrix
    of observed deviations. The same offspring order and pedigree labels apply
    across tiles. Inputs may be dense or sparse. Zero denotes no contribution.
    A window includes both endpoints, the focal marker and any tied positions.
    """
    radius = index(radius)
    if radius < 0:
        raise ValueError("Family LD radius must be nonnegative")
    blocks = np.asarray(blocks)
    if blocks.ndim != 1:
        raise ValueError("Provide one pedigree label per offspring")
    codes = np.unique(blocks, return_inverse=True)[1]
    order = np.argsort(codes, kind="stable")
    codes = codes[order]
    active = deque()
    last = None
    for positions, z in tiles:
        pos = np.asarray(positions)
        if pos.dtype.kind == "f" and (not np.isfinite(pos).all() or np.any(pos != np.floor(pos))):
            raise ValueError("Family LD positions must be finite base-pair coordinates")
        pos = pos.astype(np.int64, copy=False)
        z = z.tocsr() if issparse(z) else np.asarray(z)
        if pos.ndim != 1 or z.shape != (pos.size, blocks.size):
            raise ValueError("Expected markers by offspring, matching positions and blocks")
        if not pos.size:
            continue
        if (last is not None and pos[0] < last) or np.any(pos[1:] < pos[:-1]):
            raise ValueError("Family LD positions must be sorted across tiles")
        last = int(pos[-1])
        for start in range(0, len(pos), 128):
            sl = slice(start, start + 128)
            while active and active[0].pos[-1] < pos[start] - radius:
                finished = active.popleft()
                yield from zip(finished.scores, finished.support)
            current = _Tile(pos[sl], z[sl], order, codes)
            # Sum neighbouring terms in genomic order, independently of the
            # reader's tile boundaries. Tiny round-off shifts can break ties.
            for old in active:
                current.add(old, codes, radius)
            current.add(current, codes, radius)
            active.append(current)
    while active:
        finished = active.popleft()
        yield from zip(finished.scores, finished.support)


def family_ld_scores(z, blocks, positions, radius=500000):
    """Return LD scores and informative pedigree counts for one chromosome.

    For c_fjk = sum_{i in f} z_ji z_ki, set U_jk = sum_{f != g} c_fjk c_gjk.
    Sum U_jk / sqrt(U_jj U_kk) over nearby supported markers k. Markers with
    fewer than two informative pedigrees have undefined scores and are excluded
    from neighbours' sums. Signed finite-sample contributions are retained.
    """
    rows = stream_family_ld([(positions, z)], blocks, radius)
    result = np.fromiter(rows, dtype=[("ld", float), ("support", np.int64)])
    return result["ld"], result["support"]
