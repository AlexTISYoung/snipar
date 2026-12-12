"""Optional bounded batching and carrier updates for dense SNP K and Q files.

Only the lower triangle is accumulated. Centering of sparse variants is
handled by a rank-two correction before the final normalization. This is a
numerical implementation of the original kernel, including mean-imputed
calls. It does not prune small relationships.
"""
from functools import lru_cache

import numpy as np
from scipy.linalg.blas import ssyrk


def _carrier_rows(matrix, x, constant, offsets):
    """Compiled on first use. Column-major updates touch only carrier pairs."""
    nz = np.empty(x.shape[1], dtype=np.int64)
    dx = np.empty(x.shape[1], dtype=np.float64)
    for k in range(len(x)):
        count = 0
        for j in range(x.shape[1]):
            delta = float(x[k, j]) - constant[k]
            if delta != 0.0:
                nz[count] = j
                dx[count] = delta
                offsets[j] += delta * constant[k]
                count += 1
        for a in range(count):
            col = nz[a]
            for b in range(a, count):
                matrix[nz[b], col] += dx[a] * dx[b]


def _rank_update(cache, v):
    updated = ssyrk(1.0, np.ascontiguousarray(v).T, beta=1.0, c=cache, lower=1, overwrite_c=1)
    if not np.shares_memory(updated, cache):
        raise RuntimeError("BLAS accumulator copied unexpectedly")


@lru_cache(maxsize=1)
def _compiled_carrier():
    from numba import njit

    return njit(_carrier_rows)


class Accumulator:
    def __init__(self, n, bins, budget_bytes, sparse_updates):
        if budget_bytes < 0:
            raise ValueError("Marker buffer size must be nonnegative")
        self.rows = budget_bytes // (n * 2 * bins * 4)
        if budget_bytes and not self.rows:
            raise ValueError("Increase --buffer-mib to store one marker for each requested bin")
        self.buffers = {}
        self.length = {}
        self.updates = {}
        self.offsets = {}
        self.carrier = _compiled_carrier() if sparse_updates else None

    def add(self, key, cache, v, base=None):
        """base contains standardized major-homozygote dosage or zero."""
        if key not in self.updates:
            self.updates[key] = {"sparse_markers": 0, "blas_updates": 0}
        if self.carrier is not None:
            if base is None:
                base = np.zeros(len(v), dtype=v.dtype)
            # A dense update remains preferable if a site has many carriers,
            # missing calls or informative family members.
            row = np.count_nonzero(v != base[:, None], axis=1) <= max(4, len(cache) // 250)
            if np.any(row):
                if key not in self.offsets:
                    self.offsets[key] = np.zeros(len(cache), dtype=np.float64)
                constant = base[row].astype(np.float64)
                self.carrier(cache, v[row], constant, self.offsets[key])
                self.offsets[key] += 0.5 * (constant @ constant)
                self.updates[key]["sparse_markers"] += int(row.sum())
                v = v[~row]
        if not len(v):
            return
        if not self.rows:
            _rank_update(cache, v)
            self.updates[key]["blas_updates"] += 1
            return
        if key not in self.buffers:
            self.buffers[key] = np.empty((self.rows, len(cache)), dtype=np.float32)
            self.length[key] = 0
        while len(v):
            size = self.length[key]
            step = min(self.rows - size, len(v))
            self.buffers[key][size : size + step] = v[:step]
            v = v[step:]
            self.length[key] += step
            if self.length[key] == self.rows:
                self.flush(key, cache)

    def flush(self, key, cache):
        if self.length.get(key, 0):
            _rank_update(cache, self.buffers[key][: self.length[key]])
            self.updates[key]["blas_updates"] += 1
            self.length[key] = 0

    def finish(self, key, cache):
        self.flush(key, cache)
        self.buffers.pop(key, None)
        offset = self.offsets.pop(key, None)
        if offset is not None:
            # x_l = v_l + c_l 1. Outer products of the sparse v_l were
            # added above. Sum c_l v_l + .5 c_l^2 1 in float64, tile once.
            for start in range(0, len(cache), 256):
                end = min(len(cache), start + 256)
                cache[start:, start:end] += offset[start:, None] + offset[None, start:end]
        return self.updates[key]
