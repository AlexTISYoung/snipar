"""Build a symmetric ID-indexed CSR archive without holding the GRM in RAM.

Unique off-diagonal pairs are emitted by the segment-merging pass. Partition
both orientations by target row, order one partition at a time, and write the
three CSR arrays as ordinary NumPy entries. The input and output signatures
and the floating-point representation are identical to the in-memory path.
"""
from pathlib import Path
import shutil
import zipfile

import numpy as np
from numba import njit


EDGE = np.dtype([("i", "<i4"), ("j", "<i4"), ("x", "<f8")])
INT_LIMIT = np.iinfo(np.int32).max


def _vector(bundle, name, path, dtype, count, buf):
    """Stream a complete one-dimensional NPY member, including its header."""
    dtype = np.dtype(dtype)
    if path.stat().st_size != count * dtype.itemsize:
        raise ArithmeticError("Incomplete CSR array in scratch storage")
    header = {"shape": (count,), "fortran_order": False, "descr": np.lib.format.dtype_to_descr(dtype)}
    with bundle.open(name + ".npy", mode="w", force_zip64=True) as stream, path.open("rb") as src:
        np.lib.format.write_array_header_2_0(stream, header)
        shutil.copyfileobj(src, stream, length=buf)


class RowSpool:
    """Bound in-process assembly memory independent of the number of edges.

    Temporary local disk stores 32 bytes per unordered nonzero pair before
    assembly. Completed partitions are released as their CSR arrays are
    written. SQLite, input readers and the OS file cache are separate.
    """

    def __init__(self, root, n, budget_mib):
        if not 0 < n <= INT_LIMIT:
            raise ValueError("The GRM must have 1 to 2^31-1 rows")
        budget = int(budget_mib) * 1024**2
        # Allow room for input, recoding, lexicographic order and sorted copies.
        self.rows = min(n, budget // (80 * n))
        if not self.rows:
            raise ValueError("Increase --grm-buffer-mib to hold at least one full row")
        self.n = n
        self.root = Path(root)
        self.batch = min(2**21, budget // 128)
        self.pending = np.empty(self.batch, dtype=EDGE)
        self.used = self.count = 0
        self.buf = min(8 * 1024**2, budget // 4)

    def append(self, i, j, value):
        if not 0 <= i < j < self.n:
            raise ValueError("Each GRM contribution must have ordered distinct indices")
        self.pending[self.used] = (i, j, value)
        self.used += 1
        if self.used == self.batch:
            self.flush()

    def part(self, k):
        return self.root / f"rows-{k}.bin"

    def flush(self):
        if not self.used:
            return
        pairs = self.pending[: self.used]
        for side in range(2):
            groups = pairs["i"] // self.rows
            order = np.argsort(groups, kind="stable")
            bins, sizes = np.unique(groups, return_counts=True)
            start = 0
            for block, size in zip(bins, sizes):
                with self.part(block).open("ab") as f:
                    pairs[order[start : start + size]].tofile(f)
                start += size
            if side == 0:
                pairs["i"], pairs["j"] = pairs["j"].copy(), pairs["i"].copy()
        self.count += self.used
        self.used = 0

    def assemble(self, diagonal):
        self.flush()
        self.pending = None
        n = self.n
        size = 2 * self.count + n
        dtype = np.dtype("<i8" if size > INT_LIMIT else "<i4")
        indptr = np.zeros(n + 1, dtype=dtype)
        indices, data = self.root / "indices.bin", self.root / "data.bin"
        diagonal = np.asarray(diagonal, dtype=float)
        if diagonal.shape != (n,) or not np.all(np.isfinite(diagonal)):
            raise ValueError("Expected one finite diagonal per person")
        with indices.open("xb") as index_out, data.open("xb") as data_out:
            for start in range(0, n, self.rows):
                stop = min(n, start + self.rows)
                part = self.part(start // self.rows)
                rows = stop - start
                count = part.stat().st_size // EDGE.itemsize if part.exists() else 0
                if count > rows * (n - 1):
                    raise ValueError("A GRM partition contains duplicate pairs")
                slab = np.empty(count + rows, dtype=EDGE)
                if part.exists():
                    with part.open("rb") as f:
                        if f.readinto(slab[:count]) != count * EDGE.itemsize or f.read(1):
                            raise ArithmeticError("Incomplete pair partition")
                    part.unlink()
                slab["i"][count:] = slab["j"][count:] = np.arange(start, stop)
                slab["x"][count:] = diagonal[start:stop]
                order = np.lexsort((slab["j"], slab["i"]))
                i, j = slab["i"][order], slab["j"][order]
                if i.min() < start or i.max() >= stop:
                    raise ArithmeticError("GRM row outside assigned partition")
                if np.any((i[1:] == i[:-1]) & (j[1:] == j[:-1])):
                    raise ValueError("A GRM partition contains duplicate pairs")
                counts = np.bincount(i - start, minlength=rows)
                indptr[start + 1 : stop + 1] = indptr[start] + np.cumsum(counts, dtype=np.int64)
                j.astype(dtype, copy=False).tofile(index_out)
                slab["x"][order].tofile(data_out)
                del slab, order, i, j
        if indptr[-1] != size:
            raise ArithmeticError("Streamed CSR entry count mismatch")
        return indices, data, indptr

    def save(self, file, diagonal, metadata):
        indices, data, indptr = self.assemble(diagonal)
        with zipfile.ZipFile(file, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=True) as bundle:
            for name, value in dict(metadata, indptr=indptr, shape=(self.n, self.n)).items():
                with bundle.open(name + ".npy", "w") as member:
                    np.lib.format.write_array(member, np.asarray(value), allow_pickle=False)
            _vector(bundle, "indices", indices, indptr.dtype, int(indptr[-1]), self.buf)
            _vector(bundle, "data", data, "<f8", int(indptr[-1]), self.buf)


@njit(cache=True)
def symmetric(indptr, indices, data, tol):
    """Check sorted, canonical, square CSR in one pass with one cursor per row.

    Each upper entry consumes its transposed entry. By the time its row
    becomes current all lower entries must have been consumed. Allow missing
    entries only when the difference from an implicit zero is within tol.
    """
    cursor = indptr[:-1].copy()
    for i in range(len(cursor)):
        pos = cursor[i]
        while pos < indptr[i + 1]:
            j = indices[pos]
            if j < i:
                if abs(data[pos]) > tol:
                    return False
            elif j > i:
                other = cursor[j]
                end = indptr[j + 1]
                while other < end and indices[other] < i:
                    if abs(data[other]) > tol:
                        return False
                    other += 1
                if other < end and indices[other] == i:
                    if abs(data[pos] - data[other]) > tol:
                        return False
                    other += 1
                elif abs(data[pos]) > tol:
                    return False
                cursor[j] = other
            pos += 1
    return True
