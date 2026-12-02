"""Lossless, four-bit parental dosage codes with indexed, literal exceptions."""
import h5py
import numpy as np
from numba import njit

ENCODING = 'snipar-allele-count-v1'
DOSAGES = {'imputed_par_gts', 'robust_imputed_par_gts'}
COPY, LITERAL = 14, 15


def create_allele_matrix(file, key, shape, dtype, width, filters, frequency, scale=1, reference=None):
    dtype = np.dtype(dtype).newbyteorder('<')
    if dtype.kind != 'f' or dtype.itemsize not in (2, 4, 8):
        raise ValueError('Allele-count encoding requires float16, float32 or float64 dosages')
    group = file.create_group(key)
    group.attrs.update(encoding=ENCODING, shape=shape, dtype=dtype.str, scale=scale)
    group['frequency'] = frequency  # HDF5 hard link, shared by both dosage channels.
    if reference:
        group.attrs['reference'] = reference
    n, m = shape
    cols = min(128, max(1, width), max(1, m))
    rows = min(256, max(1, n))
    packed_rows = (n + 1) // 2
    # Code 15 selects a literal. A tile of arbitrary posterior dosages therefore
    # needs no allocated code chunk. A tile of formula values needs no literals.
    group.create_dataset('codes', (packed_rows, m), 'u1', fillvalue=255,
                         chunks=((rows + 1) // 2, cols) if packed_rows and m else None, **filters)
    group.create_dataset('literals', shape, dtype=dtype,
                         chunks=(rows, cols) if n and m else None, **filters)
    return group


def _palette(frequency, dtype, scale):
    # Entries 0..12 encode (observed + missing * f) / 2. The even
    # coefficients also cover a single missing parent's unscaled dosage.
    f = np.asarray(frequency, dtype=np.float64)
    f = np.where((f >= 0) & (f <= 1), f, np.nan)
    p = np.empty((len(f), 14), dtype=dtype)
    p[:, :5] = np.arange(5) * (0.5 * scale)
    for i in range(4):
        p[:, 5 + i] = (i + f) * (0.5 * scale)
    for i in range(3):
        p[:, 9 + i] = (i * .5 + f) * scale
    p[:, 12] = 2 * scale * f
    p[:, 13] = np.nan
    return p


@njit(cache=True, nogil=True)
def _pack(bits, palette, reference):
    n, m = bits.shape
    codes = np.full(((n + 1) // 2, m), 255, np.uint8)
    exceptions = np.zeros_like(bits)
    literal_count = 0
    for i in range(n):
        for j in range(m):
            value = bits[i, j]
            code = LITERAL
            if reference.shape[0] and value == reference[i, j]:
                code = COPY
            elif value == palette[j, 13]:
                code = 13
            else:
                for k in range(13):
                    if value == palette[j, k]:
                        code = k
                        break
            if code == LITERAL:
                literal_count += 1
                exceptions[i, j] = value
            elif i % 2:
                codes[i // 2, j] = (codes[i // 2, j] & 15) | (code << 4)
            else:
                codes[i // 2, j] = (codes[i // 2, j] & 240) | code
    return codes, exceptions, literal_count


def _physical_columns(target, order, start, stop):
    take = order[start:stop] if order is not None else slice(start, stop)
    if isinstance(target, slice):
        return slice(target.start + start, target.start + stop), take
    dest = target[start:stop]
    if len(dest) == 1 or dest[-1] - dest[0] + 1 == len(dest):
        dest = slice(int(dest[0]), int(dest[-1]) + 1)
    return dest, take


def write_allele_block(group, target, source, frequency, order=None, reference=None):
    """Write each logical column once, in any order, without a chromosome-sized buffer."""
    if not source.size:
        return
    dtype = np.dtype(group.attrs['dtype']).newbyteorder('=')
    unsigned = np.dtype(f'u{dtype.itemsize}')
    codes, literals = group['codes'], group['literals']
    nr, nc = literals.chunks
    # An even height makes nibble boundaries independent of the input block.
    if nr % 2 and nr < len(source):
        nr -= 1
    scale = group.attrs['scale']
    empty = np.empty((0, 0), dtype=unsigned)
    for col in range(0, source.shape[1], nc):
        dest, take = _physical_columns(target, order, col, min(col + nc, source.shape[1]))
        pal = _palette(frequency[take], dtype, scale).view(unsigned)
        for row in range(0, len(source), nr):
            rows = slice(row, min(row + nr, len(source)))
            block = np.ascontiguousarray(source[rows, take], dtype=dtype)
            ref = empty if reference is None else np.ascontiguousarray(reference[rows, take], dtype=dtype).view(unsigned)
            packed, exceptions, n = _pack(block.view(unsigned), pal, ref)
            if n > block.size * .75:
                # Many distinct posterior or PC-adjusted values. Store the tile verbatim.
                literals[rows, dest] = block
            else:
                codes[row // 2:(rows.stop + 1) // 2, dest] = packed
                if n:
                    literals[rows, dest] = exceptions.view(dtype)


def _groups(index, width, max_span):
    # Coalesce consecutive occupied HDF5 chunks within a bounded staging buffer.
    chunks = index // width
    cuts = np.flatnonzero((np.diff(chunks) > 1) | (index[:-1] // max_span != index[1:] // max_span)) + 1
    boundaries = np.r_[0, cuts, len(index)]
    for start, stop in zip(boundaries[:-1], boundaries[1:]):
        selected = index[start:stop]
        yield slice(start, stop), selected


@njit(cache=True, nogil=True)
def _unpack(packed, rows, local_cols, palette):
    bits = np.empty((len(rows), len(local_cols)), dtype=palette.dtype)
    literal = copy = False
    first = rows[0] // 2
    for i in range(len(rows)):
        row = rows[i] // 2 - first
        shift = (rows[i] % 2) * 4
        for j in range(len(local_cols)):
            code = (packed[row, local_cols[j]] >> shift) & 15
            if code < 14:
                bits[i, j] = palette[j, code]
            elif code == LITERAL:
                literal = True
            else:
                copy = True
    return bits, literal, copy


@njit(cache=True, nogil=True)
def _replace_codes(bits, packed, rows, local_cols, source, local_rows, source_cols, match):
    first = rows[0] // 2
    for i in range(len(rows)):
        row = rows[i] // 2 - first
        shift = (rows[i] % 2) * 4
        for j in range(len(local_cols)):
            if ((packed[row, local_cols[j]] >> shift) & 15) == match:
                bits[i, j] = source[local_rows[i], source_cols[j]]


def _positions(index, size):
    if index is None:
        return np.arange(size)
    if isinstance(index, slice):
        return np.arange(*index.indices(size))
    i = np.asarray(index)
    if i.ndim != 1 or (i.size and i.dtype.kind not in 'iu'):
        raise IndexError('Expected a one-dimensional integer selection')
    if i.size and (i.min() < 0 or i.max() >= size):
        raise IndexError('Imputation index out of range')
    return i.astype(np.intp, copy=False)


def read_allele_matrix(group, rows=None, variants=None, dtype=None):
    """Decode just the selected families and markers, preserving order and duplicates."""
    if not isinstance(group, h5py.Group) or group.attrs.get('encoding') != ENCODING:
        raise ValueError('Unrecognized parental genotype encoding')
    n, m = group.attrs['shape']
    stored = np.dtype(group.attrs['dtype']).newbyteorder('=')
    unsigned = np.dtype(f'u{stored.itemsize}')
    dtype = stored if dtype is None else np.dtype(dtype)
    rows, cols = _positions(rows, n), _positions(variants, m)
    if not len(rows) or not len(cols):
        return np.empty((len(rows), len(cols)), dtype=dtype)
    if np.any(np.diff(rows) <= 0) or np.any(np.diff(cols) <= 0):
        r, ri = np.unique(rows, return_inverse=True)
        c, ci = np.unique(cols, return_inverse=True)
        return read_allele_matrix(group, r, c, dtype)[np.ix_(ri, ci)]
    codes, literals = group['codes'], group['literals']
    frequency = group['frequency']
    scale, ref = group.attrs['scale'], group.attrs.get('reference')
    result = np.empty((len(rows), len(cols)), dtype=dtype)
    nr, nc = literals.chunks
    row_groups = list(_groups(rows, nr, 512))
    for cj, c in _groups(cols, nc, 1024):
        start, stop = int(c[0]), int(c[-1]) + 1
        local = c - start
        pal = _palette(frequency[start:stop][local], stored, scale)
        for ri, r in row_groups:
            lo, hi = int(r[0]), int(r[-1]) + 1
            packed = codes[lo // 2:(hi + 1) // 2, start:stop]
            bits, has_literal, has_copy = _unpack(packed, r, local, pal.view(unsigned))
            if has_literal:
                block = literals[lo:hi, start:stop].astype(stored, copy=False).view(unsigned)
                _replace_codes(bits, packed, r, local, block, r - lo, local, LITERAL)
            if has_copy:
                if ref is None:
                    raise ValueError('Parental dosage copy code without a reference matrix')
                base = read_allele_matrix(group.file[ref], r, c, stored).view(unsigned)
                _replace_codes(bits, packed, r, local, base, np.arange(len(r)), np.arange(len(c)), COPY)
            result[ri, cj] = bits.view(stored)
    return result
