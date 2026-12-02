"""On-disk mapping from imputation SNP identifiers to original matrix columns."""
import numpy as np

from snipar.resources import MIB, get_memory_budget


INDEX = 'variant_id_index'
PAGES = 'variant_id_index_pages'
_MIN_MARKERS = 4096


def write_variant_index(file, *, filters=None, memory_limit=None):
    """Build an optional sorted lookup after all BIM rows have been written."""
    if 'bim_values' not in file or 'bim_columns' not in file:
        return
    bim = file['bim_values']
    n = len(bim)
    # Tiny files are cheaper to scan. For exceptionally wide allele/ID strings,
    # leave memory available for the imputation worker and use the scan fallback.
    if n < _MIN_MARKERS or bim.dtype.kind != 'S':
        return
    available = get_memory_budget()
    if memory_limit is not None:
        available = min(available, memory_limit)
    if n * (5 * bim.dtype.itemsize + 64) > available // 2:
        return
    columns = list(file['bim_columns'].asstr(encoding='utf-8')[:])
    for name in ('rsid', 'id'):
        if name not in columns:
            continue
        ids = bim[:, columns.index(name)]
        if np.any((ids != b'.') & (ids != b'')):
            break
    else:
        return
    keys, rows, counts = np.unique(ids, return_index=True, return_counts=True)
    del ids
    valid = (keys != b'.') & (keys != b'')
    keys, rows = keys[valid], rows[valid]
    # Retain duplicate keys so that a BGEN alias cannot override an ambiguous
    # primary ID. Negative columns never address dosage values.
    rows[counts[valid] != 1] = -1
    width = int(np.strings.str_len(keys).max())
    dtype = np.dtype([('id', f'S{width}'), ('column', '<i4' if n <= 2**31 else '<i8')])
    records = np.empty(len(keys), dtype=dtype)
    records['id'], records['column'] = keys, rows
    page = max(1, min(512, 65536 // dtype.itemsize, len(keys)))
    if filters is None:
        filters = dict(compression='gzip', compression_opts=1)
    index = file.create_dataset(INDEX, data=records, chunks=(page,), shuffle=bool(filters), **filters)
    index.attrs['marker_count'] = n
    file.create_dataset(PAGES, data=records['id'][::page])


def read_variant_index(file, requested):
    """Read whole sorted records or only the HDF5 pages containing candidate IDs."""
    dataset = file[INDEX]
    if requested is None or len(requested) >= len(dataset) // 4:
        return dataset[:]
    starts = file[PAGES][:]
    keys = np.unique(np.strings.encode(np.asarray(requested, dtype=str), 'utf-8'))
    pages = np.unique(np.searchsorted(starts, keys, side='right') - 1)
    pages = pages[pages >= 0]
    if not len(pages):
        return np.empty(0, dtype=dataset.dtype)
    page = dataset.chunks[0]
    if len(pages) * 2 >= len(starts):
        pages = np.arange(pages[0], pages[-1] + 1)
    # Coalesce nearby requests but retain only matching entries from each
    # bounded read, even when a small panel spans most of the chromosome.
    pages_per_read = max(1, 2 * MIB // (page * dataset.dtype.itemsize))
    ends = (np.diff(pages) > 1) | (np.diff(pages // pages_per_read) != 0)
    matches = []
    for group in np.split(pages, np.flatnonzero(ends) + 1):
        block = dataset[group[0] * page:(group[-1] + 1) * page]
        first, last = np.searchsorted(keys, block['id'][0]), np.searchsorted(keys, block['id'][-1], side='right')
        candidates = keys[first:last]
        loc = np.searchsorted(block['id'], candidates)
        matches.append(block[loc[block['id'][loc] == candidates]])
    return np.concatenate(matches)
