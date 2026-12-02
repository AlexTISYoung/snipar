"""Check equivalent parental imputation files and time dense and sparse family-genotype reads."""

import argparse
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import h5py
import numpy as np

from snipar.read.family import imputed_matrix_shape, read_imputed_matrix


MATRICES = ('imputed_par_gts', 'robust_imputed_par_gts', 'num_observed_parental_alleles',
            'num_expected_observed_parental_alleles')
TRANSFER_BYTES = 16 * 1024 * 1024


def storage_dtype(matrix):
    return matrix.dtype if isinstance(matrix, h5py.Dataset) else np.dtype(matrix.attrs['dtype'])


def read_stored_rows(matrix, rows):
    if isinstance(matrix, h5py.Dataset):
        return matrix[rows]
    return read_imputed_matrix(matrix, rows, dtype=storage_dtype(matrix))


def verify(reference, path):
    with h5py.File(reference, 'r') as before, h5py.File(path, 'r') as after:
        # Check the axes as well as the values, so a reordered family or SNP is visible.
        for key in ('families', 'pos', 'bim_columns', 'bim_values', *MATRICES):
            if (key in before) != (key in after):
                raise ValueError(f'{path}: missing or unexpected dataset {key}')
            if key not in before:
                continue
            a, b = before[key], after[key]
            shape = imputed_matrix_shape(a) if key in MATRICES else a.shape
            other_shape = imputed_matrix_shape(b) if key in MATRICES else b.shape
            dtype = storage_dtype(a)
            if shape != other_shape or dtype != storage_dtype(b):
                raise ValueError(f'{path}: {key} has a different shape or type')
            row_bytes = dtype.itemsize * (shape[1] if len(shape) == 2 else 1)
            step = max(1, TRANSFER_BYTES // max(1, row_bytes))
            for start in range(0, shape[0], step):
                block = slice(start, start + step)
                if key in MATRICES:
                    # Includes NaN payloads and the sign of zero.
                    expected = read_stored_rows(a, block)
                    observed = read_stored_rows(b, block)
                    equal = np.array_equal(expected.view(np.uint8), observed.view(np.uint8))
                else:
                    equal = np.array_equal(a[block], b[block])
                if not equal:
                    raise ValueError(f'{path}: {key} differs in rows {start} to {min(start + step, shape[0])}')


def time_read(path, channel, rows, variants, batch):
    # Drop the HDF5 raw-chunk cache between measurements. The OS page cache stays warm.
    with h5py.File(path, 'r') as handle:
        matrix = handle[channel]
        batch = min(batch, max(1, TRANSFER_BYTES // (4 * len(rows))))
        start = perf_counter()
        for offset in range(0, len(variants), batch):
            read_imputed_matrix(matrix, rows, variants[offset:offset + batch], dtype=np.float32)
        return perf_counter() - start


def storage_breakdown(file):
    """Physical payload sizes; count actual codes, dropping the unused nibble in an odd last row."""
    breakdown = {}
    matrix_bytes = 0
    for name in MATRICES:
        if name not in file:
            continue
        matrix = file[name]
        if isinstance(matrix, h5py.Dataset):
            size = matrix.id.get_storage_size()
            breakdown[name] = dict(bytes=size)
        else:
            codes, literals = matrix['codes'], matrix['literals']
            n, m = imputed_matrix_shape(matrix)
            totals = np.zeros(16, dtype=np.int64)
            width = max(1, min(1024, TRANSFER_BYTES // max(1, codes.shape[0])))
            for start in range(0, m, width):
                block = codes[:, start:start + width]
                totals += np.bincount((block & 15).ravel(), minlength=16)
                totals += np.bincount((block[:n // 2] >> 4).ravel(), minlength=16)
            if totals.sum() != n * m:
                raise ValueError('Code count disagrees with logical shape')
            size = codes.id.get_storage_size() + literals.id.get_storage_size()
            breakdown[name] = dict(bytes=size, formula=int(totals[:13].sum()),
                                   missing_code=int(totals[13]), copy=int(totals[14]), literal=int(totals[15]))
        matrix_bytes += size
    breakdown['metadata_and_hdf5_overhead'] = dict(bytes=Path(file.filename).stat().st_size - matrix_bytes)
    return breakdown


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('files', type=Path, nargs='+',
                        help='Files from the same imputation. Later files are compared with the first.')
    parser.add_argument('--channel', choices=MATRICES, default=MATRICES[0])
    parser.add_argument('--families', type=int, default=24, help='Families sampled for sparse queries.')
    parser.add_argument('--variants', type=int, default=12, help='Markers sampled for sparse queries.')
    parser.add_argument('--batch', type=int, default=256, help='Markers per dense scan batch.')
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--details', action='store_true',
                        help='Include individual timings and physical storage per matrix in the JSON report.')
    args = parser.parse_args()
    if min(args.families, args.variants, args.batch, args.repeats) < 1:
        parser.error('Counts, batch width and repetitions must be positive')
    for path in args.files[1:]:
        verify(args.files[0], path)
    with h5py.File(args.files[0], 'r') as handle:
        n_families, n_variants = imputed_matrix_shape(handle[args.channel])
    if min(n_families, n_variants) < 1:
        parser.error('The selected channel has no families or markers')

    rng = np.random.default_rng(182)
    rows, cols = np.arange(n_families), np.arange(n_variants)
    sample_rows = np.sort(rng.choice(n_families, min(args.families, n_families), replace=False))
    sample_cols = np.sort(rng.choice(n_variants, min(args.variants, n_variants), replace=False))
    queries = {'scan': (rows, cols, args.batch), 'sparse_families': (sample_rows, cols, n_variants),
               'sparse_variants': (rows, sample_cols, len(sample_cols)),
               'sparse_both': (sample_rows, sample_cols, len(sample_cols))}
    jobs = [(path, name) for path in args.files for name in queries]
    timings = {job: [] for job in jobs}
    for repetition in range(args.repeats + 1):
        for index in rng.permutation(len(jobs)):
            path, name = jobs[index]
            elapsed = time_read(path, args.channel, *queries[name])
            if repetition:  # One warmup per file and query.
                timings[path, name].append(elapsed)

    for path in args.files:
        with h5py.File(path, 'r') as handle:
            matrix = handle[args.channel]
            physical = (dict(encoding='float', chunks=matrix.chunks, compression=matrix.compression)
                        if isinstance(matrix, h5py.Dataset) else dict(encoding='allele-count'))
            if args.details:
                physical['breakdown'] = storage_breakdown(handle)
                physical['timings_seconds'] = {q: timings[path, q] for q in queries}
            print(json.dumps(dict(file=str(path), bytes=path.stat().st_size, channel=args.channel,
                                  shape=imputed_matrix_shape(matrix), **physical,
                                  sampled_families=len(sample_rows), sampled_variants=len(sample_cols),
                                  repeats=args.repeats,
                                  median_seconds={q: median(timings[path, q]) for q in queries})))


if __name__ == '__main__':
    main()
