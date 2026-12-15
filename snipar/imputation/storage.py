"""Portable, independently compressed HDF5 tiles for parental genotypes."""

from collections import deque
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import os
from pathlib import Path
from shutil import copymode
from tempfile import TemporaryDirectory
import zlib

import h5py
import numpy as np
from snipar.resources import MIB
from snipar.tables import PEDIGREE_COLUMNS
from snipar.utilities import encode_str_array


IMPUTATION_PEDIGREE = (*PEDIGREE_COLUMNS, 'has_father', 'has_mother')
PLINK_VARIANTS = ('Chr', 'id', 'morgans', 'coordinate', 'allele1', 'allele2')


def pedigree_table(rows, columns=IMPUTATION_PEDIGREE):
    """The first row of every parental HDF5 pedigree names the columns."""
    data = np.asarray(rows)
    if data.ndim != 2 or data.shape[1] != len(columns):
        raise ValueError("Expected one value per imputation pedigree column")
    return encode_str_array(np.concatenate(([list(columns)], data)))


def simulated_metadata(bim, children):
    """Write the same metadata as a BED imputation with two unobserved parents."""
    flags = np.full((len(children), 2), "False")
    return {
        "bim_values": encode_str_array(bim),
        "bim_columns": encode_str_array(PLINK_VARIANTS),
        "pedigree": pedigree_table(np.column_stack((children, flags))),
        "families": encode_str_array(children[::2, 0]),
    }


FAMILY_MARKER_FIELDS = {
    'imputed_par_gts', 'robust_imputed_par_gts',
    'num_observed_parental_alleles', 'num_expected_observed_parental_alleles',
}
CHUNK_BYTES = 64 * 1024


def add_storage_options(parser):
    parser.add_argument('--imputation-encoding', choices=['float', 'allele-count'], default='float',
                        help='Parental dosage storage: float matrices (default) or exact four-bit '
                             'allele-count codes with literal exceptions.')
    parser.add_argument('--output_compression', '--output-compression', choices=['gzip', 'lzf', 'none'],
                        default='gzip', help='Lossless compression for parental imputation HDF5 output '
                                             '(default gzip level 1). Use none for uncompressed output.')
    parser.add_argument('--output_compression_opts', '--output-compression-opts', type=int, metavar='LEVEL',
                        help='Gzip compression level from 0 to 9 (default 1).')


def compression_options(codec, level):
    if codec == 'gzip':
        if level is not None and not 0 <= level <= 9:
            raise ValueError('Gzip compression level must be between 0 and 9')
        return dict(compression='gzip', compression_opts=1 if level is None else level)
    if level is not None:
        raise ValueError('--output_compression_opts requires gzip compression')
    if codec == 'lzf':
        return dict(compression='lzf')
    if codec not in (None, 'none'):
        raise ValueError('Choose gzip, lzf or none for output compression')
    return {}


def create_matrix(file, key, shape, dtype, block_width, filters):
    """Keep nearby families and markers together, including narrow imputation blocks."""
    if 0 in shape:
        return file.create_dataset(key, shape, dtype=dtype, **filters)
    columns = min(128, block_width, shape[1])
    rows = min(256, shape[0], max(1, CHUNK_BYTES // (columns * np.dtype(dtype).itemsize)))
    return file.create_dataset(key, shape, dtype=dtype, chunks=(rows, columns), **filters)


def metadata_options(key, shape, dtype, filters):
    """Store large BIM columns separately so looking up alleles need only read those fields."""
    itemsize = np.dtype(dtype).itemsize
    if not filters or not shape or np.prod(shape, dtype=np.int64) * itemsize < 8192:
        return {}
    if key == 'bim_values':
        return dict(chunks=(min(shape[0], max(1, CHUNK_BYTES // itemsize)), 1), **filters)
    return filters


def write_metadata(file, key, value, filters):
    info = np.asarray(value)
    file.create_dataset(key, data=value, **metadata_options(key, info.shape, info.dtype, filters))


def _deflate_tile(source, shape, dtype, level):
    # HDF5 stores complete chunks including padding outside the logical extent.
    if source.shape == shape:
        tile = np.ascontiguousarray(source, dtype=dtype)
    else:
        tile = np.zeros(shape, dtype=dtype)
        tile[:source.shape[0], :source.shape[1]] = source
    return zlib.compress(tile, level)


def write_matrix_block(dest, target, source, order=None, threads=1):
    """Convert in bounded tiles. Only the calling thread writes to HDF5."""
    if not source.size:
        return
    rows, cols = dest.chunks
    workers = min(8, threads)
    if (workers > 1 and isinstance(target, slice) and order is None
            and target.start % cols == 0 and (target.stop % cols == 0 or target.stop == dest.shape[1])
            and dest.compression == 'gzip' and dest.id.get_create_plist().get_nfilters() == 1
            and source.size * dest.dtype.itemsize >= 512 * 1024):
        # Independent DEFLATE streams are the standard HDF5 gzip filter payload.
        # The queue bounds uncommitted buffers even on million-family inputs.
        offsets = product(range(0, len(source), rows), range(0, source.shape[1], cols))
        chunks, dtype, level = dest.chunks, dest.dtype, dest.compression_opts
        with ThreadPoolExecutor(max_workers=workers) as pool:
            pending = deque()
            for row, col in offsets:
                values = source[row:row + rows, col:col + cols]
                task = pool.submit(_deflate_tile, values, chunks, dtype, level)
                pending.append(((row, target.start + col), task))
                if len(pending) >= workers * 2:
                    offset, task = pending.popleft()
                    dest.id.write_direct_chunk(offset, task.result())
            for offset, task in pending:
                dest.id.write_direct_chunk(offset, task.result())
        return

    # Partial or scattered output columns need HDF5's normal read/modify/write path.
    # Round floating-point values in NumPy just as in the original block writer.
    row_bytes = source.shape[1] * max(source.dtype.itemsize, dest.dtype.itemsize)
    batch = max(1, 8 * 1024**2 // max(1, row_bytes))
    for start in range(0, len(source), batch):
        tile = source[start:start + batch]
        if order is not None:
            tile = tile[:, order]
        dest[start:start + len(tile), target] = np.ascontiguousarray(tile, dtype=dest.dtype)


def write_complete_imputation(file, values, *, codec='gzip', level=None, dosage_dtype=None,
                              threads=1, encoding='float', frequencies=None, dosage_scale=1):
    """Write simulation or native imputation results without changing their logical dtype."""
    from snipar.imputation.allele_storage import DOSAGES, create_allele_matrix, write_allele_block
    from snipar.imputation.variant_index import write_variant_index

    if encoding not in ('float', 'allele-count'):
        raise ValueError('Unknown imputation encoding')
    filters = compression_options(codec, level)
    for key, data in values.items():
        if key not in FAMILY_MARKER_FIELDS:
            write_metadata(file, key, data, filters)
    for key in ('imputed_par_gts', 'robust_imputed_par_gts', 'num_observed_parental_alleles',
                'num_expected_observed_parental_alleles'):
        if key not in values:
            continue
        data = np.asarray(values[key])
        dtype = data.dtype if dosage_dtype is None else np.dtype(dosage_dtype)
        width = data.shape[1]
        if encoding == 'allele-count' and key in DOSAGES:
            if 'standard_f' in file:
                freq = file['standard_f']
            elif 'allele_count_frequency' in file:
                freq = file['allele_count_frequency']
            else:
                freq = file.create_dataset('allele_count_frequency', shape=(width,), dtype='<f8',
                                           fillvalue=np.nan, data=frequencies)
            if freq.shape != (width,):
                raise ValueError('The storage frequency must have one entry per marker')
            reference = 'imputed_par_gts' if key == 'robust_imputed_par_gts' and 'imputed_par_gts' in file else None
            dest = create_allele_matrix(file, key, data.shape, dtype, width, filters, freq, dosage_scale, reference)
            write_allele_block(dest, slice(0, width), data, freq[:],
                               reference=None if reference is None else values[reference])
        else:
            dest = create_matrix(file, key, data.shape, dtype, width, filters)
            write_matrix_block(dest, slice(0, width), data, threads=threads)
    if 'bim_values' in file and 'bim_columns' in file:
        write_variant_index(file, filters=filters)


def write_imputation_file(path, values, **options):
    """Publish a complete HDF5 file only after its datasets and indexes are closed."""
    path = Path(path)
    with TemporaryDirectory(prefix='.snipar-impute-', dir=path.parent) as directory:
        staging = Path(directory) / 'output.hdf5'
        with h5py.File(staging, 'w') as file:
            write_complete_imputation(file, values, **options)
        try:
            copymode(path, staging)
        except FileNotFoundError:
            pass
        os.replace(staging, path)


_MARKER_ROWS = {"bim_values"}
_MARKER_COLUMNS = FAMILY_MARKER_FIELDS | {"maf_coefs"}
_MARKER_VECTORS = {
    "pos", "non_duplicates", "ratio_ibd0", "mendelian_error_ratio",
    "estimated_genotyping_error", "parent_ratio_backup", "sib_ratio_backup",
    "posterior_num_sibships", "hbd_num_sibships",
    "standard_f", "maf_TSS", "maf_RSS1", "maf_RSS2", "maf_R2_1", "maf_R2_2",
    "maf_larger1", "maf_less0",
}


def write_imputation_block(file, values, target, total, bim_dtype, filters, order=None, threads=1,
                 encoding="float", block_width=None):
    """Write retained SNPs in bounded row tiles to the final HDF5 layout."""
    from snipar.imputation.allele_storage import DOSAGES, create_allele_matrix, write_allele_block

    if encoding == "allele-count" and "standard_f" not in file:
        file.create_dataset("standard_f", shape=(total,), dtype=values["standard_f"].dtype,
                            **metadata_options("standard_f", (total,), values["standard_f"].dtype, filters))
    for key, source in values.items():
        if key in _MARKER_COLUMNS:
            axis = 1
        elif key in _MARKER_ROWS or key in _MARKER_VECTORS:
            axis = 0
        else:
            if key not in file:
                write_metadata(file, key, source, filters)
            continue
        source = np.asarray(source)
        if key not in file:
            shape = list(source.shape)
            shape[axis] = total
            if key in FAMILY_MARKER_FIELDS:
                width = block_width or source.shape[1]
                if encoding == "allele-count" and key in DOSAGES:
                    reference = "imputed_par_gts" if key == "robust_imputed_par_gts" else None
                    create_allele_matrix(file, key, shape, np.float16, width, filters, file["standard_f"],
                                        reference=reference)
                else:
                    create_matrix(file, key, shape, np.float16, width, filters)
            else:
                dtype = bim_dtype if key == "bim_values" else source.dtype
                file.create_dataset(key, shape, dtype=dtype, **metadata_options(key, shape, dtype, filters))
            if key in ("num_observed_parental_alleles", "num_expected_observed_parental_alleles"):
                file[key].attrs["quantity"] = "observed_physical_parental_homologs"
        dest = file[key]
        if axis == 0:
            dest[target] = source if order is None else source[order]
        elif encoding == "allele-count" and key in DOSAGES:
            reference = values.get("imputed_par_gts") if key == "robust_imputed_par_gts" else None
            write_allele_block(dest, target, source, values["standard_f"], order, reference)
        elif key in FAMILY_MARKER_FIELDS:
            write_matrix_block(dest, target, source, order, threads)
        else:
            batch = max(1, 8 * MIB // max(1, source.shape[1] * source.itemsize))
            for row in range(0, len(source), batch):
                tile = source[row:row + batch]
                dest[row:row + len(tile), target] = tile if order is None else tile[:, order]


def write_robust_transmissions(file, genotypes, pairs, identifiers, markers, *, mapfile,
                                chromosome, threads, width, filters, budget):
    """Persist focal-marker-excluded calls in the output BIM's order and allele coding."""
    from snipar.imputation.duo_transmit import prepare_duo_transmissions

    source_rows = np.full(genotypes.n_samples, -1, dtype=np.intp)
    source_rows[genotypes.bgen_output_rows] = genotypes.bgen_indices
    source_pairs = source_rows[pairs]
    keep = np.flatnonzero((source_pairs >= 0).all(axis=1))
    if not len(keep):
        return
    parents, children = source_pairs[keep].T
    group = file.create_group('robust_transmissions')
    for column, key in enumerate(('parent_ids', 'ids')):
        write_metadata(group, key, np.asarray([identifiers[i][column] for i in keep], dtype='S'), filters)
    raw = genotypes.bgen_markers[markers]
    flip = genotypes.flipped[markers].astype(bool)
    tile = min(2048, max(4, width - width % 4))
    packed = create_matrix(group, 'packed', (len(keep), (len(raw) + 3) // 4),
                           np.uint8, tile // 4, filters)
    row_block = min(len(keep), max(1, (1 << 20) // tile))
    with prepare_duo_transmissions(genotypes.bgen, children, parents, raw, mapfile=mapfile,
                                   threads=threads, batch_size=width, chromosome_fallback=chromosome,
                                   memory_limit=budget) as calls:
        for j in range(0, len(raw), tile):
            columns = slice(j, min(j + tile, len(raw)))
            for i in range(0, len(keep), row_block):
                rows = np.arange(i, min(i + row_block, len(keep)))
                values = calls.read(raw[columns], rows)
                code = np.where(np.isfinite(values), np.where(flip[columns], 1 - values, values), 2
                                ).astype(np.uint8)
                # Codes 0/1 are alleles, 2 is missing. Four variants per byte,
                # ordered from the least significant two bits upwards.
                output = np.full((len(rows), (code.shape[1] + 3) // 4), 0xaa, dtype=np.uint8)
                for offset in range(4):
                    part = code[:, offset::4]
                    target = output[:, :part.shape[1]]
                    shift = 2 * offset
                    target &= np.uint8(255 ^ (3 << shift))
                    target |= part << shift
                packed[i:i + len(rows), j // 4:j // 4 + output.shape[1]] = output
