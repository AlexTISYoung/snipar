import h5py
import numpy as np
import pytest

from snipar.imputation.allele_storage import create_allele_matrix, read_allele_matrix, write_allele_block
from snipar.imputation.storage import compression_options, write_complete_imputation
from snipar.scripts import family, impute


@pytest.mark.parametrize('dtype', [np.float16, np.float32, np.float64])
def test_four_bit_codes_literals_reference_and_arbitrary_selection(tmp_path, dtype):
    rng = np.random.default_rng(54090)
    n, m = 513, 193
    f = rng.uniform(0.02, .98, m)
    # One missing parent, the average of two missing parents, posterior
    # mixtures, and an entire tile where PC-specific estimates predominate.
    x = np.broadcast_to(f, (n, m)).copy()
    x[::3] = (2 + f) / 2
    x[1::5] = 1 + f
    x[4::9] = rng.uniform(size=x[4::9].shape)
    x[:256, 128:] = rng.uniform(size=(256, m - 128))
    x = x.astype(dtype)
    x[0, :3] = [-0., np.inf, np.nan]
    unsigned = np.dtype(f'u{x.itemsize}')
    x.view(unsigned)[1, 0] = np.array(np.nan, dtype).view(unsigned) + 1
    hard = x.copy()
    hard[2::7] = 2
    fields = dict(standard_f=f, imputed_par_gts=x, robust_imputed_par_gts=hard)
    with h5py.File(tmp_path / 'example.hdf5', 'w') as h:
        write_complete_imputation(h, fields, encoding='allele-count')
    with h5py.File(tmp_path / 'example.hdf5') as h:
        rows = [512, 1, 257, 1, 0]
        cols = [190, 0, 1, 2, 170, 0]
        for key, expected in [('imputed_par_gts', x), ('robust_imputed_par_gts', hard)]:
            g = h[key]
            assert g['frequency'].id == h['standard_f'].id
            assert g['codes'].shape == ((n+1)//2, m)
            assert g['codes'].dtype == np.uint8
            np.testing.assert_array_equal(read_allele_matrix(g).view(unsigned), expected.view(unsigned))
            got = read_allele_matrix(g, rows, cols)
            np.testing.assert_array_equal(got.view(unsigned), expected[np.ix_(rows, cols)].view(unsigned))
            assert read_allele_matrix(g, [], cols, np.float32).shape == (0, len(cols))
            with pytest.raises(IndexError):
                read_allele_matrix(g, [n], [0])
        assert np.all(h['imputed_par_gts/codes'][:128, 128:] == 255)
        assert np.any(h['robust_imputed_par_gts/codes'][:] == 238)


def test_literal_chunks_unallocated_and_permuted_writes(tmp_path):
    n, m = 267, 303
    f = np.linspace(.08, .77, m)
    x = np.broadcast_to(1 + f, (n, m))
    with h5py.File(tmp_path / 'sparse.h5', 'w') as h:
        ds = h.create_dataset('standard_f', data=f)
        g = create_allele_matrix(h, 'imputed_par_gts', (n, m), np.float16, 73, {}, ds)
        for subset in (np.arange(m-1, -1, -2), np.arange(m-2, -1, -2)):
            order = np.argsort(subset)
            write_allele_block(g, subset[order], x[:, subset], f[subset], order)
        assert g['literals'].id.get_storage_size() == 0
        np.testing.assert_array_equal(read_allele_matrix(g), x.astype(np.float16))


@pytest.mark.parametrize('codec,level', [('none', None), ('lzf', None), ('gzip', 0), ('gzip', 4)])
def test_float_layout_preserves_values_and_parallel_partial_edges(tmp_path, codec, level):
    rng = np.random.default_rng(1231)
    values = rng.uniform(-1, 2, (871, 418))
    values[3, 14:16] = [np.nan, -0.]
    with h5py.File(tmp_path / 'matrix.h5', 'w') as h:
        write_complete_imputation(h, {'imputed_par_gts': values}, codec=codec, level=level,
                                  dosage_dtype=np.float16, threads=4)
    with h5py.File(tmp_path / 'matrix.h5') as h:
        d = h['imputed_par_gts']
        assert d.compression == (None if codec == 'none' else codec)
        assert d.chunks == (256, 128)
        np.testing.assert_array_equal(d[:].view('u2'), values.astype(np.float16).view('u2'))


def test_storage_options():
    for parser in (family.parser, impute.parser):
        assert parser.get_default('output_compression') == 'gzip'
        assert parser.get_default('imputation_encoding') == 'float'
    for codec, level in [('gzip', -1), ('gzip', 11), ('lzf', 1), ('none', 1)]:
        with pytest.raises(ValueError):
            compression_options(codec, level)
