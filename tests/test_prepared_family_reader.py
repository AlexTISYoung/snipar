import h5py
import numpy as np
import pytest
from bed_reader import to_bed

import snipar.read as read
from snipar.read.family import IdIndex, _read_imputed, read_imputed_matrix
from snipar.read.variants import NoMatchingVariantsError


def test_joint_plan_counts_unphenotyped_members_and_excludes_parentless_sibships_from_duohmm():
    from snipar.read.family import observed_robust_plan, PATERNAL_DUO, SIBSHIP

    samples = np.array(['orphan2', 'one3', 'dad', 'one1', 'orphan1', 'one2', 'orphan3'])
    ped = np.array([['A', iid, 'unknown_f', 'unknown_m'] for iid in ('orphan1', 'orphan2', 'orphan3')]
                   + [['B', iid, 'dad', 'unknown_b'] for iid in ('one1', 'one2', 'one3')])
    plan = observed_robust_plan(ped, samples, ['one3', 'orphan2'])
    np.testing.assert_equal(plan.robust_design, [SIBSHIP, SIBSHIP])
    np.testing.assert_equal(plan.sibling_parent_roles, [PATERNAL_DUO, -1])
    np.testing.assert_equal(np.diff(plan.member_offsets), [3, 3])
    np.testing.assert_equal(plan.joint_offsets, [0, 3])
    pairs = samples[plan.observed[plan.joint_pairs]]
    assert set(pairs[:, 0]) == {'one1', 'one2', 'one3'}
    np.testing.assert_equal(pairs[:, 1], ['dad'] * 3)
    np.testing.assert_equal(pairs[plan.joint_targets, 0], ['one3'])


@pytest.mark.parametrize('model', ['off', 'overlap', 'joint'])
def test_one_parent_sibship_keeps_each_observed_contrast_independently(tmp_path, model):
    from contextlib import ExitStack
    from snipar.gwas import _observed_robust_batch
    from snipar.read.family import MATERNAL_DUO, PATERNAL_DUO
    from snipar.vcf import _PhasedWriter

    names = ['fc', 'fs', 'dad', 'mc', 'ms', 'mom', 'other']
    pedigree = np.array([['F', child, 'dad', 'untyped_m'] for child in ('fc', 'fs')]
                        + [['M', child, 'untyped_f', 'mom'] for child in ('mc', 'ms')])
    # First locus: both parents missing; second: both unphenotyped siblings
    # missing; third: every relative present. Values count the REF allele.
    ref = np.array([[1, 2, -1, 1, 0, -1, 2], [1, -1, 2, 1, -1, 0, 0], [1, 2, 2, 1, 0, 0, 2]])
    path = tmp_path / 'family.bgen'
    with ExitStack() as stack:
        writer = _PhasedWriter(stack, path, [name.encode() for name in names])
        for i, row in enumerate(ref):
            a = np.where(row < 0, -1, row == 0).astype(np.int8)
            b = np.where(row < 0, -1, row < 2).astype(np.int8)
            writer.write(b'1', i + 1, f'v{i}'.encode(), b'A', b'G', a, b)
        writer.finish()
    with read.prepare_gts_matrix(ped=pedigree, bgenfile=path, ids=np.array(['mc', 'fc']),
                                 observed_robust=True, sibling_transmissions=model != 'off',
                                 sibling_transmission_model='overlap' if model == 'overlap' else 'joint') as reader:
        plan, = reader.sample_plans
        variants = reader.match_variants()
        g = reader.read(variants)
        g.compute_freqs()
        np.testing.assert_equal(g.gts.data[:, 1], [[.5, np.nan, .5], [1.5, np.nan, 1.5]])
        if model != 'off':
            np.testing.assert_equal(plan.sibling_parent_roles, [MATERNAL_DUO, PATERNAL_DUO])
            np.testing.assert_equal(g.gts.data[:, 2], [[np.nan, 0, 0], [np.nan, 2, 2]])
            assert len(plan.observed) == 6
        else:
            assert plan.sibling_parent_roles is None and len(plan.observed) == 4

        if model == 'joint':
            np.testing.assert_equal(np.array(names)[plan.observed[plan.joint_pairs]], [
                ['fc', 'dad'], ['fs', 'dad'], ['mc', 'mom'], ['ms', 'mom']])
            np.testing.assert_equal(plan.joint_targets, [2, 0])

        class Transmissions:
            n_duos = 4 if model == 'joint' else 2

            def read(self, markers, duo_rows=None, *, other_parent=False):
                if model == 'overlap':
                    return np.array([[np.nan, 0, np.nan], [np.nan, 1, 1]])[:, markers]
                known = [[np.nan, 1, 1], [np.nan, np.nan, 1], [np.nan, 0, np.nan], [np.nan, np.nan, 0]]
                other = [[np.nan, 0, 0], [np.nan, np.nan, 1], [np.nan, 1, np.nan], [np.nan, np.nan, 0]]
                return np.array(other if other_parent else known)[duo_rows][:, markers]

        class Fit:
            def fit(self, dosage, sibling_transmissions=None, sibling_joint=None):
                if model != 'off':
                    np.testing.assert_equal(sibling_transmissions[:, 0],
                                            [[np.nan, 0, np.nan], [np.nan, 1, 1]])
                    np.testing.assert_equal(sibling_transmissions[:, 1], dosage[:, 2])
                else:
                    assert sibling_transmissions is None
                if model == 'joint':
                    expected = np.full((2, 3, 3), np.nan)
                    # The unphenotyped paternal sibling contributes U=1 to
                    # the mean. One confidently called maternal sibling alone
                    # cannot generate a joint observation for the proband.
                    expected[1, :, 2] = [1, 2, .5]
                    np.testing.assert_equal(sibling_joint, expected)
                else:
                    assert sibling_joint is None
                return None, None, None

        worker = dict(reader=reader, robust_gls=Fit(), transmissions=Transmissions() if model != 'off' else None)
        _, retained, *_ = _observed_robust_batch(g, variants, worker, min_maf=.01, max_missing=0)
        np.testing.assert_equal(retained, ['v0', 'v1', 'v2'] if model != 'off' else ['v0', 'v2'])


def _bed(path, ids, variants, values):
    to_bed(path, np.asarray(values, dtype=np.float32), count_A1=True, properties=dict(
        iid=ids, sid=variants, chromosome=['1'] * len(variants), bp_position=np.arange(len(variants)) + 1,
        allele_1=['A'] * len(variants), allele_2=['G'] * len(variants),
    ))


def test_prepared_reader_reuses_plan_and_reads_only_relevant_relatives(tmp_path, monkeypatch):
    path = tmp_path / 'family.bed'
    ids = ['sib', 'unrelated', 'mother', 'child', 'father', 'not_a_sibling']
    values = [[0, 2, np.nan], [2, 2, 2], [1, 2, 1], [2, 0, 1], [0, 1, np.nan], [1, 1, 1]]
    _bed(path, ids, ['z', 'a', 'b'], values)
    pedigree = np.array([['family', 'child', 'father', 'mother'], ['family', 'sib', 'father', 'mother']])
    with read.prepare_gts_matrix(bedfile=path, ped=pedigree, ids=['child'], sib=True) as reader:
        plan = reader.sample_plans
        assert reader.group_shapes == ((1, 4),)
        assert reader.n_observed == 4
        variants = reader.match_variants(match_snp_ids=True)
        np.testing.assert_array_equal(variants.sid, ['z', 'a', 'b'])
        chunks = [reader.read(variants.subset(slice(i, i + 1))).gts.data for i in range(3)]
        order_f = reader.read(variants, order='F').gts.data
        np.testing.assert_array_equal(np.concatenate(chunks, axis=2), order_f)
        np.testing.assert_array_equal(order_f[0], np.asarray(values)[[3, 0, 4, 2]])
    monkeypatch.setattr(read, '_sample_plan', lambda *args, **kwargs: pytest.fail('Rebuilt sample plan'))
    with read.prepare_gts_matrix(bedfile=path, sample_plans=plan) as reader:
        assert reader.sample_plans is plan
        np.testing.assert_array_equal(reader.read(variants).gts.data, order_f)


def test_variant_metadata_can_be_read_without_building_family_plan(tmp_path):
    path = tmp_path / 'duplicates.bed'
    _bed(path, ['a', 'b'], ['z', 'dup', 'a', 'dup'], [[0, 1, 2, 1], [2, 2, 2, 0]])
    with read.prepare_gts_matrix(bedfile=path) as reader:
        np.testing.assert_array_equal(reader.observed_variants.sid, ['z', 'dup', 'a', 'dup'])
        np.testing.assert_array_equal(reader.match_variants().sid, ['a', 'z'])
        np.testing.assert_array_equal(reader.match_variants(match_snp_ids=True).sid, ['z', 'a'])
        with pytest.raises(NoMatchingVariantsError):
            reader.match_variants(['dup'])


def test_sample_id_index_retains_last_duplicate_and_uses_int32():
    lookup = IdIndex(np.array(['12', '13', '02', '12', '14', '02']))
    rows = lookup.lookup(['02', '00', '14', '13', '12', '19'])
    assert rows.dtype == np.int32
    np.testing.assert_array_equal(rows, [5, -1, 4, 1, 3, -1])


@pytest.mark.parametrize('fixed_bytes', [False, True])
def test_imputed_pedigree_decodes_utf8_and_skips_control_families(tmp_path, fixed_bytes):
    path = tmp_path / 'family.h5'
    names = [['FID', 'IID', 'FATHER_ID', 'MOTHER_ID'],
             ['008', 'zoë', 'Ø', '0'], ['_o_008', 'zoë', 'Ø', '0']]
    with h5py.File(path, 'w') as handle:
        for name, data in [('pedigree', names), ('families', ['008', '_o_008'])]:
            encoded = (np.char.encode(np.asarray(data), 'utf-8').astype('S24') if fixed_bytes
                       else np.asarray(data, dtype=h5py.string_dtype('utf-8')))
            handle.create_dataset(name, data=encoded)
    for include_controls in (False, True):
        ped, fams = read.build_ped_from_par_gts(path, include_controls=include_controls)
        np.testing.assert_array_equal(ped, names[1:] if include_controls else names[1:2])
        assert ped.dtype == np.dtype('U6')
        np.testing.assert_array_equal(fams, ['008', '_o_008'])


def test_imputed_string_reader_handles_empty_and_padded_multiblock_arrays(tmp_path):
    with h5py.File(tmp_path / 'strings.h5', 'w') as handle:
        empty = handle.create_dataset('empty', shape=(0, 4), dtype='S77')
        assert read._read_hdf_strings(empty, start=1).shape == (0, 4)
        families = handle.create_dataset('families', shape=(16392,), dtype='S64', fillvalue=b'007')
        families[-1] = 'søren'.encode()
        result = read._read_hdf_strings(families)
    assert result.dtype == np.dtype('U5')
    assert np.all(result[:-1] == '007') and result[-1] == 'søren'


def test_king_duplicate_filter_uses_chunks_and_preserves_leading_zeros(tmp_path, monkeypatch):
    path = tmp_path / 'king.seg'
    path.write_text('ID1\tID2\tInfType\n003\t002\tFS\n001\t002\tDup/MZ\n004\t003\tDup/MZ\n')
    read_csv = read.pd.read_csv

    def small_chunks(*args, **kwargs):
        assert kwargs.get('chunksize')
        return read_csv(*args, **dict(kwargs, chunksize=2))

    monkeypatch.setattr(read.pd, 'read_csv', small_chunks)
    ids = np.array(['004', '003', '001', '1', '002'])
    np.testing.assert_array_equal(read._exclude_duplicate_twins(ids, path), ['003', '1', '002'])


def test_h5_gather_handles_sparse_rows_and_reordered_duplicate_variants(tmp_path):
    values = np.arange(120, dtype=np.float64).reshape(12, 10)
    path = tmp_path / 'imputed.h5'
    with h5py.File(path, 'w') as handle:
        dataset = handle.create_dataset('calls', data=values, chunks=(4, 3))
        for rows in ([1, 2, 3], [0, 2, 6, 9, 11], [11, 1, 1, 5], []):
            for columns in ([1, 4, 8], [3, 4, 5], [9, 1, 1], []):
                actual = _read_imputed(dataset, np.array(rows, dtype=int), np.array(columns, dtype=int))
                assert actual.dtype == np.float32
                np.testing.assert_array_equal(actual, values[np.ix_(rows, columns)])
        values[1, 2] = 1. + 2. ** -40
        dataset[1, 2] = values[1, 2]
        mask = np.isin(np.arange(10), [2, 6, 9])
        for rows, columns in ((slice(9, 0, -2), mask), ([-1, 1, 1], None), ([], slice(None))):
            result = read_imputed_matrix(dataset, rows, columns)
            expected = values[rows] if columns is None else values[rows][:, columns]
            assert result.dtype == values.dtype
            np.testing.assert_array_equal(result, expected)


def test_sparse_compressed_gather_skips_unrequested_hdf5_chunks(tmp_path, monkeypatch):
    rows = np.array([2, 4, 117, 191, 193, 511])
    columns = np.array([53, 55, 173, 179, 400])
    chunks = (32, 16)
    requests = []
    getitem = h5py.Dataset.__getitem__
    read_direct = h5py.Dataset.read_direct

    def record_getitem(dataset, key, *args, **kwargs):
        requests.append(key)
        return getitem(dataset, key, *args, **kwargs)

    def record_direct(dataset, dest, source_sel=None, dest_sel=None):
        requests.append(source_sel)
        return read_direct(dataset, dest, source_sel=source_sel, dest_sel=dest_sel)

    values = np.linspace(0, 2, 512 * 512, dtype=np.float32).reshape(512, 512).astype(np.float16)
    values[rows[0], columns[-1]] = np.nan
    with h5py.File(tmp_path / 'compressed.h5', 'w') as handle:
        dataset = handle.create_dataset('dosages', data=values, chunks=chunks, compression='gzip')
        monkeypatch.setattr(h5py.Dataset, '__getitem__', record_getitem)
        monkeypatch.setattr(h5py.Dataset, 'read_direct', record_direct)
        result = _read_imputed(dataset, rows, columns)
    np.testing.assert_array_equal(result, values[np.ix_(rows, columns)])
    touched = set()
    for row_slice, col_slice in requests:
        row_chunks = range(row_slice.start // chunks[0], (row_slice.stop - 1) // chunks[0] + 1)
        col_chunks = range(col_slice.start // chunks[1], (col_slice.stop - 1) // chunks[1] + 1)
        touched.update((r, c) for r in row_chunks for c in col_chunks)
    assert touched == {(r // chunks[0], c // chunks[1]) for r in rows for c in columns}


def test_prepared_reader_threads_preserve_family_design(tmp_path):
    rng = np.random.default_rng(37)
    families, loci = 1400, 120
    labels = np.array([f'{i:05}' for i in range(families)])
    children_a = np.char.add('A', labels)
    children_b = np.char.add('B', labels)
    dads = np.char.add('D', labels)
    moms = np.char.add('M', labels)
    ids = np.concatenate((children_a, children_b, dads, moms))
    values = rng.integers(0, 3, size=(len(ids), loci), dtype=np.int8).astype(np.float32)
    values[:4, :2] = np.nan
    path = tmp_path / 'parallel.bed'
    _bed(path, ids, [f'rs{i:04}' for i in range(loci)], values)
    ped = np.concatenate((np.column_stack((labels, children_a, dads, moms)),
                          np.column_stack((labels, children_b, dads, moms))))
    with read.prepare_gts_matrix(bedfile=path, ped=ped, sib=True, num_threads=1) as serial:
        variants = serial.match_variants(match_snp_ids=True)
        plan = serial.sample_plans
        expected = serial.read(variants).gts
    with read.prepare_gts_matrix(bedfile=path, sample_plans=plan, num_threads=2) as parallel:
        actual = parallel.read(variants).gts
    assert expected.size >= 1_000_000  # Exercise the parallel assembly threshold.
    np.testing.assert_array_equal(actual.data, expected.data)
    np.testing.assert_array_equal(actual.mask, expected.mask)


def test_prepared_reader_imputes_flipped_alleles_and_keeps_robust_counts(tmp_path):
    bed = tmp_path / 'observed.bed'
    ids = ['child2', 'mother', 'dad', 'child1', 'child3']
    vals = np.array([[1, 0, 2], [2, 0, 1], [0, 2, 1], [2, 1, 0], [0, 2, 1]])
    _bed(bed, ids, ['b', 'c', 'a'], vals)
    imputation = tmp_path / 'imputed.h5'
    with h5py.File(imputation, 'w') as handle:
        handle['pedigree'] = np.array([
            ['FID', 'IID', 'FATHER_ID', 'MOTHER_ID', 'has_father', 'has_mother'],
            ['fam2', 'child2', 'missing-father', 'mother', 'False', 'True'],
            ['fam3', 'child3', 'other-father', 'other-mother', 'False', 'False'],
            ['fam1', 'child1', 'dad', 'mother', 'True', 'True'],
        ], dtype='S')
        handle['families'] = np.array(['fam3', 'unused', 'fam2'], dtype='S')
        handle['bim_columns'] = np.array(['id', 'allele1', 'allele2'], dtype='S')
        handle['bim_values'] = np.array([['a', 'A', 'G'], ['b', 'G', 'A']], dtype='S')
        handle['imputed_par_gts'] = [[.25, .75], [0., 0.], [1.25, .50]]
        handle['num_observed_parental_alleles'] = [[1, 2], [0, 0], [3, 3]]
        transmissions = handle.create_group('robust_transmissions')
        # Child and parent must both match, even when a control family refers to
        # a second parent of the same offspring. SNP b reverses the allele axis.
        transmissions['ids'] = np.asarray(['other', 'child2', 'child2'], dtype='S')
        transmissions['parent_ids'] = np.asarray(['dad', 'wrong', 'mother'], dtype='S')
        transmissions['packed'] = np.array([[0], [4], [1]], dtype=np.uint8)
    with read.prepare_gts_matrix(bedfile=bed, par_gts_f=imputation, robust=True,
                                 ids=['child1', 'child2', 'child3']) as reader:
        variants = reader.match_variants()
        assert reader.n_imputed == 2
        assert reader.n_samples == 3
        requested = variants.subset([1, 0, 1])
        np.testing.assert_array_equal(reader.read_saved_transmissions(requested), [[1, 1, 1]])
        genotypes = reader.read(variants)
    np.testing.assert_array_equal(variants.sid, ['a', 'b'])
    np.testing.assert_array_equal(variants.flipped, [False, True])
    np.testing.assert_array_equal(genotypes.gts.data, [
        [[0, 2], [1, 0], [1, 2]],
        [[2, 1], [1.25, 1.50], [1, 2]],
        [[1, 0], [.25, 1.25], [.25, 1.25]],
    ])
    np.testing.assert_array_equal(genotypes.num_obs_par_al, [[4, 4], [3, 3], [1, 2]])


def test_native_bgen_dosage_matches_probability_calculation(tmp_path):
    pytest.importorskip('bgen')
    from pathlib import Path
    from shutil import copyfile
    from snipar.bgen_io import BgenFile

    source = Path(__file__).resolve().parents[1] / 'snipar/example/example_data/chr_1.bgen'
    path = tmp_path / 'native.bgen'
    copyfile(source, path)
    with BgenFile(path) as reader:
        inds = [7, -1, 7], [2, 0, 0, 3]
        probabilities = reader.read(inds, np.float32)
        dosage = reader.read_dosage(*inds, order='C')
    assert dosage.flags.c_contiguous
    np.testing.assert_array_equal(dosage, probabilities[..., 0] + probabilities[..., 2])
