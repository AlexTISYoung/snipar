"""The optional SNP lookup preserves BIM column order and existing match rules."""
import h5py
import numpy as np
import pytest

from snipar.imputation.variant_index import INDEX, PAGES, write_variant_index
from snipar.read.variants import NoMatchingVariantsError, match_variants


def test_indexed_and_legacy_matches_agree(tmp_path):
    n = 12000
    rng = np.random.default_rng(891)
    ids = np.array([f'v{x:06}' for x in rng.permutation(n)], dtype='U20')
    observed = ids.copy()
    aliases = np.array([f'alias{x}' for x in range(n)], dtype='U20')
    # BGEN alias, duplicate imputed primary, duplicate observed primary,
    # colliding observed alias, UTF-8 ID, and a duplicate requested ID.
    ids[3] = aliases[3]
    ids[5] = ids[6]
    ids[7] = aliases[6]  # Cannot rescue an ambiguous imputed primary.
    observed[9] = observed[8]
    ids[10], aliases[10] = observed[11], observed[10]
    ids[12] = observed[12] = 'μ_variant'
    cols = np.array(['rsid', 'id', 'allele_ids', 'Chr'], dtype='S')
    values = np.column_stack((np.full(n, '.'), ids, np.full(n, 'A,G'), np.full(n, '9')))
    values[3, 2], values[12, 2] = 'G,A', 'C,T'
    alleles = np.tile(['A', 'G'], (n, 1))
    chrom, pos = np.full(n, ''), np.arange(n)
    requests = [None, observed[[3, 6, 7, 8, 9, 10, 11, 12, 13, 15, 15]],
                ['xyz', observed[3]], np.array(['\u0001', observed[4]])]
    with h5py.File(tmp_path / 'parents.hdf5', 'w') as f:
        f['bim_columns'] = cols
        f['bim_values'] = np.strings.encode(values, 'utf-8')

        def match(request):
            return match_variants(observed, chrom, pos, alleles, f, snp_ids=request, aliases=aliases)

        legacy = [match(request) for request in requests]
        write_variant_index(f)
        assert INDEX in f and PAGES in f
        for request, expected in zip(requests, legacy):
            result = match(request)
            for got, old in zip(result, expected):
                np.testing.assert_array_equal(got, old)
        selected = match(requests[1])
        np.testing.assert_array_equal(selected.observed, [3, 13])
        np.testing.assert_array_equal(selected.flipped, [True, False])
        np.testing.assert_array_equal(selected.chromosome, ['9', '9'])
        with pytest.raises(NoMatchingVariantsError, match='No alleles'):
            match(['μ_variant'])
        with pytest.raises(NoMatchingVariantsError, match='No SNPs'):
            match(['', '.', 'absent'])


def test_aligned_index_and_request_bounds(tmp_path):
    ids = np.array([f'rs{x}' for x in range(6000)])
    alleles = np.tile(['A', 'T'], (len(ids), 1))
    positions = np.arange(len(ids))
    with h5py.File(tmp_path / 'parents.hdf5', 'w') as f:
        f['bim_columns'] = np.array(['allele1', 'rsid', 'allele2'], dtype='S')
        f['bim_values'] = np.column_stack((alleles[:, 0], ids, alleles[:, 1])).astype('S')
        write_variant_index(f, memory_limit=1024)
        assert INDEX not in f
        write_variant_index(f, filters={})
        assert f[INDEX].compression is None
        for kwargs, wanted in [({}, positions), ({'start': 901, 'end': 931}, positions[901:931])]:
            match = match_variants(ids, positions, positions, alleles, f, **kwargs)
            np.testing.assert_array_equal(match.observed, wanted)
            np.testing.assert_array_equal(match.imputed, wanted)
        # Reversing observed marker order must still use imputation column order.
        result = match_variants(ids[::-1], positions, positions, alleles, f)
        np.testing.assert_array_equal(result.observed, positions[::-1])
        np.testing.assert_array_equal(result.imputed, positions)
