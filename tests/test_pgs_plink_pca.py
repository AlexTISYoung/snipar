"""PLINK 2 allele loadings use the existing robust family score machinery."""

import gzip

import numpy as np
import pytest

from snipar.pgs import read_plink_pca_weights
from snipar.scripts import pgs
from test_pgs_robust import cohort


def test_ordered_by_id_and_allele_with_shared_reference(tmp_path):
    load = tmp_path / 'ref.eigenvec.allele.gz'
    freq = tmp_path / 'ref.afreq.gz'
    with gzip.open(load, 'wt') as f:
        f.write('#CHROM ID REF ALT PROVISIONAL_REF? A1 PC1 PC2\n'
                '1 01 A G Y A -1.5 3\n1 02 C T N C 1 4\n'
                '1 02 C T N T -3 1\n1 01 A G Y G 1.5 4\n')
    with gzip.open(freq, 'wt') as f:
        f.write('#ID REF ALT ALT_FREQS OBS_CT\n01 A G .2 200\nunused A C,G .2,.1 200\n02 C T .4 200\n')
    args = pgs.parser.parse_args(['out', '--weights', str(load), '--plink-freq', str(freq),
                                  '--beta_col', 'PC2', 'PC1'])
    panel = pgs._read_score_weights(args, robust=True)
    assert list(panel) == ['out.PC2', 'out.PC1']
    a, b = panel.values()
    assert a.snp_dict is b.snp_dict and a.a1_freq is b.a1_freq and a.alleles is b.alleles
    for key, freq, alleles, difference in [('01', .2, ['G', 'A'], [1., 3.]), ('02', .4, ['T', 'C'], [-3., -4.])]:
        i = a.snp_dict[key]
        assert a.a1_freq[i] == freq
        np.testing.assert_array_equal(a.alleles[i], alleles)
        np.testing.assert_allclose([a.weights[i], b.weights[i]], difference / np.sqrt(2 * freq * (1 - freq)))


def test_phased_scores_match_reference_centered_dosage_weights(tmp_path, cohort):
    load = tmp_path / 'ref.eigenvec.allele'
    freq = tmp_path / 'ref.afreq'
    converted = tmp_path / 'ordinary'
    with load.open('w') as l, freq.open('w') as f, converted.open('w') as b:
        l.write('#CHROM\tID\tREF\tALT\tA1\tPC1\tPC2\n')
        f.write('#CHROM\tID\tREF\tALT\tALT_FREQS\n')
        b.write('SNP A1 A2 A1_FREQ PC1 PC2\n')
        for i in range(100, 164):
            p = .2 if i % 2 else .6
            sd = np.sqrt(2 * p * (1 - p))
            l.write(f'1\tm{i}\tA\tG\tA\t-1\t{i}\n1\tm{i}\tA\tG\tG\t1\t{-i}\n')
            f.write(f'1\tm{i}\tA\tG\t{p}\n')
            b.write(f'm{i} G A {p} {2 / sd} {-2*i / sd}\n')
    flags = ['--robust', '--beta_col', 'PC1', 'PC2', '--vcf', str(cohort.vcf),
             '--pedigree', str(cohort.ped), '--map', str(cohort.genetic_map)]
    pgs.cli([str(tmp_path / 'native'), *flags, '--weights', str(load), '--plink-freq', str(freq)])
    pgs.cli([str(tmp_path / 'dosage'), *flags, '--weights', str(converted)])
    for pc in ['PC1', 'PC2']:
        original = (tmp_path / f'dosage.{pc}.pgs.txt').read_text()
        assert 'loading' in original and 'shared_paternal_haplotype' in original
        assert (tmp_path / f'native.{pc}.pgs.txt').read_text() == original


@pytest.mark.parametrize('alleles,frequency,match', [
    ('s A G A 1\n', 's A G .2\n', 'one REF'),
    ('s A G A 1\ns A G A 2\n', 's A G .2\n', 'one REF'),
    ('s A G A 1\ns A G G 2\nt A C C 1\nt A C C 2\n', 's A G .2\n', 'one REF'),
    ('s A G A 1\nt A G G 2\n', 's A G .2\n', 'matching ID'),
    ('s A G A 1\ns C G G 2\n', 's A G .2\n', 'matching ID'),
    ('s A G C 1\ns A G G 2\n', 's A G .2\n', 'A1'),
    ('s A G,T A 1\ns A G,T G 2\n', 's A G,T .2,.3\n', 'biallelic'),
    ('. A G A 1\n. A G G 2\n', '. A G .2\n', 'nonmissing'),
    ('s A G A 1\ns A G G inf\n', 's A G .2\n', 'finite'),
    ('s A G A 1\ns A G G 2\n', 's G A .2\n', 'REF and ALT must match'),
    ('s A G A 1\ns A G G 2\n', 's A G .2\ns A G .2\n', 'Duplicate SNP ID'),
    ('s A G A 1\ns A G G 2\n', 't A G .2\n', 'lacks'),
    ('s A G A 1\ns A G G 2\n', 's A G 1\n', 'strictly between'),
    ('s A G A 1\ns A G G 2\n', 's A G nan\n', 'strictly between'),
    ('s A G A 1\ns A G G 2\n', 's A G .2,.4\n', 'numeric'),
])
def test_invalid_reference(tmp_path, alleles, frequency, match):
    load = tmp_path / 'loadings'
    freq = tmp_path / 'freq'
    load.write_text('#ID REF ALT A1 PC1\n' + alleles)
    freq.write_text('#ID REF ALT ALT_FREQS\n' + frequency)
    with pytest.raises(ValueError, match=match):
        read_plink_pca_weights(load, freq, ['PC1'])


def test_plink_needs_explicit_weights_and_axes():
    with pytest.raises(ValueError, match='requires --weights'):
        pgs.cli(['out', '--pgs', 'scores', '--plink-freq', 'freq'])
    args = pgs.parser.parse_args(['out', '--weights', 'loads', '--plink-freq', 'freq'])
    with pytest.raises(ValueError, match='--beta_col'):
        pgs._read_score_weights(args, robust=True)
    with pytest.raises(ValueError, match='robust'):
        pgs._read_score_weights(args, robust=False)
