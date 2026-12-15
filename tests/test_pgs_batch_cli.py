"""Command line validation and per-score phenotype fits for robust PGS panels."""

import gzip

import numpy as np
import pytest

from snipar import sumstats
from snipar.scripts import pgs
from test_pgs_robust import cohort


def test_wide_loadings_read_once_and_share_index(tmp_path, monkeypatch):
    path = tmp_path / 'loadings'
    path.write_text('SNP A1 A2 PC1 PC2 PC3 A1_FREQ\n01 C T 1 2 0 .2\n02 A G -3 4 7 .5\n')
    calls = []
    read = sumstats.read_columns

    def counted(*args, **kwargs):
        calls.append(args[0])
        return read(*args, **kwargs)

    monkeypatch.setattr(sumstats, 'read_columns', counted)
    args = pgs.parser.parse_args(['out', '--weights', str(path), '--beta_col', 'PC2', 'PC1', 'PC3'])
    scores = pgs._read_score_weights(args, robust=True)
    assert list(scores) == ['out.PC2', 'out.PC1', 'out.PC3']
    assert calls == [str(path)]
    a, b, c = scores.values()
    assert a.snp_dict is b.snp_dict and a.alleles is b.alleles and a.a1_freq is b.a1_freq
    assert a.snp_dict == {'01': 0, '02': 1} and c.snp_dict == {'02': 0}
    np.testing.assert_array_equal(a.weights, [2, 4])
    np.testing.assert_array_equal(b.weights, [1, -3])
    np.testing.assert_array_equal(c.a1_freq, [.5])


def test_multi_file_labels_and_single_score_prefix(tmp_path):
    paths = (tmp_path / 'PC1.weights.tsv.gz', tmp_path / 'PC2.weights.txt')
    text = 'SNP A1 A2 v\n01 A G 2\n'
    with gzip.open(paths[0], 'wt') as f:
        f.write(text)
    paths[1].write_text(text)
    base = ['out', '--beta_col', 'v', '--weights', str(paths[0])]
    single = pgs.parser.parse_args(base)
    assert single.weights == str(paths[0])
    assert list(pgs._read_score_weights(single, robust=True)) == ['out']
    assert pgs._read_score_weights(single).snp_dict == {'01': 0}
    both = pgs.parser.parse_args([*base, '--weights', str(paths[1])])
    assert list(pgs._read_score_weights(both, robust=True)) == ['out.PC1', 'out.PC2']


@pytest.mark.parametrize('flags,error', [
    (['--beta_col', 'A', 'A'], 'distinct'),
    (['--beta_col', 'A', '../B'], 'score names'),
    (['--weights', 'other/PC1.tsv'], 'distinct'),
    (['--weights', 'PC2.txt', '--beta_col', 'A', 'B'], 'one --weights file'),
    (['--beta_col', 'A', 'B', '--fit_sib'], 'robust'),
])
def test_bad_score_lists_fail_before_reading_genotypes(flags, error, cohort):
    with pytest.raises(ValueError, match=error):
        pgs.cli(['out', '--vcf', 'unused', '--pedigree', str(cohort.ped), '--weights', 'PC1.weights.txt', *flags])


def test_check_each_score_before_writing(tmp_path, cohort):
    src = tmp_path / 'weights'
    flags = [str(tmp_path / 'out'), '--vcf', str(cohort.vcf), '--pedigree', str(cohort.ped),
             '--map', str(cohort.genetic_map), '--weights', str(src), '--beta_col', 'PC1', 'PC2']
    src.write_text('SNP A1 A2 PC1 PC2\nm100 A G 1 0\n')
    with pytest.raises(ValueError, match='nonzero.*PC2'):
        pgs.cli(flags)
    src.write_text('SNP A1 A2 PC1 PC2\nm100 A G 1 0\nabsent A G 0 2\n')
    with pytest.raises(ValueError, match='matching alleles.*PC2'):
        pgs.cli(flags)
    assert not list(tmp_path.glob('out*.pgs.txt'))


def test_fits_are_separate_and_match_single_commands(tmp_path, cohort):
    wide = tmp_path / 'wide.txt'
    rows = cohort.weights.read_text().splitlines()[1:]
    with wide.open('w') as f:
        print('SNP A1 A2 PC1 PC2', file=f)
        for row, other in zip(rows, reversed(rows)):
            print(row, other.split()[-1], file=f)
    flags = ['--weights', str(wide), '--vcf', str(cohort.vcf), '--pedigree', str(cohort.ped),
             '--map', str(cohort.genetic_map), '--phenofile', str(cohort.phenotype),
             '--covar', str(cohort.covar), '--robust', '--beta_col']
    prefix = str(tmp_path / 'multi')
    both = pgs.cli([prefix, *flags, 'PC1', 'PC2'])
    assert not (tmp_path / 'multi.pgs.txt').exists()
    for axis in ('PC1', 'PC2'):
        full = f'{prefix}.{axis}'
        single = pgs.cli([str(tmp_path / axis), *flags, axis])
        assert (tmp_path / f'multi.{axis}.effects.txt').is_file()
        assert (tmp_path / f'{axis}.effects.txt').is_file()
        for key in ('estimate', 'se', 'covariance'):
            np.testing.assert_allclose(both[full][key], single[key], atol=1e-7)
