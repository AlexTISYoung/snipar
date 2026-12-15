"""Exercise KING-based pedigree input through the GWAS and PGS command parsers."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from snipar import example
from snipar.genotype_cli import load_analysis_pedigree
from snipar.scripts import gwas, pgs


DATA = Path(example.__file__).parent / 'example_data'


def run(module, *args):
    module.main(module.parser.parse_args(list(map(str, args))))


@pytest.mark.parametrize('module,base', [(gwas, ['phenotype']), (pgs, ['out', '--weights', 'weights'])])
def test_relationship_options_require_one_source_and_both_king_files(module, base):
    for option in ('--king', '--agesex'):
        with pytest.raises(ValueError, match='both --king and --agesex'):
            run(module, *base, option, 'file')
    with pytest.raises(SystemExit) as error:
        module.parser.parse_args([*base, '--pedigree', 'ped', '--king', 'kin', '--agesex', 'ages'])
    assert error.value.code == 2
    args = module.parser.parse_args([*base, '--king', 'kin', '--agesex', 'ages'])
    args.pedigree = 'ped'
    with pytest.raises(ValueError, match='Choose either --pedigree or --king'):
        module.main(args)


def test_king_parent_assignment_requires_age_and_sex(tmp_path):
    king = tmp_path / 'relationships'
    king.write_text('ID1\tID2\tInfType\n001\t002\tPO\n003\t001\tPO\n001\t004\tPO\n')
    ages = tmp_path / 'ages'
    # 002 is just old enough, 003 is too close in age, and 004 has unknown sex.
    ages.write_text('IID age sex\n001 20 M\n002 32 F\n003 31 M\n004 46 U\n')
    args = gwas.parser.parse_args(['phenotype', '--king', str(king), '--agesex', str(ages)])
    pedigree, _ = load_analysis_pedigree(args)
    children = {iid: (father, mother) for _, iid, father, mother in pedigree}
    assert set(children) == {'001', '002', '003', '004'}
    father, mother = children['001']
    assert mother == '002' and father not in children


def test_phased_pgs_keeps_relatives_for_each_selected_proband(tmp_path):
    # One proband per family: sibs with neither parent, father only, mother only, and a trio.
    selected = ['1_0', '1001_0', '1005_0', '2000_0']
    keep = tmp_path / 'keep'
    keep.write_text('\n'.join(selected) + '\n')
    plink = tmp_path / 'chr1.map'
    rows = (DATA / 'genetic_map.txt').read_text().splitlines()[1:]
    plink.write_text(''.join(f'1 . {cm} {bp}\n' for bp, cm in (row.split() for row in rows)))
    common = ['--vcf', DATA / 'chr_1.vcf.gz', '--keep', keep, '--chr_range', 1,
              '--weights', DATA / 'direct_weights.txt',
              '--SNP', 'sid', '--A1', 'nt1', '--A2', 'nt2', '--beta_col', 'ldpred_beta']
    run(pgs, tmp_path / 'known', *common, '--map', DATA / 'genetic_map.txt', '--pedigree', DATA / 'pedigree.txt')
    run(pgs, tmp_path / 'inferred', *common, '--map', plink, '--king', DATA / 'king.kin0', '--agesex', DATA / 'agesex.txt')
    known, inferred = (pd.read_csv(tmp_path / f'{prefix}.pgs.txt', sep=r'\s+').set_index('IID').sort_index()
                       for prefix in ('known', 'inferred'))
    assert set(inferred.index) == set(selected)
    # Inferred internal family IDs can differ from supplied family labels.
    pd.testing.assert_frame_equal(inferred.drop(columns='FID'), known.drop(columns='FID'))
    assert np.isfinite(inferred.at['1_0', 'sibship'])
    assert inferred.at['1_0', 'sibship'] != pytest.approx(inferred.at['1_0', 'proband'])
    assert np.isfinite(inferred.at['1001_0', 'paternal_haplotype'])
    assert np.isfinite(inferred.at['1005_0', 'maternal_haplotype'])


def test_unified_gwas_keeps_unrelated_people_and_excludes_king_duplicates(tmp_path, capsys):
    # Supply KING relationships for 24 trios plus an extra sample marked as a
    # duplicate. A further 12 probands have no KING rows and qualify as singletons.
    trios = [f'{i}_0' for i in range(2000, 2024)]
    singletons = [f'{i}_0' for i in range(12)]
    keep = tmp_path / 'keep'
    keep.write_text('\n'.join(trios + singletons) + '\n')
    kinship = pd.read_csv(DATA / 'king.kin0', sep='\t')
    trio_pairs = kinship.InfType.eq('PO') & (kinship.ID1.isin(trios) | kinship.ID2.isin(trios))
    king = tmp_path / 'trios.kin0.gz'
    pairs = kinship.loc[trio_pairs, ['ID1', 'ID2', 'InfType']].copy()
    pairs.loc[len(kinship)] = ['12_0', trios[0], 'Dup/MZ']
    pairs.to_csv(king, sep='\t', index=False)
    pedigree = pd.read_csv(DATA / 'pedigree.txt', sep=r'\s+')
    ped = tmp_path / 'known.ped'
    pedigree[pedigree.IID.isin(trios + singletons)].to_csv(ped, sep='\t', index=False)
    markers = tmp_path / 'markers'
    markers.write_text('\n'.join(f'1_rs{i}' for i in range(16)) + '\n')
    common = [DATA / 'phenotype.txt', '--vcf', DATA / 'chr_1.vcf.gz', '--vcf-variants', markers,
              '--chr_range', 1, '--keep', keep, '--impute_unrel', '--vc_list', '.4', '.6', '--no_hdf5_out']
    run(gwas, *common, '--pedigree', ped, '--out', tmp_path / 'known_@')
    capsys.readouterr()
    # The explicit-pedigree run omitted the duplicate from its keep list. Give the
    # KING run the duplicate as well, and require the same per-variant estimates.
    with keep.open('a') as out:
        out.write('12_0\n')
    run(gwas, *common, '--king', king, '--agesex', DATA / 'agesex.txt', '--out', tmp_path / 'inferred_@')
    log = capsys.readouterr().out
    assert '12 samples without imputed or observed parental genotypes' in log
    assert 'Using 36 individuals eligible' in log
    known, inferred = (pd.read_csv(tmp_path / f'{prefix}_1.sumstats.gz', sep=r'\s+')
                       for prefix in ('known', 'inferred'))
    assert len(inferred) == 16 and np.isfinite(inferred.direct_Beta).any()
    pd.testing.assert_frame_equal(inferred, known)
