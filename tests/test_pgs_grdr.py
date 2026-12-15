"""Score actual genotypes, then check the two-axis GRDR fit against known transmissions."""
import csv
import json

import numpy as np
import pytest

from snipar.rdr_ancestry_input import read_scores
from snipar.scripts import pgs, rdr
from test_rdr_pooled_stream import design_at


def _vcf(path, people, copies, missing):
    with path.open('w') as out:
        print('##fileformat=VCFv4.2', '##SNIPar_haplotype_order=paternal|maternal',
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', sep='\n', file=out)
        print('#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT',
              *people, sep='\t', file=out)
        for j in range(100):
            calls = ['.|.' if missing.get(person) == j else
                     f'{copies[person][0,j]}|{copies[person][1,j]}' for person in people]
            print(1, 10000*(j+1), f's{j}', 'A', 'G', '.', 'PASS', '.', 'GT',
                  *calls, sep='\t', file=out)


def test_missing_calls_and_phased_labels_in_joint_fit(tmp_path):
    design = design_at(tmp_path)
    with design.pedigree.open() as stream:
        families = list(csv.DictReader(stream, delimiter='\t'))
    people = (tmp_path / 'gen').read_text().splitlines()[1:]
    rng = np.random.default_rng(389)
    copies = {}
    with (tmp_path/'ped.txt').open('w') as ped:
        print('FID IID FATHER_ID MOTHER_ID', file=ped)
        for row in families:
            c, f, m = (row[key] for key in ('child_id','father_id','mother_id'))
            print(row['family_id'], c, f, m, file=ped)
            for who in (f, m):
                if who not in copies:
                    copies[who] = rng.binomial(1, .35, (2,100))
            copies[c] = np.stack([copies[who][rng.integers(2,size=100),np.arange(100)]
                                  for who in (f, m)])
    # A father in a duo, a mother in a trio, an unselected sibling in the
    # separate --keep check, and an unresolved origin in a two-child duo.
    missing = {'c1f1p':0, 'c2f2m':1, 'c4f01':2}
    masked = {'c1f1':0, 'c2f2':1, 'c4f0':2, 'c3f3':3}
    _vcf(tmp_path/'x.vcf', people, copies, missing)
    _vcf(tmp_path/'labels.vcf', people, copies, {'c3f30':3})
    weights = rng.choice([-1.,1.], (100,2)) * .1

    def score(axis, beta, extra=()):
        path = tmp_path / (axis+'.weights')
        path.write_text('SNP b A1 A2 A1_FREQ\n'+''.join(
            f's{j} {b} G A .35\n' for j,b in enumerate(beta)))
        pgs.cli([str(tmp_path/axis), '--robust', '--weights', str(path), '--pedigree',
                 str(tmp_path/'ped.txt'), '--vcf', str(tmp_path/'x.vcf'), '--no-quality-filter',
                 '--parent-origin', str(tmp_path/'labels.vcf'), '--batch_size', '17', *extra])
        return tmp_path / (axis+'.pgs.txt')

    files = [score('PC1', weights[:,0]),score('PC2', weights[:,1])]
    with files[0].open() as stream:
        native = list(csv.DictReader(stream, delimiter=" "))
    for row in native:
        assert int(row['shared_n']) == (99 if row['FID'] in masked else 100)
        assert float(row['shared_mass']) == pytest.approx(int(row['shared_n']) / 100)
    assert sum(int(row['shared_n']) == 99 for row in native) == 6

    # Form all diploid and transmitted projections directly from the copied
    # alleles, with a single missing marker removed from each affected family.
    reference = tmp_path/'truth.tsv'
    with reference.open('w') as stream:
        w = csv.writer(stream, delimiter='\t')
        w.writerow(['family','child','parent1','parent2'] +
                   [prefix+'_'+axis for prefix in ('x','p1','p2','t1') for axis in ('PC1','PC2')])
        for r in families:
            family, c = r['family_id'], r['child_id']
            subset = np.arange(100) != masked.get(family, -1)
            parents = [r[k] for k in ('father_id','mother_id') if r[k] in people]
            p, m = (parents + ['NA','NA'])[:2]
            def full(iid):
                return (copies[iid][:,subset].sum(axis=0)-.7) @ weights[subset] if iid in copies else ['NA']*2
            t = ((copies[c][int(p == r['mother_id']),subset]-.35) @ weights[subset]
                 if parents else ['NA']*2)
            w.writerow([family,c,p,m,*full(c),*full(p),*full(m),*t])

    def fit(*axes):
        rdr.main(['joint12','--design',str(design.out),'--phenotypes',str(tmp_path/'ph'),
                  '--covariates','age','--out',str(tmp_path/'fit'),'--pc-scores',*map(str,axes)])
        return json.loads((tmp_path/'fit.qc.json').read_text())['ancestry']

    expected, actual = fit(reference), fit(*files)
    assert expected['children'] == actual['children']
    for key in ('slope','adjusted','adjusted_se','change','paired_covariance'):
        np.testing.assert_allclose(actual[key], expected[key], atol=1e-10, rtol=1e-10)
    # Missing 1% of sites is acceptable here. Losing a dominant loading is not.
    heavy = weights[:,0].copy()
    heavy[0] = 4.
    large = score('heavy', heavy)
    with pytest.raises(ValueError, match='coverage below'):
        read_scores(large, ['c1f10'], [1], pcs=True)

    keep = tmp_path / 'keep'
    keep.write_text('c4f00\nc3f31\n')
    subset = score('subset', weights[:,0], ['--keep',str(keep)])
    with subset.open() as stream:
        selected = list(csv.DictReader(stream, delimiter=" "))
    assert len(selected) == 2
    for row in selected:
        original = next(r for r in native if r['IID'] == row['IID'])
        assert int(row['shared_n']) == 99
        assert row['shared_proband'] == original['shared_proband']



def test_unphased_score_counts_unmatched_and_reversed_alleles(tmp_path):
    from bed_reader import to_bed
    from snipar.pgs import read_pgs

    # g is the number of A copies. For b the weight counts G copies.
    g = np.array([[0, 2, 0, 1], [1, np.nan, 0, 1], [2, 0, 2, 0], [1, 0, 1, 2.]])
    to_bed(tmp_path/'gen.bed', g, properties=dict(iid=['01','02','03','04'],
            sid=['a','b','c','zero'],chromosome=['1']*4,allele_1=['A']*4,allele_2=['G']*4))
    ped = tmp_path/'ped'
    ped.write_text('FID IID FATHER_ID MOTHER_ID\nf 01 f1 m1\nf 02 f1 m1\nf 03 f2 m2\nf 04 f2 m2\n')
    weights = tmp_path/'w'
    weights.write_text('SNP b A1 A2\na 1 A G\nb 2 G A\nc 3 T C\nd 4 A G\nzero 0 A G\n')
    def calculate():
        pgs.cli([str(tmp_path/'axis'), '--bed', str(tmp_path/'gen'), '--robust',
                 '--weights', str(weights), '--pedigree', str(ped),'--batch_size','1'])
        with (tmp_path/'axis.pgs.txt').open() as stream:
            return list(csv.DictReader(stream, delimiter=' '))
    rows = calculate()
    assert [int(row['shared_n']) for row in rows] == [1,1,2,2]
    assert all(int(row['shared_total']) == 4 and row['shared_metric'] == 'weight' for row in rows)
    np.testing.assert_allclose([float(row['shared_mass']) for row in rows], [1/30,1/30,5/30,5/30])
    centered = g - np.nanmean(g, axis=0)
    # The first sibling pair must drop b even though child 01 has a call.
    common = centered[:,0].copy()
    common[2:] -= 2 * centered[2:,1]
    np.testing.assert_allclose([float(row['shared_proband']) for row in rows], common, atol=1e-7)
    original = read_pgs(tmp_path/'axis.pgs.txt')
    assert list(original.sid) == ['proband','sibship','paternal','maternal']
    np.testing.assert_allclose(original.gts[:,0], centered[:,0]-2*np.nan_to_num(centered[:,1]), atol=2e-7)
    with pytest.raises(ValueError, match='coverage below'):
        read_scores(tmp_path/'axis.pgs.txt', ['01','02','03','04'], [1,1,2,2], pcs=True)
    weights.write_text('SNP b A1 A2 A1_FREQ\na 1 A G 1.5\n')
    with pytest.raises(ValueError, match='A1_FREQ'):
        calculate()
