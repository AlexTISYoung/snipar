"""Hybrid robust GWAS, with unphenotyped siblings, selective imputation and a cross-family GRM."""
import h5py
import numpy as np
import pytest

from snipar.scripts import gwas


@pytest.fixture()
def cohort(tmp_path):
    rng = np.random.default_rng(789)
    rows, phenotypes, names, hdf_ped, imputed_keys = [], [], [], [], []
    genotypes, x, sibling_mean, parent_dosage = [], [], [], []
    large = np.arange(40) % 2 == 1
    for f in range(len(large)):
        size = 3 if large[f] else 2
        parents = rng.integers(2, size=(2, 2, 4))
        transmissions = rng.integers(2, size=(size, 2, 4))
        children = parents[np.arange(2)[None, :, None], transmissions, np.arange(4)]
        parent_dosage.append((1 - parents).sum(axis=(0, 1)) / 2)
        dosage = (1 - children).sum(axis=1)
        x.append(dosage[0])
        sibling_mean.append(dosage.mean(axis=0))
        iid = f'k{f}_0'
        phenotypes.append((f'h{f}', iid, rng.normal()))
        for i in range(size):
            row = (f'h{f}', f'k{f}_{i}', f'p{f}', f'm{f}')
            rows.append(row)
            names.append(row[1])
            genotypes.append(children[i])
            if large[f]:
                hdf_ped.append((f'storage{f}', *row[1:], 'False', 'False'))
        if large[f]:
            imputed_keys.append(f'storage{f}')
    for filename, header, data in [('ped', 'FID IID FATHER_ID MOTHER_ID', rows),
                                   ('y', 'FID IID y', phenotypes),
                                   ('grm', 'ID1 ID2 PropIBD', [(f'k{i}_0', f'k{i+1}_0', .65)
                                                                for i in range(0, len(large), 2)])]:
        with (tmp_path / filename).open('w') as out:
            print(header, file=out)
            for row in data:
                print(*row, file=out)
    with (tmp_path / 'g.vcf').open('w') as v:
        print('##fileformat=VCFv4.2', file=v)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=v)
        print('#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *names, sep='\t', file=v)
        for j in range(4):
            calls = [f'{c[0,j]}|{c[1,j]}' for c in genotypes]
            print(9, 1000+j, f's{j}', 'A', 'C', '.', 'PASS', '.', 'GT', *calls, sep='\t', file=v)
    mid = np.asarray(parent_dosage)
    with h5py.File(tmp_path / 'big.hdf5','w') as h:
        h['pedigree'] = np.array([['FID','IID','FATHER_ID','MOTHER_ID','has_father','has_mother'], *hdf_ped], dtype='S')
        h['families'] = np.asarray(imputed_keys, dtype='S')
        # Two aligned markers (one flipped), one incompatible, one absent.
        h['bim_columns'] = np.array(['id', 'allele1', 'allele2'], dtype='S')
        h['bim_values'] = np.array([['s0','A','C'], ['s1','C','A'], ['s2','T','A']],dtype='S')
        h['imputed_par_gts'] = np.stack((mid[large, 0], 2 - mid[large, 1], mid[large, 2]), axis=1)
        h['num_observed_parental_alleles'] = np.tile([4,3,4], (large.sum(),1))
    return np.asarray(x), np.asarray(sibling_mean), mid, np.array([r[2] for r in phenotypes]), large


def run(tmp, *, keep=None, imp=True, cpus=1):
    args = [str(tmp/'y'), '--vcf', str(tmp/'g.vcf'), '--pedigree', str(tmp/'ped'), '--hybrid',
            '--vc_list', '.7', '.3', '.6', '--grm', str(tmp/'grm'), '--out', str(tmp/'result'),
            '--cpus', str(cpus), '--batch_size','2']
    if imp:
        args.extend(('--imp',str(tmp/'big')))
    if keep:
        args.extend(('--keep',str(keep)))
    gwas.main(gwas.parser.parse_args(args))
    with h5py.File(tmp/'result.sumstats.hdf5') as h:
        return h['estimate'][:,0], h['estimate_covariance'][:,0,0], h['freqs'][:]


def test_hybrid_matches_dense_gls_and_keeps_unaligned_markers(cohort, tmp_path):
    x, siblings, mid, y, large = cohort
    V = np.eye(len(y)) * 1.6
    rows = np.arange(len(y))
    V[rows,rows ^ 1] = .7 * .65
    beta, variance, freq = run(tmp_path, cpus=2)
    np.testing.assert_allclose(freq, x.mean(axis=0)/2)
    for j in range(4):
        weights = []
        groups = [(~large, siblings)]
        if j < 2:
            groups.append((large, mid if j == 0 else siblings))
        for mask, adjustment in groups:
            X = np.column_stack((np.ones(mask.sum()), x[mask,j], adjustment[mask,j]))
            # One phenotyped offspring per family; the within-group covariance is scalar.
            w = np.zeros(len(y))
            w[mask] = np.linalg.pinv(X)[1]
            weights.append(w)
        W = np.array(weights)
        covariance = W @ V @ W.T
        a = np.linalg.solve(covariance, np.ones(len(W)))
        np.testing.assert_allclose(beta[j], (a / a.sum()) @ W @ y, rtol=1e-5)
        np.testing.assert_allclose(variance[j], 1/a.sum(), rtol=1e-5)


def test_hybrid_requires_all_genotyped_siblings_even_with_one_phenotype(cohort, tmp_path):
    with pytest.raises(ValueError, match='requires --imp'):
        run(tmp_path, imp=False)
    with h5py.File(tmp_path/'big.hdf5','r+') as h:
        # Delete an UNPHENOTYPED relative in a required large sibship.
        pedigree = h['pedigree'][:]
        del h['pedigree']
        h['pedigree'] = pedigree[:-1]
    with pytest.raises(ValueError, match='missing.*offspring'):
        run(tmp_path)
    keep = tmp_path/'keep'
    keep.write_text('\n'.join(f'k{i}_0' for i in range(0,40,2)))
    _, variance, _ = run(tmp_path,keep=keep,imp=False)
    assert np.isfinite(variance).all()


def test_all_large_sibships_reproduce_corrected_robust_strata():
    """Compare all four imputation groups against the existing robust estimator."""
    from types import SimpleNamespace

    from snipar import slmm
    from snipar.gtarray import gtarray
    from snipar.gwas import _hybrid_imputed_designs
    from snipar.read.family import IMPUTED_SIBSHIP
    from snipar.read.variants import MatchedVariants

    rng = np.random.default_rng(17)
    n, m = 120, 8
    samples, markers = np.arange(n).astype(str), np.arange(m).astype(str)
    family = np.arange(n) // 3
    x = rng.binomial(2, .45, size=(n, 3, m)).astype(float)
    parent_status = np.tile([[0, 1], [1, 0], [1, 1]], (n//3, 1))
    typed = np.flatnonzero((parent_status == 0).any(axis=1))
    parent_col = np.where(parent_status[typed, 0] == 0, 1, 2)
    transmitted = rng.binomial(1, x[typed, parent_col] / 2).astype(float)
    x[typed, 0] = transmitted + rng.binomial(1, .45, size=transmitted.shape)
    transmitted[::6] = np.nan
    counts = rng.choice([2, 3, 4], p=[.05,.55,.4], size=(n,m))
    parents = gtarray(x, samples, markers, par_status=parent_status, num_obs_par_al=counts)
    siblings = gtarray(np.stack((x[:,0], np.repeat(x[:,0].reshape(-1,3,m).mean(axis=1),3,axis=0)), axis=1),
                       samples, markers)
    design = np.full(n, IMPUTED_SIBSHIP)
    worker = dict(reader=SimpleNamespace(sample_plans=[SimpleNamespace(robust_design=design)]),
                  large_reader=SimpleNamespace(read_saved_transmissions=lambda _: transmitted),
                  sibling_reader=SimpleNamespace(read=lambda _: siblings))
    indices = np.arange(m)
    variants = MatchedVariants(markers, markers, indices, np.zeros((m,2)), np.zeros(m,bool), indices, indices)
    groups, predictors = _hybrid_imputed_designs(worker, variants, np.ones(m,bool), parents)
    model = slmm.LinearMixedModel(rng.normal(size=n), (), (.3,.7), family_labels=family)
    expected = model.robust_est(parents, siblings, transmitted)
    actual = slmm.ObservedRobustGLS(model, design, imputed_groups=groups).fit(x, imputed_predictors=predictors)
    for a,b in zip(actual, expected):
        assert np.isfinite(a).all()
        np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-12)
