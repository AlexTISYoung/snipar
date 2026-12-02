"""Exercise robust PGS scoring, family designs and the GRM-aware combination."""

from types import SimpleNamespace

import numpy as np
import pytest

from snipar import pgs
from snipar.read.phenotype import read_covariates, read_phenotype
from snipar.scripts import family, pgs as pgs_cli
from snipar.vcf import convert_vcf


_SCORE_COLUMNS = ('proband', 'sibship', 'paternal', 'maternal', 'paternal_haplotype', 'maternal_haplotype')
_DESIGNS = {
    'trio': ('proband', 'paternal', 'maternal'),
    'siblings': ('proband', 'sibship'),
    'paternal_duo': ('paternal_haplotype', 'paternal'),
    'maternal_duo': ('maternal_haplotype', 'maternal'),
}


def _write_table(path, header, rows):
    with path.open('w') as stream:
        stream.write(' '.join(header) + '\n')
        stream.writelines(' '.join(map(str, row)) + '\n' for row in rows)
    return path


@pytest.fixture
def cohort(tmp_path):
    rng = np.random.default_rng(425)
    n_variants = 64
    positions = np.arange(100, 100 + n_variants)
    weights = rng.normal(size=len(positions)) / np.sqrt(len(positions))
    freqs = rng.uniform(.15, .75, size=len(positions))
    calls, score_rows, ped_rows, covar_rows, phenotype_rows, designs = {}, [], [], [], [], []
    group_representatives = {design: [] for design in _DESIGNS}
    ids_by_group = {design: [] for design in _DESIGNS}
    for group in _DESIGNS:
        for i in range(12):
            fid = f'{group}_{i}'
            dad, mom = f'{fid}.father', f'{fid}.mother'
            parents = rng.binomial(1, freqs, size=(2, 2, n_variants))
            # Mendelian anchors separate the parental copies throughout the chromosome.
            anchor = rng.integers(2, size=n_variants // 8)
            parents[0, :, ::8], parents[1, :, ::8] = anchor, 1 - anchor
            has_dad, has_mom = group in ('trio', 'paternal_duo'), group in ('trio', 'maternal_duo')
            if has_dad:
                calls[dad] = parents[0]
            if has_mom:
                calls[mom] = parents[1]
            parent_pgs = parents.sum(axis=1) @ weights
            copies = rng.integers(2, size=(2,))
            paired = group == 'siblings' or (group != 'trio' and i % 2 == 0)
            inherited = np.stack((copies, 1 - copies)) if paired else copies[None, :]
            children = parents[np.arange(2), inherited]
            sibship = (children.sum(axis=1) @ weights).mean() if paired else np.nan
            family_noise = rng.normal()
            for j, child in enumerate(children):
                iid = f'{fid}.child{j}'
                if not j:
                    group_representatives[group].append(iid)
                ids_by_group[group].append(iid)
                calls[iid] = child[::(-1 if rng.integers(2) else 1)]
                ped_rows.append((fid, iid, dad, mom))
                pat_hap, mat_hap = child @ weights
                proband = pat_hap + mat_hap
                # Finite unused parent scores emulate precomputed imputed PGSs.
                score_rows.append((fid, iid, dad if has_dad else 'NA', mom if has_mom else 'NA',
                                   proband, sibship, *parent_pgs, pat_hap, mat_hap))
                covar = rng.normal()
                covar_rows.append((fid, iid, covar))
                y = .7 * proband + .3 * parent_pgs[0] - .2 * parent_pgs[1] + .4 * covar
                phenotype_rows.append((fid, iid, y + .3 * family_noise + rng.normal(scale=.6)))
                designs.append(group)

    score_file = _write_table(tmp_path / 'scores.txt', ('FID', 'IID', 'FATHER_ID', 'MOTHER_ID', *_SCORE_COLUMNS),
                              score_rows)
    phenotype = _write_table(tmp_path / 'outcome.txt', ('FID', 'IID', 'y'), reversed(phenotype_rows))
    covariates = _write_table(tmp_path / 'covariates.txt', ('FID', 'IID', 'covar'), covar_rows)
    ped = _write_table(tmp_path / 'pedigree.txt', ('FID', 'IID', 'FATHER_ID', 'MOTHER_ID'), ped_rows)
    # Positive inter-design genetic covariances on disjoint sets of phenotyped people.
    edges = [(left, right, .27) for pair in (('trio', 'siblings'), ('paternal_duo', 'maternal_duo'))
             for left, right in zip(*(group_representatives[name] for name in pair))]
    grm = _write_table(tmp_path / 'related.seg', ('ID1', 'ID2', 'PropIBD'), edges)
    vcf = tmp_path / 'genotypes.vcf'
    with vcf.open('w') as stream:
        stream.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        stream.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(calls) + '\n')
        for i, pos in enumerate(positions):
            row = '\t'.join(f'{hap[0, i]}|{hap[1, i]}' for hap in calls.values())
            stream.write(f'1\t{pos}\tm{pos}\tA\tG\t.\tPASS\t.\tGT\t{row}\n')
    # Complement one third of the effect alleles to exercise signed weight alignment.
    weight_file = _write_table(tmp_path / 'weights.txt', ('SNP', 'A1', 'A2', 'b'),
                               ((f'm{pos}', 'G', 'A', weight) if i % 3 else (f'm{pos}', 'A', 'G', -weight)
                                for i, (pos, weight) in enumerate(zip(positions, weights))))
    genetic_map = _write_table(tmp_path / 'map.txt', ('pposition', 'gposition'), [(90, 0), (200, .00011)])
    return SimpleNamespace(scores=score_file, phenotype=phenotype, covar=covariates, grm=grm, ped=ped,
                           vcf=vcf, weights=weight_file, genetic_map=genetic_map, edges=edges,
                           groups=np.asarray(designs), ids_by_group=ids_by_group,
                           y=np.array([row[2] for row in phenotype_rows]),
                           x=np.array([row[2] for row in covar_rows]))


def _meta_oracle(scores, cohort, components, designs):
    kinship = np.eye(len(scores.ids))
    for left, right, relatedness in cohort.edges:
        a, b = scores.id_dict[left], scores.id_dict[right]
        kinship[a, b] = kinship[b, a] = relatedness
    siblings = np.equal.outer(scores.fams, scores.fams)
    covariance = components[0] * kinship + components[1] * siblings + components[2] * np.eye(len(scores.ids))
    effects, rows, by_design = [], [], {}
    covar = cohort.x - cohort.x.mean()
    for name in designs:
        ix = np.flatnonzero(cohort.groups == name)
        values = np.asarray(scores.gts[ix][:, [scores.sid_dict[column] for column in _DESIGNS[name]]])
        x = np.column_stack((np.ones(len(ix)), covar[ix], values))
        inv_vx = np.linalg.solve(covariance[np.ix_(ix, ix)], x)
        sigma = np.linalg.inv(x.T @ inv_vx)
        influence = sigma @ inv_vx.T
        estimates = influence @ cohort.y[ix]
        row = np.zeros(len(scores.ids))
        row[ix] = influence[2]
        effects.append(estimates[2])
        rows.append(row)
        by_design[name] = (estimates, sigma)
    influence = np.stack(rows)
    sampling = influence @ covariance @ influence.T
    inverse_sum = np.linalg.solve(sampling, np.ones(len(rows)))
    weights = inverse_sum / inverse_sum.sum()
    estimate = weights @ effects
    variance = 1 / inverse_sum.sum()
    return estimate, variance, sampling, weights, by_design


def test_robust_pgs_combines_correlated_gls_estimates(cohort):
    from snipar.pgs_robust import fit_robust_pgs

    scores = pgs.read_pgs(cohort.scores)
    y = read_phenotype(cohort.phenotype)
    covariates = read_covariates(cohort.covar, pheno_ids=y.ids)
    components = (.6, .3, 1.2)
    result = fit_robust_pgs(y, scores, covariates=covariates, ibdrel_path=cohort.grm,
                            variance_components=components)
    assert set(result['designs']) == set(_DESIGNS)
    expected, variance, sampling, weights, groups = _meta_oracle(scores, cohort, components, result['designs'])
    assert np.abs(sampling - np.diag(np.diag(sampling))).max() > 1e-5
    np.testing.assert_allclose(result['covariance'], sampling, rtol=1e-11, atol=1e-12)
    np.testing.assert_allclose(result['weights'], weights)
    np.testing.assert_allclose([result['estimate'], result['variance'], result['se']],
                               [expected, variance, np.sqrt(variance)])
    for name, (estimates, covariance) in groups.items():
        actual = result['groups'][name]
        assert actual['n'] == len(cohort.ids_by_group[name])
        assert set(actual['ids']) == set(cohort.ids_by_group[name])
        order = [list(actual['columns']).index(col) for col in ('intercept', 'covar', *_DESIGNS[name])]
        np.testing.assert_allclose(actual['estimates'][order], estimates)
        np.testing.assert_allclose(actual['covariance'][np.ix_(order, order)], covariance)


def test_unphased_model_uses_one_parent_sibships_and_reports_trio_ntcs(cohort, tmp_path):
    from snipar.pgs_robust import fit_robust_pgs

    scores = pgs.read_pgs(cohort.scores)
    y = read_phenotype(cohort.phenotype)
    observed = (scores.par_status == 0).sum(axis=1)
    sibship_score = scores.gts[:, scores.sid_dict['sibship']]
    siblings = (observed < 2) & ~np.ma.getmaskarray(sibship_score)
    assert (siblings & (observed == 1)).any()

    prefix = tmp_path / 'unphased'
    fit = fit_robust_pgs(y, scores, phased=False, outprefix=prefix, variance_components=(.3, 1.2))
    assert fit['designs'] == ('siblings', 'trio')
    np.testing.assert_array_equal(fit['groups']['siblings']['ids'], scores.ids[siblings])
    np.testing.assert_array_equal(fit['groups']['trio']['ids'], scores.ids[observed == 2])
    effects = _read_effects(prefix)
    trio = fit['groups']['trio']
    for parent in ('paternal', 'maternal'):
        col = list(trio['columns']).index(parent)
        expected = trio['estimates'][col], np.sqrt(trio['covariance'][col, col])
        np.testing.assert_allclose(fit['ntc'][parent], expected)
        np.testing.assert_allclose(effects[f'robust.{parent}_ntc'], expected)

    scores.filter_ids(scores.ids[observed < 2])
    prefix = tmp_path / 'unphased_no_trios'
    fit = fit_robust_pgs(y, scores, phased=False, outprefix=prefix, variance_components=(.3, 1.2))
    assert fit['designs'] == ('siblings',)
    assert all(np.isnan(pair).all() for pair in fit['ntc'].values())
    effect_text = (tmp_path / 'unphased_no_trios.effects.txt').read_text()
    for parent in ('paternal', 'maternal'):
        assert f'robust.{parent}_ntc\tNA\tNA\n' in effect_text


def _run(module, *arguments):
    module.main(module.parser.parse_args([str(arg) for arg in arguments]))


def _read_effects(prefix):
    rows = np.loadtxt(str(prefix) + '.effects.txt', dtype=str, skiprows=1)
    return {name: (float(beta), float(se)) for name, beta, se in rows if beta != 'NA' and se != 'NA'}


def test_robust_pgs_cli_reuses_score_file_and_scores_phased_input(tmp_path, cohort):
    from_scores = tmp_path / 'from_scores'
    from_vcf = tmp_path / 'from_vcf'
    origin = tmp_path / 'origin.vcf.gz'
    _run(family, '--vcf', cohort.vcf, '--pedigree', cohort.ped, '--map', cohort.genetic_map,
         '--threads', 1, '--out', tmp_path / 'family', '--parent-origin-out', origin)
    common = ('--robust', '--phenofile', cohort.phenotype, '--covar', cohort.covar, '--grm', cohort.grm,
              '--threads', 1)
    _run(pgs_cli, from_scores, '--pgs', cohort.scores, *common)
    _run(pgs_cli, from_vcf, '--vcf', cohort.vcf, '--pedigree', cohort.ped, '--weights', cohort.weights,
         '--parent-origin', origin, *common)

    calculated = pgs.read_pgs(tmp_path / 'from_vcf.pgs.txt')
    expected = pgs.read_pgs(cohort.scores)
    for design, columns in _DESIGNS.items():
        ids = cohort.ids_by_group[design]
        observed_rows = [calculated.id_dict[iid] for iid in ids]
        expected_rows = [expected.id_dict[iid] for iid in ids]
        for col in columns:
            a = calculated.gts[observed_rows, calculated.sid_dict[col]]
            b = expected.gts[expected_rows, expected.sid_dict[col]]
            assert not np.ma.getmaskarray(a).any()
            # Score centering only shifts the intercept.
            np.testing.assert_allclose(a - a.mean(), b - b.mean(), atol=5e-7)
    a, b = _read_effects(from_scores), _read_effects(from_vcf)
    assert 'robust.direct' in a and 'robust.direct' in b
    np.testing.assert_allclose(a['robust.direct'], b['robust.direct'], rtol=2e-5, atol=2e-6)
    for prefix in (from_scores, from_vcf):
        covariance = np.loadtxt(str(prefix) + '.robust.vcov.txt', dtype=str, skiprows=1)
        assert set(covariance[:, 0]) == set(_DESIGNS)


def test_robust_pgs_scores_unselected_sibling_and_writes_na(tmp_path, cohort):
    child = cohort.ids_by_group['siblings'][0]
    keep = tmp_path / 'keep.txt'
    keep.write_text(child + '\n')
    output = tmp_path / 'kept_score'
    _run(pgs_cli, output, '--robust', '--vcf', cohort.vcf, '--pedigree', cohort.ped,
         '--weights', cohort.weights, '--keep', keep)

    table = tmp_path / 'kept_score.pgs.txt'
    scores = pgs.read_pgs(table)
    np.testing.assert_array_equal(scores.ids, [child])
    assert table.read_text().splitlines()[1].split()[2:4] == ['NA', 'NA']
    assert table.read_text().splitlines()[1].split()[-4:] == ['NA'] * 4
    truth = pgs.read_pgs(cohort.scores)
    sibship, proband = (truth.sid_dict[name] for name in ('sibship', 'proband'))
    target = truth.gts[truth.id_dict[child]]
    np.testing.assert_allclose(scores.gts[0, sibship] - scores.gts[0, proband], target[sibship] - target[proband])


@pytest.mark.parametrize('kind', ['phased_vcf', 'unphased_vcf', 'bed'])
def test_no_imputation_default_selects_designs_and_replays_scores(tmp_path, cohort, kind):
    expected = {'trio': 12, 'siblings': 48}
    if kind == 'phased_vcf':
        genotype = ['--vcf', cohort.vcf]
        expected.update(siblings=24, paternal_duo=18, maternal_duo=18)
    elif kind == 'unphased_vcf':
        unphased = tmp_path / 'unphased.vcf'
        unphased.write_text(cohort.vcf.read_text().replace('|', '/'))
        genotype = ['--vcf', unphased]
    else:
        genotype = ['--bed', convert_vcf(cohort.vcf, tmp_path / 'bed', output='bed').bed]

    output = tmp_path / 'default'
    replay = tmp_path / 'replay'
    common = ['--phenofile', cohort.phenotype, '--covar', cohort.covar, '--grm', cohort.grm, '--threads', 1]
    _run(pgs_cli, output, *genotype, '--pedigree', cohort.ped, '--weights', cohort.weights, *common)
    source = tmp_path / 'default.pgs.txt'
    scored = pgs.read_pgs(source)
    if kind == 'phased_vcf':
        assert tuple(scored.sid) == _SCORE_COLUMNS
        assert len(scored.ids) == 72
    else:
        assert tuple(scored.sid) == _SCORE_COLUMNS[:4]
        truth = pgs.read_pgs(cohort.scores)
        has_sibling = np.isfinite(truth.gts[:, truth.sid_dict['sibship']].filled(np.nan))
        assert set(scored.ids) == set(truth.ids[has_sibling | (cohort.groups == 'trio')])
    _run(pgs_cli, replay, '--pgs', source, *common)

    groups = np.loadtxt(output.with_suffix('.robust.designs.txt'), skiprows=1, dtype=str)
    assert {name: int(n) for name, n, status, _ in groups if status == 'ok'} == expected
    active_groups = np.loadtxt(output.with_suffix('.robust.vcov.txt'), skiprows=1, dtype=str)[:, 0]
    assert set(active_groups) == set(expected)
    effects = _read_effects(output)
    assert 'robust.direct' in effects
    for role in ('paternal', 'maternal'):
        np.testing.assert_allclose(effects[f'robust.{role}_ntc'], effects[f'robust.trio.{role}'])
    for suffix in ('.effects.txt', '.robust.designs.txt', '.robust.vcov.txt'):
        assert output.with_suffix(suffix).read_bytes() == replay.with_suffix(suffix).read_bytes()
