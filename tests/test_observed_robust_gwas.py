"""Check observed-only robust SNP effects against known transmissions and dense GLS."""

from types import SimpleNamespace
from contextlib import ExitStack
from shutil import copyfile

import h5py
import numpy as np
import pytest

from snipar.scripts import gwas
from snipar.vcf import convert_vcf, _PhasedWriter


GROUPS = ('trio', 'siblings', 'paternal_duo', 'maternal_duo')
MARKER = 17


def write_table(path, header, rows):
    with path.open('w') as stream:
        print(header, file=stream)
        for row in rows:
            print(*row, file=stream)
    return path


@pytest.fixture(scope='module')
def cohort(tmp_path_factory):
    root = tmp_path_factory.mktemp('observed_gwas')
    rng = np.random.default_rng(3707)
    calls, rows, ped, sibling_transmissions = {}, [], [], {}
    nmarkers = 36
    for group in GROUPS:
        for i in range(20):
            fid = f'{group}{i}'
            father, mother = fid + 'F', fid + 'M'
            parents = rng.binomial(1, .45, (2, 2, nmarkers))
            # Flanking opposite-homozygote markers label the two child haplotypes.
            anchors = rng.integers(2, size=nmarkers // 4)
            parents[0, :, ::4], parents[1, :, ::4] = anchors, 1 - anchors
            if group in ('trio', 'paternal_duo') or (group == 'siblings' and i % 3 == 0):
                calls[father] = parents[0]
            if group in ('trio', 'maternal_duo') or (group == 'siblings' and i % 3 == 1):
                calls[mother] = parents[1]
            nchildren = 2 + (i % 2) if group in ('siblings', 'trio') else 1
            children = parents[np.arange(2), rng.integers(2, size=(nchildren, 2))]
            sibmean = children[:, :, MARKER].sum(axis=1).mean()
            for j, child in enumerate(children):
                iid = f'{fid}.{j}'
                # Family identity follows the shared parents even when a typed
                # sibling was recorded under a different household identifier.
                pedigree_fid = fid + '.household2' if j and i % 5 == 0 else fid
                paternal_id = '0' if group == 'maternal_duo' and i % 2 == 0 else father
                maternal_id = '0' if group == 'paternal_duo' and i % 2 == 0 else mother
                ped.append((pedigree_fid, iid, paternal_id, maternal_id))
                calls[iid] = child[::-1] if rng.integers(2) else child
                # All siblings are typed. In some families only one is phenotyped.
                if j and i % 2 == 0:
                    continue
                dosage = child[:, MARKER].sum()
                parent_dosages = parents[:, :, MARKER].sum(axis=1)
                if group == 'trio':
                    predictors = [dosage, *parent_dosages]
                elif group == 'siblings':
                    predictors = [dosage, sibmean]
                    role = i % 3
                    if role < 2 and i != 0:
                        transmitted = child[role, MARKER]
                        unknown_mean = children[:, 1-role, MARKER].mean()
                        sibling_transmissions[iid] = (role, [transmitted, parent_dosages[role]],
                                                      [dosage, parent_dosages[role], unknown_mean])
                else:
                    k = int(group == 'maternal_duo')
                    predictors = [child[k, MARKER], parent_dosages[k]]
                covar = rng.normal()
                y = .35 * dosage + .25 * parent_dosages[0] + .3 * covar + rng.normal()
                rows.append((group, fid, iid, y, covar, predictors))
            if group == 'siblings' and i == 0:
                # Both offspring are typed at the target, but this parent's
                # missing call removes the transmission contrast for this family.
                calls[father] = calls[father].copy()
                calls[father][:, MARKER] = -1
    for group in ('paternal_duo', 'maternal_duo'):
        for failure in ('ambiguous_heterozygote', 'ambiguous_homozygote', 'nonmendelian'):
            fid = f'{group}_{failure}'
            iid, parent = fid + '.child', fid + '.parent'
            father, mother = (parent, '0') if group == 'paternal_duo' else ('0', parent)
            # No flanking marker identifies the child's parental copy. Retaining
            # only a homozygous child here would select on the focal genotype.
            calls[parent] = np.zeros((2, nmarkers), dtype=int)
            calls[parent][:, MARKER] = (0, 1)
            calls[iid] = calls[parent].copy()
            if failure == 'ambiguous_homozygote':
                calls[iid][:, MARKER] = 0
            elif failure == 'nonmendelian':
                calls[parent][:, MARKER] = 0
                calls[iid][:, MARKER] = 1
            ped.append((fid, iid, father, mother))
            rows.append((group, fid, iid, 100., 1., None))
    # An extreme singleton would change the answer immediately if admitted.
    calls['singleton'] = rng.integers(2, size=(2, nmarkers))
    ped.append(('single', 'singleton', '0', '0'))
    path = root / 'phased.vcf'
    with path.open('w') as stream:
        print('##fileformat=VCFv4.2', file=stream)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=stream)
        print('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT', *calls, sep='\t', file=stream)
        for m in range(nmarkers):
            genotypes = ['.|.' if g[0, m] < 0 else f'{g[0, m]}|{g[1, m]}' for g in calls.values()]
            print(1, 1000 + m * 10, f'm{m}', 'A', 'G', '.', 'PASS', '.', 'GT', *genotypes,
                  sep='\t', file=stream)
    bgen = convert_vcf(path, root / 'bgen', output='phased').bgen
    pedigree = write_table(root / 'pedigree', 'FID IID FATHER_ID MOTHER_ID', ped)
    phen = write_table(root / 'phen', 'FID IID y', [
        ('single', 'singleton', 1e5), *((fid, iid, y) for _, fid, iid, y, _, _ in reversed(rows))])
    covar = write_table(root / 'covar', 'FID IID x', [
        ('single', 'singleton', 0), *((fid, iid, x) for _, fid, iid, _, x, _ in rows)])
    # Add related people spanning designs to exercise correlated-effect meta-analysis.
    ids = [[r[2] for r in rows if r[0] == group and r[2].endswith('.0')] for group in GROUPS]
    edges = [(a, b, .4) for left, right in [(0, 1), (2, 3)] for a, b in zip(ids[left], ids[right])]
    grm = write_table(root / 'related.seg', 'ID1 ID2 PropIBD', edges)
    return SimpleNamespace(vcf=path, bgen=bgen, ped=pedigree, phen=phen, covar=covar, grm=grm,
                           edges=edges, rows=rows, sibling_transmissions=sibling_transmissions)


def dense_oracle(cohort, designs, use_grm=False, model='joint'):
    rows = [r for r in cohort.rows if r[0] in designs and r[5] is not None]
    family = np.array([r[1] for r in rows])
    covariance = .4 * np.equal.outer(family, family) + .6 * np.eye(len(rows))
    if use_grm:
        kinship = np.eye(len(rows))
        order = {r[2]: i for i, r in enumerate(rows)}
        for a, b, value in cohort.edges:
            kinship[order[a], order[b]] = kinship[order[b], order[a]] = value
        covariance += .7 * kinship
    effects, weights = [], []
    groups = [[(i, row[5]) for i, row in enumerate(rows)
               if row[0] == design and not (model == 'joint' and row[2] in cohort.sibling_transmissions)]
              for design in designs]
    if model != 'sibling' and 'siblings' in designs:
        for role in (0, 1):
            # The last predictor of the joint model includes unphenotyped siblings.
            groups.append([(i, cohort.sibling_transmissions[row[2]][2 if model == 'joint' else 1])
                           for i, row in enumerate(rows)
                           if row[2] in cohort.sibling_transmissions and cohort.sibling_transmissions[row[2]][0] == role])
    for group in groups:
        ix = np.array([i for i, _ in group])
        x = np.array([[1, rows[i][4], *predictors] for i, predictors in group])
        y = np.array([rows[i][3] for i in ix])
        precision_x = np.linalg.solve(covariance[np.ix_(ix, ix)], x)
        influence = np.linalg.solve(x.T @ precision_x, precision_x.T)[2]
        row = np.zeros(len(rows))
        row[ix] = influence
        weights.append(row)
        effects.append(influence @ y)
    weights = np.stack(weights)
    effect_covariance = weights @ covariance @ weights.T
    precision = np.linalg.solve(effect_covariance, np.ones(len(groups)))
    return np.dot(precision, effects) / precision.sum(), 1 / precision.sum()


def run_gwas(cohort, output, flag, source, extra=(), use_grm=False, robust=True):
    variance = ['--grm', str(cohort.grm), '--vc_list', '.7', '.4', '.6'] if use_grm else [
        '--vc_list', '.4', '.6']
    args = [str(cohort.phen), flag, str(source), '--pedigree', str(cohort.ped),
            '--covar', str(cohort.covar), *variance, '--threads', '1', '--out', str(output), *extra]
    if robust:
        args.append('--robust')
    gwas.main(gwas.parser.parse_args(args))
    with h5py.File(str(output) + '.sumstats.hdf5') as result:
        bim = result['bim'].asstr()[:]
        index, = np.flatnonzero(bim[:, 1] == f'm{MARKER}')
        sign = {'A': -1, 'G': 1}[bim[index, 3]]
        estimate, variance = result['estimate'][:, 0], result['estimate_covariance'][:, 0, 0]
        np.testing.assert_allclose(result['estimate_ses'][:, 0] ** 2, variance, rtol=3e-7, equal_nan=True)
        return (sign * estimate[index], variance[index]), (estimate, variance)


@pytest.mark.parametrize('design', GROUPS)
def test_each_design_matches_known_transmission_gls(cohort, tmp_path, design):
    keep = tmp_path / 'keep'
    keep.write_text(''.join(r[2] + '\n' for r in cohort.rows if r[0] == design))
    observed, _ = run_gwas(cohort, tmp_path / 'out', '--bgen', cohort.bgen,
                           ['--keep', str(keep), '--batch_size', '7'], robust=False)
    np.testing.assert_allclose(observed, dense_oracle(cohort, [design]), rtol=3e-6, atol=1e-7)


def test_observed_robust_null_and_association_are_invariant_to_covariate_units(cohort, tmp_path):
    outputs = []
    for name, scale, shift in [('original', 1., 0.), ('scaled', 1.e9, 5.e12)]:
        covar = tmp_path / (name + '.covar')
        covar.write_text('FID IID x\n' + ''.join(
            f'{row[1]} {row[2]} {scale * row[4] + shift:.17g}\n' for row in cohort.rows))
        prefix = str(tmp_path / name)
        args = [str(cohort.phen), '--bgen', str(cohort.bgen), '--pedigree', str(cohort.ped),
                '--covar', str(covar), '--robust', '--threads', '1', '--out', prefix,
                '--vc_out', prefix + '.vc']
        gwas.main(gwas.parser.parse_args(args))
        with h5py.File(prefix + '.sumstats.hdf5') as result:
            outputs.append((np.loadtxt(prefix + '.vc'), result['estimate'][:], result['estimate_ses'][:]))
    for actual, expected in zip(*outputs):
        np.testing.assert_allclose(actual, expected, rtol=2e-6, atol=1e-8, equal_nan=True)


@pytest.mark.parametrize('use_grm', [False, True])
def test_mixed_design_meta_and_source_agreement(cohort, tmp_path, use_grm):
    expected = dense_oracle(cohort, GROUPS, use_grm)
    genetic_map = tmp_path / 'map'
    genetic_map.write_text('pposition gposition\n1000 0\n1350 0.00035\n')
    sources = [('--bgen', cohort.bgen, '7', '1', False), ('--vcf', cohort.vcf, '13', '2', False),
               ('--bgen', cohort.bgen, '7', '1', True)]
    outputs = []
    for flag, source, batch, cpus, robust in sources:
        observed, tables = run_gwas(cohort, tmp_path / f'{flag[2:]}{robust}', flag, source,
                                    ['--batch_size', batch, '--cpus', cpus, '--map', str(genetic_map)],
                                    use_grm=use_grm, robust=robust)
        np.testing.assert_allclose(observed, expected, rtol=3e-6, atol=1e-7)
        outputs.append(tables)
    for output in outputs[1:]:
        np.testing.assert_allclose(output, outputs[0], equal_nan=True)


@pytest.mark.parametrize('model,options', [('overlap', ['--sibling-transmission-model', 'overlap']),
                                           ('sibling', ['--no-sibling-transmissions'])])
def test_alternative_one_parent_sibship_models(cohort, tmp_path, model, options):
    fitted, _ = run_gwas(cohort, tmp_path / model, '--bgen', cohort.bgen, options, robust=False)
    np.testing.assert_allclose(fitted, dense_oracle(cohort, GROUPS, model=model), rtol=3e-6, atol=1e-7)


def test_unphased_default_matches_bed_and_rejects_explicit_observed_robust(cohort, tmp_path):
    vcf = tmp_path / 'unphased.vcf'
    vcf.write_text(cohort.vcf.read_text().replace('|', '/'))
    bed = convert_vcf(vcf, tmp_path / 'bed').bed
    tables = []
    for flag, source in [('--bed', bed), ('--vcf', vcf)]:
        with pytest.raises(ValueError, match=r'(?i)phas|imput'):
            run_gwas(cohort, tmp_path / 'result', flag, source)
        _, table = run_gwas(cohort, tmp_path / flag[2:], flag, source, robust=False)
        tables.append(table)
    assert np.isfinite(tables[0][0]).any()
    np.testing.assert_allclose(*tables, equal_nan=True)


def test_vcf_with_disconnected_phase_sets_uses_trios_and_siblings(cohort, tmp_path):
    vcf = tmp_path / 'blocks.vcf'
    with cohort.vcf.open() as src, vcf.open('w') as dst:
        for line in src:
            if line.startswith('#'):
                if line.startswith('#CHROM'):
                    dst.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n')
                dst.write(line)
                continue
            fields = line.rstrip().split('\t')
            block = '1000' if int(fields[1]) < 1170 else '1170'
            fields[8] = 'GT:PS'
            fields[9:] = [gt + ':' + block for gt in fields[9:]]
            dst.write('\t'.join(fields) + '\n')
    _, auto = run_gwas(cohort, tmp_path / 'auto', '--vcf', vcf, robust=False)
    _, expected = run_gwas(cohort, tmp_path / 'chosen', '--vcf', vcf, ['--trios-sibs'], robust=False)
    np.testing.assert_array_equal(auto, expected)


def test_missing_bgen_chromosome_uses_input_pattern_or_single_requested_chromosome(cohort, tmp_path):
    bgen = tmp_path / 'duos_22.bgen'
    with ExitStack() as stack, cohort.vcf.open('rb') as vcf:
        samples = next(line for line in vcf if line.startswith(b'#CHROM')).split()[9:]
        writer = _PhasedWriter(stack, bgen, samples)
        for line in vcf:
            _, bp, sid, ref, alt, *rest = line.split()
            genotypes = np.array([gt.replace(b'.', b'-1').split(b'|') for gt in rest[4:]], dtype=np.int8)
            writer.write(b'', int(bp), sid, ref, alt, *genotypes.T)
        writer.finish()
    pattern = str(tmp_path / 'map_@.txt')
    (tmp_path / 'map_22.txt').write_text('pposition gposition\n1000 1\n2000 2\n')
    base = [str(cohort.phen), '--pedigree', str(cohort.ped), '--covar', str(cohort.covar),
            '--robust', '--vc_list', '.4', '.6', '--map', pattern]
    for source, chrom_range, expected_file in (
            ('duos_@', [], 'out_chr_22.sumstats.hdf5'),
            ('duos_22', ['--chr_range', '22'], 'out.sumstats.hdf5')):
        gwas.main(gwas.parser.parse_args([*base, '--bgen', str(tmp_path / source), *chrom_range,
                                         '--out', str(tmp_path / 'out')]))
        with h5py.File(tmp_path / expected_file) as result:
            assert set(result['bim'].asstr()[:, 0]) == {'22'}
            assert np.isfinite(result['estimate'][:]).any()
    with pytest.raises(ValueError, match=r'Cannot expand @.*|.*--chr_range'):
        gwas.main(gwas.parser.parse_args([*base, '--bgen', str(bgen.with_suffix('')), '--out', str(tmp_path / 'out')]))


def write_bgen_with_unphased_variants(cohort, prefix, *, unphased_marker=None, chrom='1'):
    bgen = pytest.importorskip('bgen')
    from snipar.utilities import open_bgen

    with open_bgen(cohort.bgen + '.bgen') as original:
        ids = list(original.samples)
        phased_calls = original.read()
        with bgen.BgenWriter(prefix.with_suffix('.bgen'), len(ids), ids, compression='zlib', layout=2) as writer:
            for m, sid in enumerate(original.rsids):
                phased = unphased_marker is not None and m != unphased_marker
                p = phased_calls[:, m, :]
                if not phased:
                    aa = p[:, 0] * p[:, 2]
                    ab = p[:, 0] * p[:, 3] + p[:, 1] * p[:, 2]
                    bb = p[:, 1] * p[:, 3]
                    p = np.column_stack((aa, ab, bb))
                writer.add_variant(sid, sid, chrom, original.positions[m], ['A', 'G'], p,
                                   ploidy=2, phased=phased, bit_depth=8)


@pytest.mark.parametrize('unphased', [None, 1, 2], ids=['all-unphased', 'mixed-at-spot-check', 'mixed-between-checks'])
def test_unphased_and_mixed_bgen_default_to_dosage(cohort, tmp_path, unphased):
    prefix = tmp_path / 'unphased'
    write_bgen_with_unphased_variants(cohort, prefix, unphased_marker=unphased)
    with pytest.raises(ValueError, match=r'(?i)requires phased'):
        run_gwas(cohort, tmp_path / 'strict', '--bgen', prefix)
    _, auto = run_gwas(cohort, tmp_path / 'auto', '--bgen', prefix, robust=False)
    bed = convert_vcf(cohort.vcf, tmp_path / 'bed').bed
    _, dosage = run_gwas(cohort, tmp_path / 'dosage', '--bed', bed, robust=False)
    np.testing.assert_allclose(auto, dosage, rtol=2e-6, atol=1e-8, equal_nan=True)


def test_bgen_phase_default_is_shared_across_selected_chromosomes(cohort, tmp_path):
    copyfile(cohort.bgen + '.bgen', tmp_path / 'study_1.bgen')
    write_bgen_with_unphased_variants(cohort, tmp_path / 'study_2', chrom='2')
    args = [str(cohort.phen), '--pedigree', str(cohort.ped), '--bgen', str(tmp_path / 'study_@'),
            '--covar', str(cohort.covar), '--vc_list', '.4', '.6', '--threads', '1']
    for flag in ([], ['--trios-sibs']):
        name = 'dosage' if flag else 'auto'
        gwas.main(gwas.parser.parse_args([*args, *flag, '--chr_range', '1-2', '--out', str(tmp_path / name)]))
    for chromosome in (1, 2):
        with (h5py.File(tmp_path / f'auto_chr_{chromosome}.sumstats.hdf5') as auto,
              h5py.File(tmp_path / f'dosage_chr_{chromosome}.sumstats.hdf5') as expected):
            np.testing.assert_array_equal(auto['estimate'][:], expected['estimate'][:])
            np.testing.assert_array_equal(auto['estimate_ses'][:], expected['estimate_ses'][:])
    gwas.main(gwas.parser.parse_args([*args, '--chr_range', '1', '--out', str(tmp_path / 'selected')]))
    with h5py.File(tmp_path / 'selected_chr_1.sumstats.hdf5') as selected:
        i, = np.flatnonzero(selected['bim'].asstr()[:, 1] == f'm{MARKER}')
        np.testing.assert_allclose(-selected['estimate'][i, 0], dense_oracle(cohort, GROUPS)[0], rtol=3e-6)


def test_filtered_unphased_bgen_variant_does_not_disable_joint_default(cohort, tmp_path):
    mixed = tmp_path / 'mixed'
    write_bgen_with_unphased_variants(cohort, mixed, unphased_marker=2)
    quality = write_table(tmp_path / 'quality.tsv', 'ID INFO', [
        (f'm{i}', 0.5 if i == 2 else 1.0) for i in range(36)])
    options = ['--bgen-quality', str(quality)]
    focal, auto = run_gwas(cohort, tmp_path / 'auto', '--bgen', mixed, options, robust=False)
    _, expected = run_gwas(cohort, tmp_path / 'expected', '--bgen', cohort.bgen, options)
    np.testing.assert_allclose(focal, dense_oracle(cohort, GROUPS), rtol=3e-6, atol=1e-7)
    np.testing.assert_array_equal(auto, expected)


def test_selective_imputation_matches_independent_strata(cohort, tmp_path):
    """A pooled hybrid fit must recover the two disjoint, independently fitted family designs."""
    from snipar.scripts import family

    mapfile = tmp_path / 'map.txt'
    mapfile.write_text('pposition gposition\n1000 0\n1350 0.0035\n')
    parents = tmp_path / 'large'
    family.main(family.parser.parse_args([
        '--vcf', str(cohort.vcf), '--pedigree', str(cohort.ped), '--map', str(mapfile),
        '--chrom', '1', '--impute', '--min-sibship-size', '3', '--p_error', '.001',
        '--threads', '1', '--out', str(parents),
    ]))
    large_ids = [iid for group, fid, iid, *_ in cohort.rows
                 if group == 'siblings' and int(fid.removeprefix('siblings')) % 2]
    large = set(large_ids)
    small_ids = [row[2] for row in cohort.rows if row[2] not in large]
    keep_small, keep_large = tmp_path / 'small.keep', tmp_path / 'large.keep'
    keep_small.write_text('\n'.join(small_ids) + '\n')
    keep_large.write_text('\n'.join(large_ids) + '\n')
    common = [str(cohort.phen), '--map', str(mapfile), '--vc_list', '.4', '.6',
              '--threads', '1', '--covar', str(cohort.covar)]

    def estimates(name, extra):
        out = tmp_path / name
        gwas.main(gwas.parser.parse_args([*common, *extra, '--out', str(out)]))
        with h5py.File(str(out) + '.sumstats.hdf5') as result:
            return np.array([result['estimate'][:, 0], result['estimate_ses'][:, 0]])

    relationships = ['--pedigree', str(cohort.ped)]
    bgen = ['--bgen', str(cohort.bgen)]
    small = estimates('obs', [*bgen, *relationships, '--keep', str(keep_small)])
    big = estimates('imp', [*bgen, '--robust', '--imp', str(parents), '--keep', str(keep_large)])
    hybrid = estimates('mixed', ['--vcf', str(cohort.vcf), *relationships, '--hybrid', '--imp', str(parents)])
    # Conditional residual covariance is block diagonal between the two sets of families.
    usable = np.isfinite(small).all(axis=0) & np.isfinite(big).all(axis=0)
    assert usable.sum() >= 15
    information = 1 / small[1, usable]**2 + 1 / big[1, usable]**2
    expected = (small[0, usable] / small[1, usable]**2 + big[0, usable] / big[1, usable]**2) / information
    np.testing.assert_allclose(hybrid[0, usable], expected, rtol=2e-5, atol=1e-6)
    np.testing.assert_allclose(hybrid[1, usable], information**-.5, rtol=2e-5)

    pure = estimates('pairs', [*bgen, *relationships, '--hybrid', '--keep', str(keep_small)])
    np.testing.assert_allclose(pure, small, equal_nan=True)
    with pytest.raises(ValueError, match='--imp'):
        estimates('missing', [*bgen, *relationships, '--hybrid'])


def test_hybrid_chromosome_files_follow_observed_genotypes(cohort, tmp_path):
    prefix = str(tmp_path / 'parents_@')
    (tmp_path / 'parents_1.hdf5').touch()
    (tmp_path / 'parents_2.hdf5').touch()
    args = gwas.parser.parse_args(['phen', '--bgen', str(cohort.bgen), '--imp', prefix, '--hybrid'])
    _, parents, chroms = gwas._hybrid_files(args)
    assert parents == [str(tmp_path / 'parents_1.hdf5')]
    np.testing.assert_array_equal(chroms, [1])

    args.bgen = str(tmp_path / 'observed_@')
    for chrom in (1, 2):
        (tmp_path / f'observed_{chrom}.bgen').touch()
    (tmp_path / 'parents_2.hdf5').unlink()
    with pytest.raises(ValueError, match='Missing --imp file.*parents_2'):
        gwas._hybrid_files(args)
