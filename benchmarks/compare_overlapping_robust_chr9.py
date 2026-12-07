"""Compare four robust family GWAS designs on the seeded chromosome 9 cohort."""

import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import h5py
import numpy as np
import pandas as pd

from compare_observed_robust_chr9 import make_phenotypes, recovery_metadata
from snipar.bgen_filter import BGEN_SUBSET_SUFFIX, filter_bgen
from snipar.imputation.duo_transmit import prepare_duo_transmissions
from snipar.read.bgen import _first_allele_dosage
from snipar.utilities import open_bgen


def callable_transmissions(source, offspring, one_parent, sids):
    """Count eligible and heterozygous-parent transmissions in the same HMM context as the GWAS."""
    bg = source / 'observed_9.bgen'
    pairs = offspring[one_parent]
    members = np.array(list(pairs.groupby('FID', sort=False).indices.values()))
    if members.shape != (1024, 2):
        raise ValueError('Joint-call diagnostic requires the 1,024 two-child one-parent families')
    output = np.zeros((len(sids), 4), dtype=int)
    with open_bgen(bg) as reader:
        samples = pd.Index(reader.samples)
        children = samples.get_indexer(pairs.IID)
        parents = samples.get_indexer(pairs[['FATHER_ID', 'MOTHER_ID']].to_numpy().ravel()).reshape(-1, 2).max(axis=1)
        donors, ix = np.unique(parents, return_inverse=True)
        loci = np.arange(len(sids))
        with prepare_duo_transmissions(
            bg, children, parents, loci, mapfile=source / 'map.txt', threads=1, both=True
        ) as table:
            for start in range(0, len(loci), 256):
                block = loci[start : start + 256]
                het = np.rint(_first_allele_dosage(reader, donors, block))[ix] == 1
                called = np.isfinite(table.read(block))
                other = np.isfinite(table.read(block, other_parent=True))
                complete = (called & other)[members].all(axis=1)
                output[block] = np.column_stack(
                    (called.sum(axis=0), (het & called).sum(axis=0), het.sum(axis=0), 2 * complete.sum(axis=0))
                )
    return pd.DataFrame(
        output,
        index=sids,
        columns=['called_transmissions', 'called_heterozygotes', 'typed_heterozygotes', 'joint_children'],
    )


def association(source, work, phenotype, mode, out, log, *, bgen=None, keep=None):
    args = [
        sys.executable,
        '-m',
        'snipar.scripts.gwas',
        str(phenotype),
        '--robust',
        '--bgen',
        str(bgen or source / 'observed_9'),
        '--map',
        str(source / 'map.txt'),
        '--vc_list',
        '.3',
        '.7',
        '--threads',
        '1',
        '--cpus',
        '1',
        '--out',
        str(work / out),
    ]
    if mode == 'imputed':
        args += ['--imp', str(source / 'allele_9')]
    else:
        args += ['--pedigree', str(source / 'pedigree.txt')]
        if mode == 'sibling':
            args.append('--no-sibling-transmissions')
        elif mode == 'overlap':
            args += ['--sibling-transmission-model', 'overlap']
    if keep:
        args += ['--keep', str(keep)]
    start = perf_counter()
    with log.open('w') as stream:
        subprocess.run(args, stdout=stream, stderr=subprocess.STDOUT, check=True)
    elapsed = perf_counter() - start
    with h5py.File(work / (out + '.sumstats.hdf5')) as h:
        markers = h['bim'].asstr()[:]
        table = pd.DataFrame(
            dict(
                BP=markers[:, 2].astype(int),
                A1=markers[:, 3],
                A2=markers[:, 4],
                beta=h['estimate'][:, 0],
                se=h['estimate_ses'][:, 0],
            ),
            index=pd.Index(markers[:, 1], name='SNP'),
        )
    return table, elapsed


def aligned_effects(reference, table):
    table = table.loc[reference.index]
    np.testing.assert_array_equal(reference.BP, table.BP)
    same = (table.A1 == reference.A1) & (table.A2 == reference.A2)
    flip = (table.A2 == reference.A1) & (table.A1 == reference.A2)
    if not (same | flip).all():
        raise ValueError('Alleles differ between GWAS results')
    return table.beta.where(same, -table.beta), table.se


def information(table):
    """Compare inverse-variance sums on the same sites across all four methods."""
    names = ['sibling', 'overlap', 'joint', 'imputed']
    se = table[['se_' + mode for mode in names]].to_numpy(float)
    ok = np.isfinite(se).all(axis=1) & (se > 0).all(axis=1)
    se = se[ok]
    info = 1 / se**2
    total = info.sum(axis=0)
    old, imp = total[0], total[-1]
    comparisons = {}
    for i, name in enumerate(names[1:3], 1):
        gains = info[:, i] / info[:, 0] - 1
        comparisons[name] = dict(
            relative_to_sibling=total[i] / old,
            relative_to_imputed=total[i] / imp,
            gap_closed=(total[i] - old) / (imp - old) if imp > old else None,
            median_sibling_over_method_se=float(np.median(se[:, 0] / se[:, i])),
            median_method_over_imputed_se=float(np.median(se[:, i] / se[:, -1])),
            fraction_more_precise_than_imputed=float(np.mean(info[:, i] > info[:, -1])),
            min_relative_information_gain=float(np.min(gains)),
        )
    return dict(
        markers=int(ok.sum()),
        mean_se=dict(zip(names, se.mean(axis=0))),
        summed_information=dict(zip(names, total)),
        comparisons=comparisons,
        median_overlap_over_joint_se=float(np.median(se[:, 1] / se[:, 2])),
    )


def compare(source, out, archived=None):
    out.mkdir(parents=True, exist_ok=True)
    offspring, sids, _, j, alleles, af, present, expected, y = make_phenotypes(source, 24000, 473902)
    causal = sids[j]
    assert len(sids) == 24000 and len(y) == 4096 and present.sum() == 2048
    with TemporaryDirectory(prefix='snipar-overlap-') as temp:
        work = Path(temp)
        realized = work / 'realized.txt'
        mean = work / 'conditional_mean.txt'
        keep = work / 'one_parent.keep'
        for file, values in [(realized, y), (mean, expected)]:
            offspring[['FID', 'IID']].assign(y=values).to_csv(file, sep='\t', index=False)
        offspring.loc[present, 'IID'].to_csv(keep, header=False, index=False)
        # An isolated marker provides no flanking information to assign parental origin.
        focal = work / ('focal' + BGEN_SUBSET_SUFFIX)
        filter_bgen(source / 'observed_9.bgen', focal, {causal})
        times, all_cases = {}, {}
        for cohort, response, panel, subset, modes in [
            ('all', realized, None, None, ['sibling', 'imputed', 'overlap', 'joint']),
            ('one_parent', realized, None, keep, ['sibling', 'overlap', 'joint']),
            ('conditional_mean', mean, None, None, ['imputed', 'overlap', 'joint']),
            ('isolated_marker', realized, focal.with_suffix(''), None, ['sibling', 'overlap', 'joint']),
        ]:
            all_cases[cohort] = {}
            for mode in modes:
                name = cohort + '_' + mode
                stats, wall = association(
                    source, work, response, mode, name, out / (name + '.log'), bgen=panel, keep=subset
                )
                all_cases[cohort][mode] = stats
                times[name] = wall
                print(f'{name}: {len(stats)} SNPs in {wall:.2f}s', flush=True)
        # Only the plain sibling contrast is independent of flanking transmissions.
        name = 'conditional_mean_sibling'
        stats, times[name] = association(
            source, work, mean, 'sibling', name, out / (name + '.log'), bgen=focal.with_suffix('')
        )
        all_cases['conditional_mean']['sibling'] = stats
        diagnostics = callable_transmissions(source, offspring, present, sids)
    primary = all_cases['all']['sibling']
    result = primary[['BP', 'A1', 'A2']].copy()
    result['causal_DGE'] = np.where(result.index == causal, 0.2, 0.0)
    for group in ['all', 'one_parent']:
        for mode, stats in all_cases[group].items():
            suffix = mode if group == 'all' else mode + '_one_parent'
            result['beta_' + suffix], result['se_' + suffix] = aligned_effects(primary, stats)
    recovery, n_families = recovery_metadata(source / 'allele_9.hdf5')
    result = result.join(recovery).join(diagnostics)
    np.testing.assert_array_equal(result.index, sids)
    if not (result[['called_heterozygotes', 'called_transmissions', 'frac_complete_one_parent']].notna().all().all()):
        raise ValueError('Transmission or parental recovery diagnostics are missing for some loci')
    comparison = {}
    if archived:
        legacy = pd.read_csv(archived, sep='\t', index_col='SNP').loc[result.index]
        if 'beta_joint' in legacy:
            modes = {'sibling': 'sibling', 'overlap': 'overlap', 'joint': 'joint', 'imputed': 'imputed'}
            np.testing.assert_array_equal(result.A1, legacy.A1)
            np.testing.assert_array_equal(result.A2, legacy.A2)
        else:
            modes = {'sibling': 'obs', 'imputed': 'imp'}
            for tag in modes.values():
                np.testing.assert_array_equal(result.A1, legacy['a1_' + tag])
                np.testing.assert_array_equal(result.A2, legacy['a2_' + tag])
        for mode, tag in modes.items():
            for column in ['beta', 'se']:
                previous = legacy[column + '_' + tag].to_numpy(np.float32)
                current = result[column + '_' + mode].to_numpy(np.float32)
                if mode == 'imputed':
                    result[column + '_imputed_previous'] = previous
                    comparison['imputed_' + column + '_changed'] = int(np.count_nonzero(current != previous))
                    comparison['imputed_' + column + '_max_abs_change'] = float(np.max(np.abs(current - previous)))
                else:
                    np.testing.assert_array_equal(current, previous)
                    comparison[mode + '_' + column + '_unchanged'] = len(current)
    result.to_csv(out / 'chr9_robust_models.tsv.gz', sep='\t')
    digests = {}
    for filename in ('observed_9.bgen', 'allele_9.hdf5', 'pedigree.txt', 'map.txt'):
        digest = hashlib.sha256()
        with (source / filename).open('rb') as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b''):
                digest.update(chunk)
        digests[filename] = digest.hexdigest()
    summary = {
        'inputs_sha256': digests,
        'people': len(y),
        'sibships': offspring.FID.nunique(),
        'one_parent_sibships': n_families,
        'vc': [0.3, 0.7],
        'phenotype_seed': 473902,
        'causal': str(causal),
        'causal_alleles': list(alleles),
        'causal_frequency': float(af),
        'causal_true_dge': 0.2,
        'info': information(result),
        'allele_aligned_correlations': result[['beta_sibling', 'beta_overlap', 'beta_joint', 'beta_imputed']]
        .corr()
        .to_dict(),
        'causal_results': {},
        'one_parent_only': {},
        'diagnostics': {},
        'seconds': times,
        'timing': 'Single CLI invocation per job, 1 process, 1 thread. Full 24,000-marker BGEN except isolated marker and sibling-only conditional mean.',
        'platform': platform.platform(),
        'python': platform.python_version(),
    }
    if archived:
        summary['archive_comparison'] = comparison
    causal_row = result.loc[causal]
    for mode in ['sibling', 'imputed', 'overlap', 'joint']:
        stats = all_cases['conditional_mean'][mode].loc[causal]
        assert stats.A1 == alleles[0] and causal_row.A1 == alleles[0]
        beta, se = float(causal_row['beta_' + mode]), float(causal_row['se_' + mode])
        summary['causal_results'][mode] = dict(
            beta=beta,
            se=se,
            interval_95=[beta - 1.959964 * se, beta + 1.959964 * se],
            covers_true_effect=bool(abs(beta - 0.2) <= 1.959964 * se),
            conditional_mean_beta=float(stats.beta),
            conditional_bias_in_se=(float(stats.beta) - 0.2) / se,
        )
    for group, g in result.groupby(
        pd.cut(result.imputation_standard_maf, [0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.501], include_lowest=True),
        observed=True,
    ):
        summary.setdefault('maf', {})[str(group)] = information(g)
    for field in ['frac_complete_one_parent', 'called_heterozygotes']:
        bins = pd.cut(result.imputation_standard_maf, [0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.501], include_lowest=True)
        grouped = result.groupby(bins, observed=True)[field]
        for level, use in [
            ('low', result[field] <= grouped.transform(lambda s: s.quantile(0.25))),
            ('high', result[field] >= grouped.transform(lambda s: s.quantile(0.75))),
        ]:
            summary.setdefault('within_maf_quartiles', {}).setdefault(field, {})[level] = information(result.loc[use])
    for mode in ['overlap', 'joint']:
        se = result[['se_sibling_one_parent', 'se_' + mode + '_one_parent']].to_numpy(float)
        mask = np.isfinite(se).all(axis=1) & (se > 0).all(axis=1)
        summary['one_parent_only'][mode] = dict(
            markers=int(mask.sum()),
            summed_info_gain=(se[mask, 1] ** -2).sum() / (se[mask, 0] ** -2).sum() - 1,
            median_sibling_over_method_se=float(np.median(se[mask, 0] / se[mask, 1])),
            mean_sibling_se=float(se[mask, 0].mean()),
            mean_method_se=float(se[mask, 1].mean()),
        )
    isolated = all_cases['isolated_marker']
    for metric in ['beta', 'se']:
        for mode in ['overlap', 'joint']:
            np.testing.assert_allclose(isolated['sibling'][metric], isolated[mode][metric], rtol=1e-7)
    summary['isolated_marker'] = {
        name: dict(beta=float(v.iloc[0].beta), se=float(v.iloc[0].se)) for name, v in isolated.items()
    }
    summary['diagnostics'] = dict(
        child_marker_cells=int(present.sum() * len(sids)),
        called=int(result.called_transmissions.sum()),
        joint_cells=int(result.joint_children.sum()),
        causal_joint_children=int(causal_row.joint_children),
        het_parent_cells=int(result.typed_heterozygotes.sum()),
        called_het_parent_cells=int(result.called_heterozygotes.sum()),
        median_called_het_per_marker=float(result.called_heterozygotes.median()),
    )
    (out / 'chr9_robust_models.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument(
        '--previous', type=Path, help='Prior two- or four-estimator per-marker results for matched comparison'
    )
    args = parser.parse_args()
    compare(args.data.resolve(), args.output.resolve(), args.previous)
