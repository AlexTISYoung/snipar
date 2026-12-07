"""Re-run paired robust GWAS on the seeded chromosome 9 storage benchmark cohort."""
import argparse
import hashlib
import json
import os
import platform
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import h5py
import numpy as np
import pandas as pd

from snipar.bgen_filter import BGEN_SUBSET_SUFFIX, filter_bgen
from snipar.read.bgen import _first_allele_dosage
from snipar.read.variants import bgen_variant_ids
from snipar.utilities import open_bgen


def recovery_metadata(imputation):
    with h5py.File(imputation) as h:
        ped = h['pedigree'].asstr()[:]
        # Use offspring records, excluding founder records in the same FID.
        offspring = ped[1:][(ped[1:, 2] != '0') & (ped[1:, 3] != '0')]
        one_parent = (offspring[:, 4:6] == 'True').sum(axis=1) == 1
        rows = np.flatnonzero(np.isin(h['families'].asstr()[:], np.unique(offspring[one_parent, 0])))
        if not len(rows):
            raise ValueError('The pedigree contains no one-parent sibships')
        ids = h['bim_values'].asstr()[:, list(h['bim_columns'].asstr()[:]).index('id')]
        counts = h['num_observed_parental_alleles']
        recovered = np.empty(len(ids))
        for j in range(0, len(ids), 256):
            x = counts[:, j:j + 256][rows]
            recovered[j:j + x.shape[1]] = (x == 4).mean(axis=0)
        maf = h['standard_f'][:]
        maf = np.minimum(maf, 1-maf)
    # Label the fraction as the proportion of selected sibships, not loci.
    metadata = pd.DataFrame({'frac_complete_one_parent': recovered, 'imputation_standard_maf': maf}, index=ids)
    return metadata, len(rows)


def annotate(directory, imputation):
    table = directory / 'chr9_comparison.tsv.gz'
    report_path = directory / 'chr9_comparison.json'
    result = pd.read_csv(table, sep='\t', index_col='SNP')
    metadata, n_families = recovery_metadata(imputation)
    result[metadata.columns] = metadata.loc[result.index]
    result.to_csv(table, sep='\t', index_label='SNP')
    valid = result.dropna()
    valid = valid.assign(se_ratio=valid.se_obs / valid.se_imp)
    bins = [0, .05, .1, .2, .3, .4, .501]
    strata = pd.cut(valid.imputation_standard_maf, bins=bins, include_lowest=True)
    pieces = {'low': [], 'high': []}
    strata_rows = []
    for label, g in valid.groupby(strata, observed=True):
        low, high = np.quantile(g.frac_complete_one_parent, [.25, .75])
        # Include tied fractions; a bin with no spread cannot separate strata.
        if low >= high:
            continue
        for level, group in [('low', g[g.frac_complete_one_parent <= low]),
                             ('high', g[g.frac_complete_one_parent >= high])]:
            pieces[level].append(group)
            strata_rows.append(dict(maf_lower=max(0, label.left), maf_upper=min(.5, label.right),
                                    level=level, n=len(group), median_recovery=group.frac_complete_one_parent.median(),
                                    median_observed_to_imputed_se=group.se_ratio.median()))
    detail = pd.DataFrame(strata_rows)
    detail.to_csv(directory / 'chr9_recovery_by_maf.tsv', sep='\t', index=False)
    summary = {}
    for level, frames in pieces.items():
        g = pd.concat(frames)
        summary[level] = dict(snps=len(g), median_fraction_complete=g.frac_complete_one_parent.median(),
                              median_observed_to_imputed_se=g.se_ratio.median(),
                              mean_marker_maf=g.imputation_standard_maf.mean())
    report = json.loads(report_path.read_text())
    report['one_typed_parent_recovery'] = dict(n_sibships=n_families,
        overall_median_fraction_complete=valid.frac_complete_one_parent.median(),
        overall_min_fraction_complete=valid.frac_complete_one_parent.min(),
        overall_max_fraction_complete=valid.frac_complete_one_parent.max(),
        grouping='Observed parental allele count equals 4 in the archived hard-state imputation. '
                 'Bottom and top quartiles of this fraction computed separately within each MAF bin, '
                 'including threshold ties, then pooled; SE ratio uses all 2048 sibships.',
        maf_bins=bins, tails=summary)
    report_path.write_text(json.dumps(report, indent=2) + '\n')
    print(report['one_typed_parent_recovery'])


def make_phenotypes(source, target_count, seed):
    """Draw exactly the chromosome 9 trait used for the original sibling-only comparison."""
    rng = np.random.default_rng(seed)
    bg = source / 'observed_9.bgen'
    pedigree = pd.read_csv(source / 'pedigree.txt', sep=r'\s+', dtype=str)
    offspring = pedigree.loc[(pedigree.FATHER_ID != '0') & (pedigree.MOTHER_ID != '0')]
    with open_bgen(bg) as reader:
        variants = np.array(bgen_variant_ids(reader)[0], copy=True)
        sample = pd.Index(reader.samples)
        rows = sample.get_indexer(offspring.IID)
        assert np.all(rows >= 0)
        if target_count <= 0 or target_count > len(variants):
            raise ValueError('--target-count must be positive and at most the number of available markers')
        targets = np.linspace(0, len(variants) - 1, target_count, dtype=int)
        # Pick a common, well-called marker in the central third of the panel.
        screen = np.linspace(0, len(variants) - 1, 1200, dtype=int)
        candidates = screen[400:464]
        candidate_doses = _first_allele_dosage(reader, rows, candidates)
        af = candidate_doses.mean(axis=0) / 2.
        ix = np.flatnonzero((af > .25) & (af < .75))[0]
        causal = candidates[ix]
        targets = np.union1d(targets, [causal])
        genotype = candidate_doses[:, ix]
        alleles = reader.allele_ids[causal].split(',')
        parent_rows = sample.get_indexer(offspring[['FATHER_ID', 'MOTHER_ID']].to_numpy().ravel())
        parent_rows = parent_rows.reshape(len(offspring), 2).max(axis=1)
        parent = np.zeros(len(offspring))
        present = parent_rows >= 0
        parent[present] = _first_allele_dosage(reader, parent_rows[present], [causal]).ravel()
        parent[present] -= parent[present].mean()
    family, labels = pd.factorize(offspring.FID)
    residual = np.sqrt(.7) * rng.standard_normal(len(offspring))
    familial = np.sqrt(.3) * rng.standard_normal(len(labels))
    expected_y = .2 * (genotype - genotype.mean()) + .25 * parent
    y = expected_y + familial[family] + residual
    return offspring, variants, targets, causal, alleles, float(af[ix]), present, expected_y, y


def compare(source, output, target_count, seed):
    bg = source / 'observed_9.bgen'
    offspring, variants, targets, causal, alleles, causal_af, _, expected_y, y = make_phenotypes(
        source, target_count, seed)
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='snipar-compare-chr9-') as workdir:
        work = Path(workdir)
        if len(targets) == len(variants):
            panel = bg
        else:
            panel = work / ('panel' + BGEN_SUBSET_SUFFIX)
            filter_bgen(bg, panel, set(variants[targets]))
        focal = work / ('signal' + BGEN_SUBSET_SUFFIX)
        filter_bgen(bg, focal, {variants[causal]})
        runs, tables, expectations = {}, {}, {}
        # The SNP weights are fixed by genotypes and the supplied covariance.
        # Fitting E[y | genotypes] at the causal locus therefore gives the
        # exact conditional expectation over infinitely many residual draws.
        for trait, response in (('realized', y), ('expected', expected_y)):
            phen = work / 'phenotype.txt'
            offspring[['FID', 'IID']].assign(y=response).to_csv(phen, sep='\t', index=False)
            for mode in ['observed', 'imputed']:
                markers = focal if trait == 'expected' and mode == 'observed' else panel
                extra = ['--pedigree', str(source / 'pedigree.txt'), '--no-sibling-transmissions']
                if mode == 'imputed':
                    extra = ['--imp', str(source / 'allele_9')]
                command = [sys.executable, '-m', 'snipar.scripts.gwas', str(phen), '--robust',
                           '--bgen', str(markers.with_suffix('')), '--out', str(work / mode), '--vc_list', '.3', '.7',
                           '--threads', '1', '--cpus', '1', '--map', str(source / 'map.txt'), *extra]
                start = perf_counter()
                with (output / f'chr9_{trait}_{mode}.log').open('w') as stream:
                    subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
                elapsed = perf_counter() - start
                with h5py.File(work / (mode + '.sumstats.hdf5')) as stats:
                    bim = stats['bim'].asstr()[:]
                    if trait == 'realized':
                        runs[mode] = elapsed
                        tables[mode] = pd.DataFrame({'a1': bim[:, 3], 'a2': bim[:, 4],
                            'beta': stats['estimate'][:, 0], 'se': stats['estimate_ses'][:, 0]}, index=bim[:, 1])
                    else:
                        signal, = np.flatnonzero(bim[:, 1] == variants[causal])
                        assert bim[signal, 3] == alleles[0]
                        expectations[mode] = float(stats['estimate'][signal, 0])
    matched = tables['observed'].join(tables['imputed'], how='inner', lsuffix='_obs', rsuffix='_imp')
    a = matched.a1_obs == matched.a1_imp
    flip = (matched.a1_obs == matched.a2_imp) & (matched.a2_obs == matched.a1_imp)
    assert (a & (matched.a2_obs == matched.a2_imp) | flip).all()
    matched.loc[flip, 'beta_imp'] *= -1
    matched.to_csv(output / 'chr9_comparison.tsv.gz', sep='\t', index_label='SNP')
    valid = matched.dropna()
    truth = valid.loc[variants[causal]]
    assert truth.a1_obs == alleles[0]
    checksums = {}
    for name in ('observed_9.bgen', 'allele_9.hdf5', 'pedigree.txt', 'map.txt'):
        with (source / name).open('rb') as stream:
            digest = hashlib.sha256()
            for chunk in iter(lambda: stream.read(1 << 20), b''):
                digest.update(chunk)
            checksums[name] = digest.hexdigest()
    report = dict(input_sha256=checksums, manifest=json.loads((source / 'manifest.json').read_text()), phenotype_seed=seed,
                  phenotype_model='0.2*centered_child_first_allele_dosage + 0.25*centered_typed_parent_dosage '
                                  '(zero if untyped) + independent shared family N(0,0.3) + residual N(0,0.7)',
                  causal_snp=variants[causal], causal_alleles=alleles, causal_af=causal_af,
                  n_people=len(y), n_sibships=offspring.FID.nunique(), panel=len(targets),
                  causal_conditional_expected_estimate=expectations,
                  both_finite=len(valid), observed_finite=int(matched.beta_obs.notna().sum()),
                  imputed_finite=int(matched.beta_imp.notna().sum()), n_allele_flips=int(flip.sum()),
                  correlation=float(valid.beta_obs.corr(valid.beta_imp)),
                  mean_se=valid[['se_obs','se_imp']].mean().to_dict(),
                  median_relative_information_observed=float(np.median((valid.se_imp / valid.se_obs) ** 2)),
                  causal_result={c:float(truth[c]) for c in ('beta_obs','se_obs','beta_imp','se_imp')},
                  elapsed_wall_s=runs, cpus=1, threads=1, phenotype_vc=[.3,.7],
                  precomputed_imputation='allele_9.hdf5', bgen_source=bg.name,
                  imputation_origin='whole chromosome 9 historical storage benchmark; '
                      'benchmarks/prepare_storage_chromosome.py and benchmarks/results/parental_imputation_storage.json',
                  recorded_prior_times_seconds={'phased_ibd_four_threads': 38.25,
                       'imputation_allele_encoding_four_threads_median_of_three': 34.71},
                  timing_basis='single CLI invocation including import, reading and output per route; '
                               'reused Numba caches; excludes prior whole-chromosome imputation',
                  python=sys.version, machine=os.uname().machine, os=platform.platform())
    (output / 'chr9_comparison.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data', type=Path, required=True, help='Chromosome 9 data and imputation directory')
    ap.add_argument('--output', type=Path, required=True, help='Directory for results and GWAS logs')
    ap.add_argument('--target-count', type=int, default=24000)
    ap.add_argument('--seed', type=int, default=473902)
    args = ap.parse_args()
    compare(args.data.resolve(), args.output.resolve(), args.target_count, args.seed)
    annotate(args.output.resolve(), args.data / 'allele_9.hdf5')
