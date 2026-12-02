"""Compare the observed and imputation-based robust GWAS on the bundled tutorial."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import os
from pathlib import Path
import platform
import re
import shutil
from statistics import median
import subprocess
import sys
from time import perf_counter

import h5py
import numpy as np


FAMILY_SEED = 1202
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'snipar' / 'example' / 'example_data'


def family_sets():
    with gzip.open(DATA / 'chr_1.vcf.gz', 'rt') as stream:
        observed = set(next(line for line in stream if line.startswith('#CHROM')).split()[9:])
    ped = np.loadtxt(DATA / 'pedigree.txt', dtype=str, skiprows=1)
    phen = set(np.loadtxt(DATA / 'phenotype.txt', dtype=str, usecols=1, skiprows=1))
    typed = Counter((father, mother) for _, iid, father, mother in ped if iid in observed)
    groups = defaultdict(list)
    for _, iid, father, mother in ped:
        if iid not in phen or iid not in observed:
            continue
        parents = int(father in observed) + int(mother in observed)
        if parents == 2:
            group = 'trios'
        elif typed[father, mother] >= 2:
            group = 'one_parent_sibs' if parents else 'zero_parent_sibs'
        elif parents == 1:
            group = 'isolated_duos'
        else:
            continue
        groups[group].append(iid)
    groups['background'] = groups['trios'] + groups['isolated_duos'] + groups['zero_parent_sibs']
    return groups, len(observed), len(phen)


def timed(command, log, env, allow_empty=False):
    start = perf_counter()
    with log.open('w') as stream, subprocess.Popen(command, env=env, stdout=stream, stderr=subprocess.STDOUT) as process:
        rss = None
        if hasattr(os, 'wait4'):
            _, status, usage = os.wait4(process.pid, 0)
            process.returncode = os.waitstatus_to_exitcode(status)
            rss = usage.ru_maxrss / (2**20 if sys.platform == 'darwin' else 1024)
        else:
            process.wait()
    elapsed = perf_counter() - start
    failure = None
    if process.returncode:
        failure = 'No individuals with phenotype observations and genotype observations for this family design'
        if not allow_empty or f'ValueError: {failure}' not in log.read_text():
            raise RuntimeError(f'{command[2]} exited with code {process.returncode}. See {log}.')
    return elapsed, rss, failure


def read_estimates(prefix, bim):
    with h5py.File(str(prefix) + '.sumstats.hdf5') as h:
        markers = h['bim'].asstr()[:]
        ix = {sid: i for i, sid in enumerate(bim[:, 1])}
        rows = [ix[sid] for sid in markers[:, 1]]
        a1, a2 = bim[rows, 4:6].T
        same = (markers[:, 3] == a1) & (markers[:, 4] == a2)
        flipped = (markers[:, 3] == a2) & (markers[:, 4] == a1)
        if len(set(rows)) != len(rows) or not (same | flipped).all():
            raise ValueError('Variant or allele mismatch with tutorial truth')
        data = np.full((len(bim), 2), np.nan)
        data[rows, 0] = np.where(same, 1., -1.) * h['estimate'][:, 0]
        data[rows, 1] = h['estimate_ses'][:, 0]
        return data


def write_comparison(path, bim, truth, observed, imputed):
    """Write one row per tutorial SNP, with both DGE estimates oriented to BIM A1."""
    with gzip.open(path, 'wt', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['SNP', 'BP', 'A1', 'A2', 'true_DGE', 'observed_beta', 'observed_SE',
                         'imputed_beta', 'imputed_SE'])
        writer.writerows(zip(bim[:, 1], bim[:, 3], bim[:, 4], bim[:, 5], truth,
                             observed[:, 0], observed[:, 1], imputed[:, 0], imputed[:, 1]))


def performance(data, truth):
    beta, se = data.T
    valid = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    summary = dict(finite=int(valid.sum()), unavailable=int((~valid).sum()))
    if valid.sum() > 2:
        x, y, se = truth[valid], beta[valid], se[valid]
        xc = x - x.mean()
        slope = (xc @ (y - y.mean())) / (xc @ xc)
        residual = (y - y.mean()) - slope * xc
        diff = y - x
        summary.update(slope=float(slope), slope_se=float(np.sqrt((residual @ residual) / ((len(x)-2) * (xc @ xc)))),
                       mean_error=float(diff.mean()), rmse=float(np.sqrt(np.mean(diff**2))),
                       mean_se=float(se.mean()), coverage_95=float(np.mean(np.abs(diff / se) <= 1.95996398454)))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path, help='Directory for commands, logs, estimates and JSON')
    parser.add_argument('--repeats', type=int, default=3, help='Timed repetitions of each complete workload after warmup')
    parser.add_argument('--threads', type=int, default=2)
    args = parser.parse_args()
    if min(args.repeats, args.threads) < 1:
        parser.error('Thread and repeat counts must be positive')
    out = args.output.resolve()
    out.mkdir(exist_ok=True, parents=True)
    groups, typed, phen = family_sets()
    for name, ids in groups.items():
        (out / f'{name}.keep').write_text('\n'.join(ids) + '\n')
    for suffix in ('.bgen', '.sample'):
        shutil.copyfile(DATA / ('chr_1' + suffix), out / ('chr_1' + suffix))
    bgen = ['--bgen', str(out / 'chr_1')]
    ped = ['--pedigree', str(DATA / 'pedigree.txt')]
    genetic_map = ['--map', str(DATA / 'genetic_map.txt')]
    common = ['--threads', str(args.threads)]
    env = os.environ | dict(OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1',
                            OMP_NUM_THREADS=str(args.threads),
                            PYTHONPATH=os.pathsep.join((str(ROOT), os.environ.get('PYTHONPATH', ''))))
    # family.py samples calibrating relatives and LD rows through NumPy.
    seeded_cli = (f'import numpy as np, runpy; np.random.seed({FAMILY_SEED}); '
                  "runpy.run_module('snipar.scripts.family', run_name='__main__', alter_sys=True)")
    family = [sys.executable, '-c', seeded_cli, '--bgen', str(out / 'chr_@'), '--chr_range', '1', *ped, *genetic_map, *common, '--impute']
    imputed = out / 'family'
    gwas = [sys.executable, '-m', 'snipar.scripts.gwas', str(DATA / 'phenotype.txt'), *common, '--cpus', '1']
    jobs = {
        'family': [*family, '--out', str(imputed) + '_@'],
        'observed': [*gwas, *bgen, *ped, '--robust', *genetic_map],
        'imputed': [*gwas, *bgen, '--imp', str(imputed) + '_1', '--robust'],
        'observed_vcf': [*gwas, '--vcf', str(DATA / 'chr_1.vcf.gz'), *ped, '--robust', *genetic_map],
        'observed_king': [*gwas, *bgen, '--king', str(DATA / 'king.kin0'), '--agesex', str(DATA / 'agesex.txt'),
                          '--robust', *genetic_map],
    }
    result = dict(platform=platform.platform(), machine=platform.machine(), python=platform.python_version(),
                  threads=args.threads, workers=1, repeats=args.repeats, family_seed=FAMILY_SEED, genotyped=typed, phenotyped=phen,
                  subjects={name: len(ids) for name, ids in groups.items()}, timings={}, analyses={}, comparisons={})
    times, peaks = defaultdict(list), defaultdict(list)
    # The first pass also generates the matched imputation file. Later passes
    # rotate the GWAS order and freshly infer IBD and impute on every pass.
    modes = list(jobs)[1:]
    bim = np.loadtxt(DATA / 'chr_1.bim', dtype=str)
    truth = np.loadtxt(DATA / 'phenotype.effects.txt')[:, 0]
    reference = {}
    for repeat in range(args.repeats + 1):
        order = ['family', *modes[repeat % len(modes):], *modes[:repeat % len(modes)]]
        for mode in order:
            cmd = jobs[mode] if mode == 'family' else [*jobs[mode], '--out', str(out / mode)]
            runtime, rss, _ = timed(cmd, out / f'{mode}.{repeat}.log', env)
            if mode != 'family':
                current = read_estimates(out / mode, bim)
                if repeat:
                    np.testing.assert_array_equal(current, reference[mode])
                else:
                    reference[mode] = current
            if repeat:
                times[mode].append(runtime)
                if rss is not None:
                    peaks[mode].append(rss)
        print(f'Finished full-cohort pass {repeat + 1}/{args.repeats + 1}', flush=True)
    for mode in jobs:
        result['timings'][mode] = dict(wall_s=times[mode], median_s=median(times[mode]),
                                       median_peak_mib=median(peaks[mode]) if peaks[mode] else None)
    joint_times = [a + b for a, b in zip(times['family'], times['imputed'])]
    result['imputed_pipeline_median_s'] = median(joint_times)
    results = {}
    for name in ['all', *groups]:
        entries = {}
        for mode in (modes if name == 'all' else ['observed', 'imputed']):
            prefix = out / (mode if name == 'all' else f'{name}.{mode}')
            log = out / f'{mode}.{args.repeats}.log'
            failure = None
            if name != 'all':
                log = out / f'{name}.{mode}.log'
                _, _, failure = timed([*jobs[mode], '--keep', str(out / f'{name}.keep'), '--out', str(prefix)],
                                      log, env, allow_empty=mode == 'imputed')
            data = np.full((len(truth), 2), np.nan) if failure else read_estimates(prefix, bim)
            n = re.search(r'Using (\d+) individuals eligible', log.read_text())
            entries[mode] = dict(eligible=int(n[1]), **performance(data, truth))
            if failure:
                entries[mode]['error'] = failure
            results[name, mode] = data
        result['analyses'][name] = entries
        a, b = results[name, 'observed'][:, 0], results[name, 'imputed'][:, 0]
        valid = np.isfinite(a) & np.isfinite(b)
        result['comparisons'][name] = dict(common=int(valid.sum()),
                                           correlation=float(np.corrcoef(a[valid], b[valid])[0, 1]) if valid.sum() > 1 else None)
    for alt in ['observed_vcf', 'observed_king']:
        np.testing.assert_allclose(results['all', 'observed'], results['all', alt], rtol=2e-6, atol=1e-9, equal_nan=True)
        result['comparisons'][alt] = dict(max_abs_beta_se_diff=np.nanmax(np.abs(results['all', 'observed'] -
                                                                                results['all', alt]), axis=0).tolist())
    write_comparison(out / 'tutorial_comparison.tsv.gz', bim, truth, results['all', 'observed'], results['all', 'imputed'])
    target = out / 'observed_robust_gwas.json'
    target.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(f'Results written to {target}')


if __name__ == '__main__':
    main()
