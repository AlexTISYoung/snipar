"""Benchmark full-chromosome family GWAS and a sparse PGS with two parental dosage layouts."""
import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

from bed_reader import open_bed
import h5py
import numpy as np


def prepare_phenotype_and_score(bed, pedigree, output, variants, seed):
    """Construct a genotyped-offspring sample and a reproducible, non-null quantitative trait."""
    rng = np.random.default_rng(seed)
    data = open_bed(bed, count_A1=True)
    ped = np.loadtxt(pedigree, dtype=str, ndmin=2)
    header = ped[0].tolist()
    fid, iid, father, mother = ped[1:, [header.index(k) for k in ('FID', 'IID', 'FATHER_ID', 'MOTHER_ID')]].T
    parents_listed = (father != '0') & (mother != '0')
    children = dict(zip(iid[parents_listed], fid[parents_listed]))
    rows = np.flatnonzero(np.isin(data.iid, list(children)))
    if not len(rows):
        raise ValueError('No genotyped offspring with both parental IDs in the pedigree')
    if not 1 <= variants <= data.sid_count:
        raise ValueError('Score size must be positive and no larger than the marker count')

    markers = np.sort(rng.choice(data.sid_count, variants, replace=False))
    effects = rng.normal(size=variants) / np.sqrt(variants)
    calls = data.read(index=(rows, markers), dtype='float64', num_threads=1)
    missing_rows, missing_markers = np.where(np.isnan(calls))
    if len(missing_rows):
        calls[missing_rows, missing_markers] = np.nanmean(calls, axis=0)[missing_markers]
    score = calls @ effects
    if not np.isfinite(score).all() or not score.std():
        raise ValueError('The generated score is missing or constant')
    score = (score - score.mean()) / score.std()
    ids = data.iid[rows]
    group = np.array([children[iid] for iid in ids])
    families, index = np.unique(group, return_inverse=True)
    phenotype = np.sqrt(.25) * score + np.sqrt(.15) * rng.normal(size=len(families))[index]
    phenotype += np.sqrt(.60) * rng.normal(size=len(rows))
    with (output / 'phenotype.txt').open('w') as out:
        out.write('FID IID trait\n')
        for fid, iid, y in zip(group, ids, phenotype):
            out.write(f'{fid} {iid} {y:.17g}\n')
    with (output / 'weights.txt').open('w') as out:
        out.write('SNP A1 A2 b\n')
        for j, b in zip(markers, effects):
            out.write(f'{data.sid[j]} {data.allele_1[j]} {data.allele_2[j]} {b:.17g}\n')
    checksums = {}
    for name in ('phenotype.txt', 'weights.txt'):
        with (output / name).open('rb') as stream:
            checksums[name] = hashlib.sha256(stream.read()).hexdigest()
    return dict(genotyped_samples=data.iid_count, phenotyped_offspring=len(rows),
                families=len(families), chromosome_markers=data.sid_count, scoring_markers=variants,
                input_sha256=checksums)


def run_timed(command, output, env):
    """Capture the kernel-reported maximum resident set of the single-worker CLI."""
    start = perf_counter()
    with output.open('w') as log, subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env) as child:
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
    if child.returncode:
        raise RuntimeError(f'Command exited with status {child.returncode}: {output}')
    # ru_maxrss is reported in bytes on Darwin and KiB on Linux.
    return dict(wall_seconds=perf_counter() - start,
                peak_rss_mib=usage.ru_maxrss / (2**20 if sys.platform == 'darwin' else 1024))


def validate_outputs(output):
    reference, candidate = output / 'float', output / 'allele'
    names = {p.name for p in reference.iterdir() if p.suffix in ('.txt', '.gz', '.hdf5')}
    if names != {p.name for p in candidate.iterdir() if p.suffix in ('.txt', '.gz', '.hdf5')}:
        raise ValueError('The two pipelines produced different file sets')
    counts = {}
    for name in sorted(names):
        a, b = reference / name, candidate / name
        if name.endswith('.hdf5'):
            with h5py.File(a, 'r') as x, h5py.File(b, 'r') as y:
                if x.keys() != y.keys():
                    raise ValueError(f'HDF5 field mismatch in {name}')
                for key in x:
                    left, right = x[key][...], y[key][...]
                    if left.shape != right.shape or left.dtype != right.dtype:
                        raise ValueError(f'Size or dtype mismatch in {name}/{key}')
                    # Byte views compare signed zeros and floating-point NaN payloads.
                    if left.dtype.hasobject:
                        same = np.array_equal(left, right)
                    else:
                        same = left.tobytes() == right.tobytes()
                    if not same:
                        raise ValueError(f'Numerical mismatch in {name}/{key}')
            continue
        open_text = gzip.open if name.endswith('.gz') else open
        with open_text(a, 'rb') as x, open_text(b, 'rb') as y:
            left = x.read()
            if left != y.read():
                raise ValueError(f'Text output mismatch in {name}')
        counts[name] = max(0, len(left.splitlines()) - 1)
    if not {'pgs.effects.txt', 'pgs.pgs.txt'}.issubset(names) or not any(n.endswith('.sumstats.hdf5') for n in names):
        raise ValueError('Required downstream outputs are missing')
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bed', type=Path, help='Observed chromosome BED file, including .bed')
    parser.add_argument('pedigree', type=Path, help='FID IID FATHER_ID MOTHER_ID table')
    parser.add_argument('float_file', type=Path, help='Gzip-float imputation HDF5 file')
    parser.add_argument('allele_file', type=Path, help='Allele-count imputation HDF5 file')
    parser.add_argument('output', type=Path, help='Directory for measurements, simulated phenotype and CLI outputs')
    parser.add_argument('--seed', type=int, default=93271)
    parser.add_argument('--variants', type=int, default=256, help='Number of score markers sampled across the chromosome')
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--batch-size', type=int, default=256, help='GWAS markers per batch')
    parser.add_argument('--repeats', type=int, default=3, help='Measured runs after one warmup per command')
    parser.add_argument('--prepare-only', action='store_true', help='Write the phenotype and weights and exit')
    args = parser.parse_args()
    if min(args.repeats, args.threads, args.batch_size) < 1:
        parser.error('Trials, threads, and batch size must be positive')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    bed = args.bed.resolve()
    details = prepare_phenotype_and_score(bed, args.pedigree.resolve(), output, args.variants, args.seed)
    if args.prepare_only:
        print(json.dumps(details))
        return
    chromosomes = np.unique(open_bed(bed).chromosome)
    if len(chromosomes) != 1:
        parser.error('Provide one chromosome at a time')
    shared = ['--bed', str(bed.with_suffix('')), '--chr_range', str(chromosomes[0]), '--threads', str(args.threads)]
    environments = os.environ | dict(OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1',
                                     OMP_NUM_THREADS=str(args.threads), NUMBA_CACHE_DIR=str(output / 'numba-cache'))
    jobs = {}
    for label, path in [('float', args.float_file), ('allele', args.allele_file)]:
        directory = output / label
        directory.mkdir(exist_ok=True)
        inputs = [*shared, '--imp', str(path.resolve().with_suffix(''))]
        jobs['gwas', label] = [sys.executable, '-m', 'snipar.scripts.gwas', str(output / 'phenotype.txt'), *inputs,
                               '--cpus', '1', '--batch_size', str(args.batch_size), '--out', str(directory / f'gwas_{chromosomes[0]}')]
        jobs['pgs', label] = [sys.executable, '-m', 'snipar.scripts.pgs', str(directory / 'pgs'), *inputs,
                              '--weights', str(output / 'weights.txt'), '--phenofile', str(output / 'phenotype.txt')]
    trials = []
    for rep in range(args.repeats + 1):
        for workflow in ('gwas', 'pgs'):
            labels = ['float', 'allele'] if rep % 2 == 0 else ['allele', 'float']
            for label in labels:
                result = run_timed(jobs[workflow, label], output / label / f'{workflow}-{rep}.log', environments)
                trials.append(dict(workflow=workflow, encoding=label, repetition=rep, **result))
                print(json.dumps(trials[-1]), flush=True)
    counts = validate_outputs(output)
    medians = []
    for workflow, label in jobs:
        selected = [r for r in trials if r['workflow'] == workflow and r['encoding'] == label and r['repetition']]
        medians.append(dict(workflow=workflow, encoding=label, **{
            field: median(r[field] for r in selected) for field in ('wall_seconds', 'peak_rss_mib')}))
    report = dict(cohort=details, seed=args.seed, measured_repeats=args.repeats, threads=args.threads,
                  gwas_batch=args.batch_size, output_data_rows=counts, exact_output_parity=True, trials=trials,
                  medians=medians, commands=[command for command in jobs.values()])
    (output / 'downstream.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(medians))


if __name__ == '__main__':
    main()
