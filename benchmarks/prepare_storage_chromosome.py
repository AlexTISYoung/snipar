"""Construct an independent whole-chromosome family cohort for the storage benchmark.

Inputs are the public Phase 3 chr9 GRCh37 VCF and population panel, and the
SHAPEIT b37 genetic map. Writes matching phased BGEN and PLINK BED hard calls,
a pedigree, map, and generation manifest. No imputed dosages enter the generator.
"""
import argparse
from contextlib import ExitStack
import csv
import gzip
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np

from snipar.map import _linear_endpoints
from snipar.vcf import _BedWriter, _PhasedWriter


def collect_markers(vcf_path, panel_path, n_markers):
    with panel_path.open() as stream:
        populations = {row['sample']: row['pop'] for row in csv.DictReader(stream, delimiter='\t')
                       if row['super_pop'] == 'EUR'}
    sites, calls = [], []
    with gzip.open(vcf_path, 'rb') as stream:
        header = next(line for line in stream if line.startswith(b'#CHROM'))
        samples = [s.decode() for s in header.split()[9:]]
        rows = np.array([i for i, s in enumerate(samples) if s in populations])
        pops = np.array([populations[samples[i]] for i in rows])
        for index, line in enumerate(stream):
            # Sample every fourth input record before decoding its genotype string.
            # Rank thinning below gives chromosome-wide coverage including the ends.
            if index % 4:
                continue
            chrom, bp, sid, ref, alt, _, filt, _, fmt, genotypes = line.split(b'\t', 9)
            if (chrom != b'9' or filt != b'PASS' or fmt != b'GT' or not sid.startswith(b'rs')
                    or ref not in (b'A', b'C', b'G', b'T') or alt not in (b'A', b'C', b'G', b'T')):
                continue
            genotypes = genotypes.rstrip(b'\r\n')
            if len(genotypes) != 4 * len(samples) - 1:
                continue
            raw = np.frombuffer(genotypes, np.uint8)
            if not np.all(raw[1::4][rows] == 124):
                continue
            hap = np.stack((raw[::4][rows], raw[2::4][rows]), axis=1).ravel() - 48
            freq = hap.mean()
            pos = int(bp)
            if hap.max() > 1 or not .05 <= freq <= .95 or (sites and pos <= sites[-1][0]):
                continue
            sites.append((pos, sid, ref, alt))
            calls.append(hap)
    if len(sites) < n_markers:
        raise ValueError(f'Only {len(sites)} eligible chr9 markers for {n_markers} requested')
    keep = np.linspace(0, len(sites) - 1, n_markers, dtype=int)
    return [sites[i] for i in keep], np.stack([calls[i] for i in keep]), pops, len(sites)


def switching_paths(cm, rate, shape, rng):
    """Draw independent Poisson crossover/switch events and a random first homologue."""
    state = rng.integers(0, 2, shape, dtype=np.uint8)
    event_counts = rng.poisson(rate * (cm[-1] - cm[0]), size=state.size)
    event_row = np.repeat(np.arange(state.size), event_counts)
    locations = np.searchsorted(cm, rng.uniform(cm[0], cm[-1], len(event_row)))
    sort = np.argsort(locations, kind='stable')
    return state, locations[sort], event_row[sort]


def make_pedigree(directory, n):
    people, families, roles = [], [], []
    with (directory / 'pedigree.txt').open('w') as ped:
        ped.write('FID IID FATHER_ID MOTHER_ID\n')
        for i in range(n):
            fid = f'F{i+1:04d}'
            dad, mum = f'{fid}_p', f'{fid}_m'
            for role, iid in enumerate((dad, mum, f'{fid}_a', f'{fid}_b')):
                parents = '0 0' if role < 2 else f'{dad} {mum}'
                ped.write(f'{fid} {iid} {parents}\n')
                if role >= 2 or (i % 4 < 2 and role == i % 4):
                    people.append(iid.encode())
                    families.append(i)
                    roles.append(role)
    return people, np.array(families), np.array(roles)


def run(args):
    sites, haplotypes, pops, eligible = collect_markers(args.vcf, args.panel, args.markers)
    print(f'Selected {len(sites):,} whole-chromosome sites from {eligible:,} eligible records', flush=True)
    rng = np.random.default_rng(args.seed)
    n, m = args.families, len(sites)
    with gzip.open(args.map, 'rt') as stream:
        anchors = np.loadtxt(stream, skiprows=1, usecols=[0, 2])
    pos = np.array([site[0] for site in sites])
    cm = np.interp(pos, anchors[:, 0], anchors[:, 1])
    _linear_endpoints(pos, cm, anchors[:, 0], anchors[:, 1])
    if np.any(np.diff(cm) < 0):
        raise ValueError('Genetic map is out of order')
    families_pop = rng.choice(pops, n)
    donors = np.empty((n, 4, 2), np.intp)
    for i, population in enumerate(families_pop):
        # Each parental homologue is a new gamete from a reference donor.
        # Four different people per family; the reference panel recurs across families.
        ids = rng.choice(np.flatnonzero(pops == population), 4, replace=False)
        donors[i] = 2 * ids[:, None] + np.arange(2)
    parent_paths = switching_paths(cm, .01, (n, 4), rng)
    child_paths = switching_paths(cm, .01, (n, 2, 2), rng)
    people, families, roles = make_pedigree(args.out, n)
    phase_paths = switching_paths(cm, args.switch_rate, (len(people),), rng)
    paths = (parent_paths, child_paths, phase_paths)
    event_bounds = [np.searchsorted(locations, np.arange(m + 1)) for _, locations, _ in paths]
    parent_track, child_track, swaps = (path[0] for path in paths)
    local_parents = (np.arange(2) * 2)[None, None, :]
    hap_rows = np.arange(n)[:, None, None]
    specimen = np.arange(len(people))
    flipped_alleles = 0
    with ExitStack() as stack:
        bgen = _PhasedWriter(stack, args.out / 'observed_9', people)
        bed = _BedWriter(stack, args.out / 'observed_9', people)
        for j, (bp, sid, ref, alt) in enumerate(sites):
            for (states, _, rows), bounds in zip(paths, event_bounds):
                if bounds[j] != bounds[j + 1]:
                    np.bitwise_xor.at(states.ravel(), rows[bounds[j]:bounds[j + 1]], 1)
            parents = haplotypes[j, np.take_along_axis(donors, parent_track[..., None], axis=2)[..., 0]]
            children = parents[hap_rows, local_parents + child_track]
            observed = np.concatenate((parents.reshape(n, 2, 2), children), axis=1)[families, roles]
            # Independent allele miscoding on observed inputs only; hard dosages
            # in the BED and BGEN remain identical.
            numbers = rng.binomial(observed.size, args.error_rate)
            flipped_alleles += numbers
            if numbers:
                observed.ravel()[rng.choice(observed.size, numbers, replace=False)] ^= 1
            a, b = observed[specimen, swaps], observed[specimen, 1 - swaps]
            for writer in (bed, bgen):
                writer.write(b'9', bp, sid, ref, alt, a, b)
        bgen.finish()
    np.savetxt(args.out / 'map.txt', np.column_stack((pos, cm)), fmt=['%d', '%.9f'],
               header='pposition gposition', comments='')
    typed_fathers = int(np.count_nonzero(roles == 0))
    typed_mothers = int(np.count_nonzero(roles == 1))
    details = dict(seed=args.seed, families=n, siblings_per_family=2,
                   both_parents_missing=n - typed_fathers - typed_mothers,
                   typed_fathers=typed_fathers, typed_mothers=typed_mothers, observed_people=len(people), markers=m,
                   chromosome=9, eligible_subsampled_markers=eligible, reference_samples=len(pops),
                   population_family_counts={str(p): int((families_pop == p).sum()) for p in np.unique(pops)},
                   bp=[int(pos[0]), int(pos[-1])], cm=[float(cm[0]), float(cm[-1])],
                   parental_meiosis_events=len(parent_paths[1]), offspring_meiosis_events=len(child_paths[1]),
                   phase_switches=len(phase_paths[1]), switches_per_cm=args.switch_rate,
                   genotype_allele_error=args.error_rate, simulated_miscopied_alleles=flipped_alleles)
    details['source_sha256'] = {}
    for name in ('vcf', 'panel', 'map'):
        with getattr(args, name).open('rb') as stream:
            details['source_sha256'][name] = hashlib.file_digest(stream, 'sha256').hexdigest()
    (args.out / 'manifest.json').write_text(json.dumps(details, indent=2) + '\n')
    print(json.dumps(details), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for field in ('vcf', 'panel', 'map', 'out'):
        p.add_argument('--' + field, type=Path, required=True)
    p.add_argument('--families', type=int, default=2048)
    p.add_argument('--markers', type=int, default=24_000)
    p.add_argument('--seed', type=int, default=20261202)
    p.add_argument('--switch-rate', type=float, default=.01)
    p.add_argument('--error-rate', type=float, default=.0005)
    args = p.parse_args()
    if args.families < 1 or args.markers < 2 or args.switch_rate < 0 or not 0 <= args.error_rate <= 1:
        p.error('Invalid family count, marker count, or error rate')
    args.out.mkdir(parents=True, exist_ok=True)
    # Publish only complete inputs and allow a failed generation to be retried.
    destination = args.out
    with tempfile.TemporaryDirectory(dir=destination) as staging:
        args.out = Path(staging)
        run(args)
        for path in args.out.iterdir():
            path.replace(destination / path.name)
