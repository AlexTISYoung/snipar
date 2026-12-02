"""Prepare observed 1000 Genomes families for a chromosome 22 storage benchmark.

Download the GRCh38 NYGC 3,202-sample phased VCF, corresponding pedigree and
genetic map as in benchmarks/EUR_1000G.rst. Then run

    python benchmarks/prepare_observed_storage.py chr22.vcf.gz pedigree_population.txt chr22.map.gz observed

Parents are masked at the sample level before allele-frequency filtering.
The output BED is unphased and contains only the selected relatives. The public
inputs are the NYGC phased panel and pedigree at
https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/
and the versioned SHAPEIT map at
https://github.com/odelaneau/shapeit/blob/c34d4db3e99a2f7e23deb727671ae260901a5886/resources/maps/b38/chr22.b38.gmap.gz.
The reproduction commands in EUR_1000G.rst give the full download paths.
"""
import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

from prepare_1000g_eur import BASES, read_diploid_gt, vcf_header, write_bed_genotypes


def select_families(pedigree, samples, out):
    available = set(samples)
    offspring = defaultdict(list)
    with pedigree.open() as source:
        next(source)
        for line in source:
            _, child, father, mother, sex, _, ancestry = line.split()
            if {child, father, mother} <= available:
                # Some full siblings have different published FamilyIDs.
                offspring[father, mother].append((child, sex, ancestry))

    selected, used, masks = [], set(), []
    with ((out / 'pedigree.txt').open('w') as ped, (out / 'chr_22.fam').open('w') as fam,
          (out / 'masks.tsv').open('w') as mask):
        ped.write('FID IID FATHER_ID MOTHER_ID\n')
        mask.write('FID\tFATHER_ID\tMOTHER_ID\tN_OFFSPRING\tMISSING_PARENTS\tSUPERPOP\n')
        # Preserve every two-child family before selecting disjoint trios.
        families = sorted(offspring.items(), key=lambda item: (-len(item[1]), item[0]))
        sibships = 0
        for (father, mother), children in families:
            members = {father, mother, *(child for child, _, _ in children)}
            if members & used:
                continue
            used.update(members)
            family = f'{father}_{mother}'
            hide_both = len(children) > 1 and sibships < 2
            sibships += len(children) > 1
            if not hide_both:
                which = len(masks) % 2
                parent = (father, mother)[which]
                fam.write(f'{family} {parent} 0 0 {which + 1} -9\n')
                selected.append(parent)
            for child, sex, _ in children:
                ped.write(f'{family} {child} {father} {mother}\n')
                fam.write(f'{family} {child} {father} {mother} {sex} -9\n')
                selected.append(child)
            number_missing = 2 if hide_both else 1
            ancestry = children[0][2]
            mask.write(f'{family}\t{father}\t{mother}\t{len(children)}\t{number_missing}\t{ancestry}\n')
            masks.append((len(children), number_missing, ancestry))
    return selected, masks, len(offspring)


def prepare(vcf, pedigree, genetic_map, out):
    out.mkdir(parents=True, exist_ok=True)
    map_bp, map_cm = np.loadtxt(genetic_map, skiprows=1, usecols=(0, 2), unpack=True)
    sites = []
    minimum_bp, minimum_maf = 750, 0.01
    records = 0
    with gzip.open(vcf, 'rb') as source:
        ids = vcf_header(source)
        selected, masks, all_families = select_families(pedigree, ids, out)
        index = {name: i for i, name in enumerate(ids)}
        rows = np.asarray([index[name] for name in selected])
        next_position = 0
        with (out / 'chr_22.bim').open('w') as bim, (out / 'chr_22.bed').open('wb') as bed:
            bed.write(b'\x6c\x1b\x01')
            for record in source:
                records += 1
                fields = record.split(b'\t', 9)
                pos = int(fields[1])
                if (pos < next_position or fields[3] not in BASES or fields[4] not in BASES
                        or fields[6] not in (b'PASS', b'.')):
                    continue
                haplotypes = read_diploid_gt(fields, len(ids), rows)
                if np.any(haplotypes > 1):
                    continue
                frequency = haplotypes.sum() / haplotypes.size
                if min(frequency, 1 - frequency) < minimum_maf:
                    continue
                ref, alt = fields[3].decode(), fields[4].decode()
                marker = f'22:{pos}:{ref}:{alt}'
                genetic = np.interp(pos, map_bp, map_cm)
                write_bed_genotypes(bed, haplotypes)
                bim.write(f'22\t{marker}\t{genetic:.9f}\t{pos}\t{alt}\t{ref}\n')
                next_position = pos + minimum_bp
                sites.append((pos, genetic))
    if not sites:
        raise ValueError('No markers passed the observed-family selection')
    np.savetxt(out / 'map.txt', sites, fmt=('%d', '%.9f'), header='pposition gposition', comments='')
    manifest = dict(source_records=records, source_samples=len(ids), nuclear_families_before_disjoint=all_families,
                    families=len(masks), offspring=Counter(m[0] for m in masks), missing=Counter(m[1] for m in masks),
                    ancestries=Counter(m[2] for m in masks), genotyped=len(selected), markers=len(sites),
                    start=sites[0][0], end=sites[-1][0], maf=minimum_maf, minimum_bp=minimum_bp,
                    source=str(vcf), pedigree=str(pedigree), genetic_map=str(genetic_map))
    (out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps(manifest))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('vcf', 'pedigree', 'map', 'out'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    prepare(args.vcf, args.pedigree, args.map, args.out)
