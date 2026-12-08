"""Construct the chromosome 9 HapMap3 founder panel for the family benchmark."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np


SOURCES = {
    "vcf": "https://s3.amazonaws.com/1000genomes/release/20130502/ALL.chr9.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz",
    "panel": "https://s3.amazonaws.com/1000genomes/release/20130502/integrated_call_samples_v3.20130502.ALL.panel",
    "pedigree": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt",
    "map": "https://raw.githubusercontent.com/odelaneau/shapeit/c34d4db3e99a2f7e23deb727671ae260901a5886/resources/maps/b37/chr9.b37.gmap.gz",
    "hm3": "https://zenodo.org/records/10515792/files/1000G_Phase3_weights_hm3_no_MHC.tgz",
}


def eur_founders(panel, pedigree):
    with panel.open() as file:
        eur = {r["sample"]: r["pop"] for r in csv.DictReader(file, delimiter="\t") if r["super_pop"] == "EUR"}
    with pedigree.open() as file:
        header = next(file).split()
        assert header == "FamilyID SampleID FatherID MotherID Sex Population Superpopulation".split()
        # One available individual without reported parents per recorded pedigree.
        founders = {}
        for fid, iid, father, mother, _, population, ancestry in sorted(row.split() for row in file):
            if iid in eur and father == mother == "0":
                assert ancestry == "EUR" and population == eur[iid]
                founders.setdefault(fid, (iid, fid, population))
    return sorted(founders.values())


def panel_genotypes(path, donors, hapmap):
    with gzip.open(hapmap, "rt") as file:
        markers = {row["SNP"].encode(): int(row["BP"]) for row in csv.DictReader(file, delimiter="\t")}
    snps, positions, ref, alt, alleles = [], [], [], [], []
    with gzip.open(path, "rb") as vcf:
        for row in vcf:
            if row.startswith(b"#CHROM"):
                names = row.split()[9:]
                break
        donor_index = np.array([names.index(iid.encode()) for iid, _, _ in donors])
        nread = 0
        for row in vcf:
            nread += 1
            start = row.index(b"\t", 2) + 1
            snp = row[start:row.index(b"\t", start)]
            pos = markers.get(snp)
            if pos is None:
                continue
            chrom, bp, _, a0, a1, _, filt, _, fmt, calls = row.rstrip(b"\n").split(b"\t", 9)
            if (a0 not in (b"A", b"C", b"G", b"T") or a1 not in (b"A", b"C", b"G", b"T")
                    or filt != b"PASS" or fmt != b"GT" or chrom != b"9" or pos != int(bp)):
                continue
            if len(calls) != 4 * len(names) - 1:
                continue
            gt = np.frombuffer(calls, dtype=np.uint8)
            if not np.all(gt[1::4][donor_index] == ord("|")):
                continue
            pair = np.column_stack((gt[0::4][donor_index], gt[2::4][donor_index])).ravel() - ord("0")
            if pair.max() > 1 or min(pair.mean(), 1 - pair.mean()) < .05:
                continue
            if positions and pos <= positions[-1]:
                continue
            snps.append(snp.decode())
            positions.append(pos)
            ref.append(a0.decode())
            alt.append(a1.decode())
            alleles.append(pair)
    return nread, snps, positions, ref, alt, alleles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in SOURCES:
        parser.add_argument("--" + field, type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--markers", type=int, default=12_000)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    donors = eur_founders(args.panel, args.pedigree)
    records, rs, pos, ref, alt, gt = panel_genotypes(args.vcf, donors, args.hm3)
    if len(rs) < args.markers:
        raise ValueError("Too few matched common HapMap3 sites")
    # Equally spaced ranks preserve the marker density of the underlying array panel.
    keep = np.rint(np.linspace(0, len(rs) - 1, args.markers)).astype(int)
    positions = np.array(pos)[keep]
    with gzip.open(args.map, "rt") as file:
        genome_map = np.loadtxt(file, skiprows=1, usecols=(0, 2))
    assert genome_map[0, 0] <= positions[0] < positions[-1] <= genome_map[-1, 0]
    cm = np.interp(positions, genome_map[:, 0], genome_map[:, 1])
    haplotypes = np.ascontiguousarray(np.stack([gt[i] for i in keep], axis=1))
    sample, family, population = map(np.array, zip(*donors))
    assert np.all(np.diff(positions) > 0) and np.all(np.diff(cm) >= 0)
    assert haplotypes.shape == (len(donors) * 2, args.markers)
    assert len(np.unique(keep)) == args.markers and len(set(family)) == len(family)
    output = args.out / "founders.npz"
    np.savez_compressed(output, pos=positions, cm=cm, haps=haplotypes, rsid=np.array(rs)[keep],
                        ref=np.array(ref)[keep], alt=np.array(alt)[keep], sample_id=sample,
                        family_id=family, population=population)
    def sha(path):
        with path.open("rb") as file:
            return hashlib.file_digest(file, "sha256").hexdigest()
    gaps = np.diff(positions)
    largest_gap = int(np.argmax(gaps))
    meta = dict(build="GRCh37", chromosome=9, source="1000 Genomes Phase 3 v5a",
                genetic_map="SHAPEIT b37 chr9, commit c34d4db3e99a2f7e23deb727671ae260901a5886",
                sources=SOURCES, input_sha256={k: sha(getattr(args, k)) for k in SOURCES},
                panel_sha256=sha(output), vcf_records=records, eligible_common_hm3_snps=len(rs),
                maf_min=.05, markers=len(cm), min_bp=int(positions[0]), max_bp=int(positions[-1]),
                min_cm=float(cm[0]), max_cm=float(cm[-1]), median_gap_bp=float(np.median(gaps)),
                largest_gap_bp=int(gaps[largest_gap]), largest_gap_flanks_bp=positions[largest_gap:largest_gap+2].tolist(),
                sample_count=len(donors), population_counts=dict(Counter(population)),
                layout="Adjacent rows of haps are the two phased homologues of each sample_id.",
                selection="Every PASS diploid biallelic HapMap3 SNP with matching rsID and GRCh37 coordinate and founder MAF >= 0.05 was eligible. Selected evenly spaced ranks including both endpoints.",
                donors="EUR phase 3 donors without recorded parents; first IID in sorted order per expanded pedigree family ID.")
    (args.out / "founders.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
