"""Generate and score the small linked families in the SNIPar simulation exercise."""
import argparse
import csv
import gzip
from itertools import combinations, product
from pathlib import Path

import h5py
import numpy as np
from snipar.read import read_imputed_matrix


SIBLINGS = ("a", "b", "c", "d")


def transmission(cm, rate, rng):
    """Draw the initial homolog and switch it at Poisson events along the map."""
    events = np.sort(rng.uniform(0, cm[-1], rng.poisson(rate * cm[-1])))
    return (rng.integers(2) + np.searchsorted(events, cm)) % 2


def prepare(n_siblings):
    siblings = SIBLINGS[:n_siblings]
    rng = np.random.default_rng(20261202)
    families = [f"F{i:02}" for i in range(24)]
    cm = np.linspace(0, 80, 800)
    pos = 100_000 + np.arange(len(cm)) * 100_000
    variants = np.array([f"m{i}" for i in range(len(pos))])
    frequency = rng.uniform(0.2, 0.5, len(pos))
    samples, observed, sharing, mothers = [], [], [], []
    with Path("pedigree.txt").open("w") as pedigree:
        print("FID IID FATHER_ID MOTHER_ID", file=pedigree)
        for fid in families:
            # Each parent has two homologs. The mother is withheld from the VCF.
            parents = (rng.random((2, 2, len(cm))) < frequency).astype(int)
            mothers.append(parents[1].sum(axis=0))
            genotypes = [parents[0]]
            tracks = []
            print(fid, fid + "_dad", 0, 0, file=pedigree)
            for child in siblings:
                copies = np.stack([transmission(cm, 0.01, rng) for _ in range(2)])
                tracks.append(copies)
                genotypes.append(parents[np.arange(2)[:, None], copies, np.arange(len(cm))])
                print(fid, fid + "_" + child, fid + "_dad", fid + "_mum", file=pedigree)
            sharing.append([(tracks[i] == tracks[j]).sum(axis=0)
                            for i, j in combinations(range(n_siblings), 2)])
            for person, alleles in zip(("dad", *siblings), genotypes):
                swap = transmission(cm, 0.02, rng).astype(bool)
                observed.append(np.where(swap, alleles[::-1], alleles))
                samples.append(fid + "_" + person)
    np.savetxt("map.txt", np.column_stack((pos, cm)), fmt=["%d", "%.8f"],
               header="pposition gposition", comments="")
    np.savez_compressed("truth.npz", families=families, siblings=siblings, pos=pos, variants=variants,
                        sharing=sharing, mothers=mothers)
    genotypes = np.stack(observed)
    codes = 2 * genotypes[:, 0] + genotypes[:, 1]
    phased = ["0|0", "0|1", "1|0", "1|1"]
    write_vcf("families.vcf.gz", phased, codes, samples, pos, variants)
    # Fathers from distinct families provide a panel of unrelated founders for simulate.py.
    family_size = n_siblings + 1
    write_vcf("founders.vcf.gz", phased, codes[::family_size], samples[::family_size], pos, variants)
    write_vcf("dosage.vcf.gz", ["0/0", "0/1", "0/1", "1/1"], codes, samples, pos, variants)


def write_vcf(filename, genotypes, codes, samples, pos, variants):
    calls = np.array(genotypes)
    with gzip.open(filename, "wt") as vcf:
        print("##fileformat=VCFv4.2", "##contig=<ID=1,length=80000000>",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', sep="\n", file=vcf)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
              "FORMAT", *samples, sep="\t", file=vcf)
        for i, bp in enumerate(pos):
            print(1, bp, variants[i], "A", "G", ".", "PASS", ".", "GT",
                  *calls[codes[:, i]], sep="\t", file=vcf)


def read_results(stem, truth, pairs):
    families, pos = truth["families"], truth["pos"]
    with h5py.File(f"{stem}.ibd.posterior.hdf5") as posterior:
        np.testing.assert_array_equal(posterior["positions"][:], pos)
    # Decode reported hard segments on the known marker grid, including both ends.
    calls = np.full(truth["sharing"].shape, -1, dtype=int)
    lookup = {tuple(sorted((fid + "_" + a, fid + "_" + b))): (i, j)
              for i, fid in enumerate(families) for j, (a, b) in enumerate(pairs)}
    with gzip.open(f"{stem}.ibd.segments.gz", "rt") as segments:
        for row in csv.DictReader(segments, delimiter="\t"):
            i, j = lookup[tuple(sorted((row["ID1"], row["ID2"])))]
            start = pos.searchsorted(int(row["start_coordinate"]))
            stop = pos.searchsorted(int(row["stop_coordinate"]), side="right")
            calls[i, j, start:stop] = int(row["IBDType"])
    if (calls < 0).any():
        raise ValueError("Missing segment coverage on the exercise marker grid")
    with h5py.File(f"{stem}.hdf5") as imputed:
        fids = imputed["families"].asstr()[:].tolist()
        columns = imputed["bim_columns"].asstr()[:].tolist()
        markers = imputed["bim_values"].asstr()[:]
        np.testing.assert_array_equal(markers[:, columns.index("id")], truth["variants"])
        if "allele_ids" in columns:
            allele_pairs = markers[:, columns.index("allele_ids")]
        else:
            allele_pairs = [f"{a},{b}" for a, b in markers[:, [columns.index("allele1"), columns.index("allele2")]]]
        if not np.all(np.asarray(allele_pairs) == "A,G"):
            raise ValueError("Expected REF A and ALT G throughout the exercise")
        # SNIPar counts the first allele (A here); the truth counts ALT copies.
        rows = [fids.index(fid) for fid in families]
        dosage = 2.0 - read_imputed_matrix(imputed["imputed_par_gts"], rows, dtype=float)
    return calls, dosage


def within_marker_ss(dosage):
    return np.nansum((dosage - np.nanmean(dosage, axis=0)) ** 2)


def score(stems):
    with np.load("truth.npz") as truth:
        siblings = truth["siblings"]
        pairs = tuple(combinations(siblings, 2))
        # Enumerate the family sharing patterns possible for this many children.
        homologs = tuple(product((0, 1), repeat=2))
        possible = {tuple(sum(x == y for x, y in zip(a, b)) for a, b in combinations(family, 2))
                    for family in product(homologs, repeat=len(siblings))}
        results = [read_results(stem, truth, pairs) for stem in stems]
        common = np.logical_and.reduce([np.isfinite(dosage) for _, dosage in results])
        mothers = np.where(common, truth["mothers"], np.nan)
        print("Fit\tIBD accuracy\tImpossible family-markers\tShared dosages\tMaternal RMSE\tVariance recovered")
        for stem, (calls, dosage) in zip(stems, results):
            patterns = calls.transpose(0, 2, 1).reshape(-1, len(pairs))
            impossible = sum(tuple(pattern) not in possible for pattern in patterns)
            accuracy = np.mean(calls == truth["sharing"])
            dosage = np.where(common, dosage, np.nan)
            rmse = np.sqrt(np.nanmean((dosage - mothers) ** 2))
            recovery = within_marker_ss(dosage) / within_marker_ss(mothers)
            print(f"{stem}\t{accuracy:.2%}\t{impossible}/{len(patterns)}\t{common.sum()}\t"
                  f"{rmse:.3f}\t{recovery:.2%}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    setup = actions.add_parser("prepare", help="Write teaching inputs and retained truth in the current directory")
    setup.add_argument("--siblings", type=int, choices=(3, 4), default=3)
    actions.add_parser("score", help="Compare the specified output stems with truth").add_argument("stems", nargs="+")
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.siblings)
    else:
        score(args.stems)
