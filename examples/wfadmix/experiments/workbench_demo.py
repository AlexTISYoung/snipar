"""Generate a small deterministic, entirely synthetic Workbench-shaped input fixture."""

import csv
import itertools
import random
from pathlib import Path


def _table(path, header, rows):
    with open(path, "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        if header:
            writer.writerow(header.split())
        writer.writerows(rows)


def _vcf(path, genomes, sites):
    with path.open("w") as out:
        print("##fileformat=VCFv4.2", "##reference=synthetic", "##contig=<ID=1,length=100000000>",
              "##contig=<ID=2,length=100000000>",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">', sep="\n", file=out)
        print(*"#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split(), *genomes, sep="\t", file=out)
        for j, (chrom, pos) in enumerate(sites):
            gt = ("|".join(hap[j][1] for hap in pair) for pair in genomes.values())
            print(chrom, pos, f"{chrom}:{pos}:A:G", "A", "G", ".", "PASS", ".", "GT",
                  *gt, sep="\t", file=out)


def generate(directory, seed=89123):
    """Mirror sample, family and genotype inputs. Truth is held out during prep."""
    root = Path(directory)
    root.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    sites = [(chrom, i * 1_000_000) for chrom in (1, 2) for i in range(1, 101)]
    _table(root / "map.tsv", "chrom pos cm", [(c, p, p // 1_000_000 - 1) for c, p in sites])
    _table(root / "markers.tsv", "chrom pos ref alt", [(c, p, "A", "G") for c, p in sites])
    # Variable sign and magnitude separate allele identity from ancestry labels.
    frequencies = []
    for _ in sites:
        lo, hi = rng.uniform(.02, .2), rng.uniform(.8, .98)
        frequencies.append(dict(zip(rng.sample("AB", 2), (lo, hi))))

    def founder(prop):
        path = []
        for j, freq in enumerate(frequencies):
            if j % 100 == 0 or rng.random() < .055:
                state = "A" if rng.random() < prop else "B"
            path.append((state, str(int(rng.random() < freq[state]))))
        return path

    def meiosis(pair):
        result = []
        for j in range(len(sites)):
            if j % 100 == 0:
                k = rng.randrange(2)
            elif rng.random() < .01:
                k = 1 - k
            result.append(pair[k][j])
        return result

    panel = {f"ref_{source}{i:02d}": [founder(float(source == "A")) for _ in (0, 1)]
             for source in "AB" for i in range(30)}
    _vcf(root / "reference.vcf", panel, sites)
    _table(root / "reference.tsv", "", [(sample, sample[4]) for sample in panel])
    genomes, pairs, samples, origins = {}, [], [], []
    for f in range(1, 49):
        prefix = f"F{f:03d}"
        n_parents = (2, 1, 0)[(f - 1) % 3]
        n_children = 1 + int(f % 4 == 0) if n_parents else 2 + ((f // 3) % 3)
        children = [f"{prefix}_C{j + 1}" for j in range(n_children)]
        parents = [f"{prefix}_P1", f"{prefix}_P2"]
        observed = parents if n_parents == 2 else parents[f % 2:f % 2 + n_parents]
        house = rng.gauss(0, 3)
        founders = {}
        for parent in parents:
            p = rng.uniform(.2, .8)
            founders[parent] = [founder(p), founder(p)]
            if parent in observed:
                genomes[parent] = founders[parent]
                for child in children:
                    pairs.append((child, parent, .25, .0))
        for a, b in itertools.combinations(children, 2):
            pairs.append((a, b, .25, .25))
        for child in children:
            gametes = [meiosis(founders[parent]) for parent in parents]
            genomes[child] = [[], []]
            for chrom in (1, 2):
                order = rng.sample(range(2), 2)
                for h, p in enumerate(order):
                    genomes[child][h].extend(gametes[p][(chrom - 1) * 100:chrom * 100])
                if observed:
                    h = order.index(parents.index(observed[0])) + 1
                    origins.extend((chrom, pos, child, observed[0], h)
                                   for c, pos in sites if c == chrom)
        for ident in observed + children:
            prop_a = sum(s == "A" for hap in genomes[ident] for s, _ in hap) / (2 * len(sites))
            role = "unknown" if ident in children or f % 5 == 0 else (
                "mother" if ident == parents[0] else "father")
            birth = 1950 if ident in parents else 1980 + children.index(ident) * 2
            y = 165 + 10 * prop_a + house + rng.gauss(0, 1)
            samples.append((ident, birth, role, "1", f"{y:.6f}"))
    _table(root / "samples.tsv", "id birth_year role pass_qc y", samples)
    _table(root / "pairs.tsv", "i.s j.s kin ibd0", pairs)
    _table(root / "truth_origins.tsv", "chrom pos child parent1 hap", sorted(origins))
    _vcf(root / "raw.vcf", genomes, sites)
    _table(root / "truth.tsv", "chrom pos sample hap1 hap2 conf1 conf2",
           ((chrom, pos, ident, pair[0][j][0], pair[1][j][0], 1, 1)
            for j, (chrom, pos) in enumerate(sites) for ident, pair in sorted(genomes.items())))

    # A second, fully labeled view of the same synthetic families. Parent
    # identifiers remain shared within sibships even when neither was typed.
    ped, ages, outcomes = [], [], []
    for iid, birth, _, _, y in samples:
        fid, member = iid.split("_")
        father, mother = (fid + "_P2", fid + "_P1") if member.startswith("C") else ("0", "0")
        ped.append((fid, iid, father, mother))
        sex = "F" if member == "P1" or (member.startswith("C") and int(member[1:]) % 2) else "M"
        ages.append((iid, 2026 - birth, sex))
        outcomes.append((fid, iid, y))
    _table(root / "pedigree.txt", "FID IID FATHER_ID MOTHER_ID", ped)
    _table(root / "agesex.txt", "IID age sex", ages)
    _table(root / "king.kin0", "ID1 ID2 InfType",
           ((i, j, "PO" if ibd0 == 0 else "FS") for i, j, _, ibd0 in pairs))
    _table(root / "phenotype.txt", "FID IID height", outcomes)


def demo(root):
    """Create an unlabeled training panel and a switched-phase query, without changing truth."""

    generate(root)
    with (root / "reference.vcf").open() as source, (root / "train.vcf").open("w") as dest:
        for line in source:
            if line.startswith("#CHROM"):
                fields = line.split()
                labels = [f"U{j:03d}" for j in range(len(fields) - 9)]
                (root / "unrelated.txt").write_text("\n".join(labels) + "\n")
                line = "\t".join(fields[:9] + labels) + "\n"
            dest.write(line)
    original = root / "original.vcf"
    (root / "raw.vcf").rename(original)
    with original.open() as source, (root / "raw.vcf").open("w") as dest:
        for line in source:
            if line.startswith("#CHROM"):
                changed = [i for i, x in enumerate(line.split()[9:], 9) if x.endswith("_C1")]
            if not line.startswith("#"):
                fields = line.split()
                if int(fields[1]) > 50_000_000:
                    for i in changed:
                        fields[i] = fields[i][::-1]
                line = "\t".join(fields) + "\n"
            dest.write(line)


def audit_demo(out):
    """Evaluate original copy labels on known transmissions only after fitting."""
    from snipar.wfadmix.workbench import _rows
    from snipar.wfadmix.workbench_pipeline import _write

    truth = {(r["chrom"], r["pos"], r["child"]): int(r["hap"])
             for r in _rows(out / "input" / "truth_origins.tsv", "chrom pos child hap")}
    total = len(truth)
    changed = called = correct = 0
    for folder in sorted((out / "batches").iterdir()):
        for r in _rows(folder / "phase" / "orientation.tsv", "chrom pos child hap"):
            target = truth.pop((r["chrom"], r["pos"], r["child"]))
            if r["child"].endswith("_C1") and int(r["pos"]) > 50_000_000:
                target = 3 - target
                changed += 1
            if r["hap"] != "0":
                called += 1
                correct += int(r["hap"]) == target
    if truth:
        raise ValueError("Incomplete simulated validation grid")
    _write(out / "validation.json", dict(typed_child_sites=total, introduced_swapped_sites=changed,
                                         called=called, correct=correct, coverage=called / total,
                                         accuracy=correct / called if called else None))
