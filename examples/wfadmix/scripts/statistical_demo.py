"""Optional software integrity check on the synthetic 48-family phasing fixture."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import subprocess

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from snipar.wfadmix.estimate import fit_file, read_text
from snipar.wfadmix.learn import fit, project
from snipar.wfadmix.origin import score
from snipar.wfadmix.phase import phase
from snipar.wfadmix.workbench import prepare
from experiments.workbench_demo import generate


def _rows(path):
    with read_text(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def genotype_records(path):
    with read_text(path) as f:
        for line in f:
            if line.startswith("##"):
                continue
            fields = line.rstrip().split("\t")
            if line.startswith("#CHROM"):
                names = fields[9:]
                continue
            gt = fields[8].split(":").index("GT")
            yield (fields[0],fields[1],fields[3],fields[4]), {
                i: v.split(":")[gt] for i, v in zip(names, fields[9:])}


def run(root, jar, java):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    raw, prep = root/"inputs", root/"prepared"
    generate(raw)
    with (raw/"raw.vcf").open() as src, (root/"unphased.vcf").open("w") as dest:
        for line in src:
            if line.startswith("#"):
                dest.write(line.replace("Phased genotype", "Unphased genotype"))
            else:
                fields = line.rstrip().split("\t")
                print(*fields[:9], *("/".join(sorted(g.split("|"))) for g in fields[9:]),
                      sep="\t", file=dest)
    with (root/"plink.map").open("w") as f:
        for row in _rows(raw/"map.tsv"):
            print(row["chrom"], ".", row["cm"], row["pos"], file=f)
    with (root/"beagle.log.txt").open("w") as f:
        subprocess.run([java, "-Xmx1g", "-jar", str(jar), f"gt={root}/unphased.vcf",
                        f"map={root}/plink.map", f"out={root}/beagle", "nthreads=1", "seed=5931"],
                       stdout=f, stderr=subprocess.STDOUT, check=True)
    prepare(raw, prep, vcf=root/"beagle.vcf.gz", allow_dot=True)
    fam, vcf, gmap = prep/"families.tsv", prep/"phased.vcf", prep/"map.tsv"
    phased = root/"phase"
    audit = phase(fam, vcf, gmap, phased)
    # Recode all training IDs. No population codes enter fitting or model choice.
    train = root/"train.vcf"
    with (raw/"reference.vcf").open() as src, train.open("w") as dest:
        for line in src:
            if line.startswith("#CHROM"):
                parts = line.rstrip().split("\t")
                anon = [f"U{i:04d}" for i in range(len(parts)-9)]
                (root/"unrelated.txt").write_text("\n".join(anon)+"\n")
                line = "\t".join(parts[:9] + anon)+"\n"
            dest.write(line)
    model = root/"model"
    learned = fit(train, gmap, root/"unrelated.txt", [1, 2, 3, 4], model)
    if learned["k"] != 2:
        raise ValueError("The two-source example did not identify K=2. See model diagnostics.")
    for route, genotypes in [("statistical", vcf), ("oriented", phased/"phased.vcf")]:
        dst = root/route
        dst.mkdir()
        calls = dst/"calls.tsv.gz"
        project(model/"model.npz", genotypes, gmap, calls)
        score(fam, genotypes, calls, gmap, learned["sources"], dst,
              phase_dir=phased if route == "oriented" else None)
        fitted = fit_file(dst/"scores.tsv", ["C1"], "C2")
        (dst/"estimate.json").write_text(json.dumps(fitted, indent=2, allow_nan=False)+"\n")

    # Only now unblind simulation truth to align axes and check phase.
    ref = np.array([[int(g[0])+int(g[2]) for g in calls.values()]
                    for _,calls in genotype_records(train)])
    with np.load(model/"model.npz") as m:
        frequency = m["freq"]
    corr = np.corrcoef(ref[:, :30].mean(1)-ref[:, 30:].mean(1),
                       frequency[:, 0]-frequency[:, 1])[0,1]
    sign = 1 if corr > 0 else -1
    truth = dict(genotype_records(raw/"raw.vcf"))
    statistical = dict(genotype_records(vcf))
    if truth.keys() != statistical.keys():
        raise ValueError("Different marker set")
    checks = 0
    for marker, block in truth.items():
        for i, genotype in block.items():
            if sorted(genotype) != sorted(statistical[marker][i]):
                raise ValueError("Dosage changed")
            checks += 1
    def lookup(path):
        return {(r["chrom"], r["pos"], r["child"]): int(r["hap"]) for r in _rows(path)}
    true_origins = lookup(raw/"truth_origins.tsv")
    inferred = lookup(phased/"orientation.tsv")
    total = called = correct = 0
    for m, block in truth.items():
        for i, g in block.items():
            key = (*m[:2], i)
            if key in true_origins and g[0] != g[2]:
                total += 1
                hap = inferred[key]
                if hap:
                    called += 1
                    correct += int(g[2*(true_origins[key]-1)] == statistical[m][i][2*(hap-1)])
    report = dict(beagle_sha256=hashlib.sha256(Path(jar).read_bytes()).hexdigest(),
                  units="cm per 1.0 (100%) substitution of A for B",
                  k=learned["k"], positive_source="C1" if sign==1 else "C2",
                  dosage_checks=checks, phase=audit["counts"], heterozygotes=total,
                  called=called, correct=correct, accuracy=correct/called,
                  heldout={key: v["heldout_log_likelihood_per_allele"]
                           for key,v in learned["candidates"].items()})
    for route in ("statistical", "oriented"):
        fitted = json.loads((root/route/"estimate.json").read_text())
        report[route] = {key: dict(estimate=v["beta"][0]*sign, se=v["se"][0],
                                   lower=v["lower" if sign == 1 else "upper"][0]*sign,
                                   upper=v["upper" if sign == 1 else "lower"][0]*sign,
                                   children=v["children"], families=v["families"])
                         if v["status"]=="ok" else v for key,v in fitted["models"].items()}
    (root/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--beagle", type=Path, required=True)
    ap.add_argument("--java", default="java")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    run(args.out, args.beagle, args.java)
