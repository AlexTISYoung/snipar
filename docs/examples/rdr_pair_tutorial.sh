#!/usr/bin/env bash
# Run in a fresh, extracted family_ld_example directory.
set -euo pipefail
umask 077
mkdir grdr

# PREPARE
python - <<'PY'
from pathlib import Path
import csv
import numpy as np
ped = {iid:(fam,father,mother) for fam,iid,father,mother in
       [r.split() for r in Path("pedigree.txt").read_text().splitlines()[1:]]}
for study in ("cohort_a", "cohort_b"):
    site = Path("grdr")/study
    site.mkdir()
    def read(i):
        return {iid:float(value) for _,iid,value in
                [r.split() for r in (Path(study)/f"pheno{i}.txt").read_text().splitlines()[1:]]}
    a, b = read(1), read(2)
    assert a.keys() == b.keys() and len(a) == 720
    with open("chr20.vcf") as inp, (site/"calls.vcf").open("w") as out:
        for line in inp:
            if line.startswith("##"):
                out.write(line)
                continue
            row = line.rstrip("\n").split("\t")
            if row[0] == "#CHROM":
                keep = [i for i in range(9,len(row)) if row[i] in a]
                assert len(keep) == len(a)
            out.write("\t".join(row[:9]+[row[i] for i in keep])+"\n")
    def tsv(name, columns, rows):
        with (site/name).open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(columns.split())
            writer.writerows(rows)
    tsv("genotyped.tsv", "id", ((i,) for i in a))
    tsv("pedigree.tsv", "family_id child_id mother_id father_id block_id",
        ((ped[i][0], i, ped[i][2], ped[i][1], ped[i][0]) for i in a))
    tsv("traits.tsv", "id first second", ((i, a[i], b[i]) for i in a))
    (site/"scales.txt").write_text(" ".join(str(np.var(list(q.values()))) for q in (a,b))+"\n")
PY
# END PREPARE

for study in cohort_a cohort_b; do
  (
    cd "grdr/$study"
    # LOCAL
    # The teaching sample contains 720 measured offspring. Use 5,000 in a cohort screen.
    snipar-rdr screen --pedigree pedigree.tsv --genotyped genotyped.tsv \
      --phenotypes traits.tsv --traits first second --min-n 500 --out selected
    snipar-rdr plan --pedigree pedigree.tsv --genotyped genotyped.tsv \
      --phenotypes traits.tsv --traits first second --trait-pairs --out counts.json
    snipar-rdr snp-grm --pedigree pedigree.tsv --vcf calls.vcf \
      --min-maf 0 --min-call-rate 1 --out matrices
    snipar-rdr snp-rg --matrices matrices --phenotypes traits.tsv \
      --pairs selected/pairs.tsv --trace-probes 0 --out fit
    # END LOCAL
    # FAMILY_LD
    read -r v1 v2 < scales.txt
    family_ld.py score --vcf calls.vcf --pedigree ../../pedigree.txt \
      --exact --out family.npz
    family_ld.py rg --cache family.npz --blocks 36 \
      --trait1 "../../$study/trait1_20.sumstats.hdf5" \
      --trait2 "../../$study/trait2_20.sumstats.gz" \
      --phenotype-variances "$v1" "$v2" --out ld.json
    # END FAMILY_LD
  )
done
# META
cd grdr
printf 'cohort\tresults\nA\tcohort_a/fit\nB\tcohort_b/fit\n' > sites.tsv
snipar-rdr snp-rg-meta --sites sites.tsv --out combined
# END META

# REPORT
python - <<'PY'
import csv, json
from pathlib import Path
def result(path):
    with open(path) as f:
        return next(csv.DictReader(f, delimiter="\t"))
for site in ("cohort_a","cohort_b"):
    r = result(Path(site)/"fit/correlations.tsv")
    ld = json.loads((Path(site)/"ld.json").read_text())
    assert int(r["n"]) == 720 and int(r["sibling_pairs"]) == 360
    print(site, "GRDR c12, SE, rg, SE, status", *(r[k] for k in
         ("c12","se_c12","rg","se_rg","status")))
    print(site, "Family LD, test SNPs", ld["n_test"], "rg", ld["metrics"]["rg"])
s = result("combined/pooled.tsv")
print("Combined GRDR", *(s[k] for k in ("n","c12","se_c12","rg","se_rg","status")))
PY
# END REPORT
