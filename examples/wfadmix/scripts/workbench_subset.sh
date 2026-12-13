#!/usr/bin/env bash
# Run within the Controlled Tier. Shards must be indexed and accessible to HTSlib.
# Inputs: chromosome<TAB>path table (no header), IDs, reviewed chr/POS targets,
# GRCh38 FASTA with index, new destination ending in .vcf.gz
set -euo pipefail
if [[ $# != 5 || "$5" != *.vcf.gz || -e "$5" || -e "$5.tbi" ]]; then
    echo "Usage: bash scripts/workbench_subset.sh shards.tsv ids.txt regions.tsv reference.fa NEW.vcf.gz" >&2
    exit 2
fi
shards=$1 ids=$2 targets=$3 fasta=$4 dest=$5
work=$(mktemp -d "$(dirname "$dest")/subset.XXXXXXXX")
last=0
while IFS=$'\t' read -r chr path; do
    [[ "$chr" =~ ^([1-9]|1[0-9]|2[0-2])$ && "$chr" -gt "$last" && -n "$path" ]] || exit 2
    last=$chr
    awk -F '\t' -v c="chr$chr" '$1 == c {print $1 "\t" $2 "\t" $2}' "$targets" > "$work/$chr.tsv"
    test -s "$work/$chr.tsv"
    bcftools view -m2 -M2 -v snps -f 'PASS,.' -R "$work/$chr.tsv" -S "$ids" -Ou "$path" |
        bcftools norm -c e -f "$fasta" -Oz -o "$work/$chr.vcf.gz"
    bcftools index -t "$work/$chr.vcf.gz"
    printf '%s\n' "$work/$chr.vcf.gz" >> "$work/files.txt"
done < "$shards"
bcftools concat -f "$work/files.txt" -Oz -o "$work/joined.vcf.gz"
bcftools index -t "$work/joined.vcf.gz"
mv "$work/joined.vcf.gz" "$dest"
mv "$work/joined.vcf.gz.tbi" "$dest.tbi"
# Delete only the temporary files that this script created in its new directory.
while IFS= read -r path; do
    unlink "$path.tbi"
    unlink "$path"
    unlink "${path%.vcf.gz}.tsv"
done < "$work/files.txt"
unlink "$work/files.txt"
rmdir "$work"
