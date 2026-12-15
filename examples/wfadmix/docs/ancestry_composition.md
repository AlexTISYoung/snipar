# Ancestry groups among participants with a genotyped first-degree relative

Run this aggregate check inside the authorized Controlled Tier Workbench. It answers what fraction of **distinct people** with at least one verified genotyped parent–offspring (PO) or full-sibling (FS) relationship falls in each All of Us ancestry group. Each person counts once, including a parent with several children or a participant appearing in both relationship types. No phenotype is needed for this denominator.

The [v9 genomic data guide, Table 9 on page 15](https://support.researchallofus.org/hc/en-us/article_attachments/52660257034132) identifies `research_id` and `ancestry_pred_other` in the short-read WGS genetic ancestry table. The latter retains the program's residual OTH category. These are participant-level statistical similarity labels. They do not measure a person's percentage of local ancestry, self-identification or membership of a community.

## Run on the verified relationship sample

The [v9 Workbench driver](workbench_pipeline.md) automatically writes `first_degree.json` and `retained_first_degree.json` after KING and family selection, before fitting the ancestry model. Both are available even when one supported source prevents a within-family contrast. If the table lacks `ancestry_pred_other`, as in the synthetic GRDR fixture, the driver records `ancestry_composition_unavailable.txt` and proceeds without substituting a different field. Invalid records in an available column still stop the run.

For an earlier run without these files, invoke the [standalone script](../scripts/ancestry_composition.py) from `examples/wfadmix` using the same mounted release and private output directory. It uses only the Python standard library. Choose new output names if the automatic reports already exist.

```bash
set -euo pipefail
umask 077
out=/workspace/private/height-admix-v9
anc="$RELEASE/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv"
python scripts/ancestry_composition.py \
  --pairs "$out/king/relationships.kin0" --ancestry "$anc" \
  --label ancestry_pred_other --out "$out/first_degree.json"
```

Use the full QC-passed relationship screen to describe the full eligible sample. If the upstream run used a pilot cap, this report covers only that pilot. The script measures the supplied relationship sample. It cannot discover untested pairs or correct ascertainment. Complete release exclusions, genotype QC, duplicate adjudication and verification of discordant relationship calls before use. A kinship threshold by itself cannot supply PO and FS classifications.

Inputs are tab-delimited, with headers, and may be gzipped. The pair file must contain `ID1 ID2 InfType` as in the KING output, or `i.s j.s king` as in the Workbench adapter. Only PO and FS edges contribute. Reversed or repeated edges count once. Self-pairs, conflicting PO and FS assignments and placeholder endpoints on confirmed edges stop the calculation. Other relationship types, including duplicate/MZ calls, are omitted. To restrict endpoints to an additional genotyped sample list, pass `--genotyped FILE` with one ID per line and no header. Both endpoints must survive any restrictions.

## Compare with retained analysis families

```bash
python scripts/ancestry_composition.py \
  --pairs "$out/king/relationships.kin0" --ancestry "$anc" \
  --families "$out/roster/families.tsv" --out "$out/retained_first_degree.json"
```

This second command restricts both endpoints to the observed `child`, `parent1` and `parent2` IDs in a WFAdmix family roster. It ignores blank or placeholder parent fields. The original verified pair file remains required. Co-membership of a family never creates a sibling edge. The retained roster is conditioned on family completeness and phenotype availability, and may change again with downstream score QC. The two outputs describe different sampling stages.

## Read the JSON privately

- `unique_people` is the size of the union of endpoints after all restrictions. Each entry of `groups` has a count and a proportion with this same denominator. Multiply by 100 to report percentages. The codes are AFR, AMR, EAS, EUR, MID, SAS and OTH. The report includes zero counts.
- `UNASSIGNED` means the person has an ancestry row with a blank or explicit missing code. `MISSING` means the person has no ancestry row. Both remain in the denominator. Check the ID mapping if many rows are missing. Duplicate ancestry rows for an included ID or unexpected group codes stop the calculation. To examine the six-class version without OTH, request `--label ancestry_pred` in a separate report.
- `unique_pairs` and `pairs` summarize the distinct unordered pairs overall and separately by PO and FS. For each set the denominator is all pairs in that set. The four mutually exclusive categories are missing or unassigned at either endpoint, otherwise including OTH, otherwise the same or different assigned groups. If a type has no pairs its proportions are null. Different labels alone cannot establish mixed ancestry, parental identity or mating preferences.
- `qc` counts duplicate pair rows, out-of-roster rows and other relationship rows when present. No participant IDs are written. The output is a new owner-only file. **Keep it private.** It contains unsuppressed counts and proportions that can reveal small groups. Follow the [All of Us dissemination policy](https://support.researchallofus.org/hc/en-us/articles/22346276580372-Data-and-Statistics-Dissemination-Policy), including direct and inferable counts of 1–20, before considering any separate release summary.

## Offline synthetic check

This small example checks the denominators and duplicate handling. It contains no All of Us observations.

```bash
d=runs/composition-demo
mkdir -p "$d"
printf 'ID1\tID2\tInfType\n101\t102\tPO\n101\t103\tPO\n102\t103\tFS\n103\t102\tFS\n104\t105\tPO\n' > "$d/relationships.kin0"
printf 'research_id\tancestry_pred_other\n101\tafr\n102\tafr\n103\teur\n104\toth\n' > "$d/ancestry_preds.tsv"
python scripts/ancestry_composition.py --pairs "$d/relationships.kin0" \
  --ancestry "$d/ancestry_preds.tsv" --out "$d/first_degree.json"
```

There are five people and four distinct pairs. Two people have label AFR (40%), one EUR (20%), one OTH (20%) and one has no ancestry record (20%). Two of the four pairs have different assigned groups. The second listing of the same sibling pair changes neither denominator.
