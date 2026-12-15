"""Controlled Tier only. Prepare CDRv9 candidates, height, IBD and pair inputs."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path

from snipar.wfadmix.workbench import _rows, _table, _finite

CDR = "wb-silky-artichoke-2408.C2025Q4R6"
PCS = [f"pc{k}" for k in range(1, 17)]
HEIGHT_SQL = f"""
WITH candidates AS (
  SELECT person_id, EXTRACT(YEAR FROM birth_datetime) AS birth_year
  FROM `{CDR}.person`
  WHERE person_id IN UNNEST(@ids)
), heights AS (
  SELECT m.person_id, m.value_as_number AS y,
         EXTRACT(YEAR FROM m.measurement_date) - p.birth_year AS age
  FROM `{CDR}.measurement` AS m
  JOIN candidates AS p USING (person_id)
  JOIN `{CDR}.concept` AS u ON m.unit_concept_id = u.concept_id
  WHERE m.measurement_concept_id = 3036277
    AND m.measurement_source_concept_id = 903133
    AND u.vocabulary_id = 'UCUM' AND u.concept_code = 'cm'
    AND m.value_as_number BETWEEN 100 AND 250
    AND EXTRACT(YEAR FROM m.measurement_date) - p.birth_year BETWEEN 21 AND 75
  QUALIFY ROW_NUMBER() OVER (
    PARTITION BY m.person_id
    ORDER BY m.measurement_date, m.measurement_datetime, m.measurement_id
  ) = 1
)
SELECT CAST(person_id AS STRING) AS id, birth_year, age, y
FROM candidates LEFT JOIN heights USING (person_id)
"""


def heights(ids, project, out):
    from google.cloud import bigquery

    client = bigquery.Client(project=project)
    selected = {}
    metadata = []
    for start in range(0, len(ids), 50000):
        params = [bigquery.ArrayQueryParameter("ids", "INT64", list(map(int, ids[start:start + 50000])))]
        job = client.query(HEIGHT_SQL, job_config=bigquery.QueryJobConfig(query_parameters=params))
        for row in job.result():
            if row.id in selected:
                raise ValueError("Repeated ID in person join")
            selected[row.id] = (row.birth_year, row.age, row.y)
        metadata.append(job.job_id)
    (out / "query.json").write_text(json.dumps(dict(cdr=CDR, sql=HEIGHT_SQL, jobs=metadata), indent=2) + "\n")
    if not any(y is not None for _, _, y in selected.values()):
        raise ValueError("No qualifying heights. Verify units, concept IDs, person join and release.")
    return selected


def cohort(kin_path, qc_path, out, project, issue8):
    out.mkdir(exist_ok=True, parents=True)
    excluded = {line.strip() for line in Path(issue8).read_text().splitlines() if line.strip()}
    excluded -= {"research_id", "sample_id", "s", "person_id", "id"}
    if not excluded or any(not s.isdigit() for s in excluded):
        raise ValueError("Expected the v9 issue 8 one-column exclusion list")
    candidates = set()
    for row in _rows(kin_path, "i.s j.s kin"):
        if _finite(row["kin"]) >= .177 and not excluded.intersection((row["i.s"], row["j.s"])):
            candidates.update((row["i.s"], row["j.s"]))
    scores, seen = {}, set()
    audit = Counter(known_issue_8_release=len(excluded))
    for row in _rows(qc_path, "s pca_features"):
        ident = row["s"]
        if ident not in candidates:
            continue
        if ident in seen:
            raise ValueError("Repeated candidate in genomic QC file")
        seen.add(ident)
        flags = [val.strip().lower() for name, val in row.items() if name.startswith("fail_")]
        if not flags or set(flags) - {"true", "false"}:
            raise ValueError("Expected non-null boolean fail_* genomic QC fields")
        if "true" in flags:
            audit["failed_residual_qc"] += 1
            continue
        values = json.loads(row["pca_features"])
        if len(values) != 16:
            raise ValueError("Expected 16 ancestry projection scores")
        scores[ident] = [_finite(v) for v in values]
    audit["missing_qc"] = len(candidates - seen)
    if not scores:
        raise ValueError("No candidate with passing genomic QC")
    participants = heights(sorted(scores), project, out)
    ids = sorted(scores.keys() & participants.keys())
    audit.update(candidates=len(candidates), eligible=len(ids),
                 absent_from_person=len(scores) - len(ids), with_height=sum(
                     participants[x][2] is not None for x in ids))
    (out / "selection.json").write_text(json.dumps(audit, indent=2) + "\n")
    (out / "candidates.txt").write_text("".join(s + "\n" for s in ids))
    _table(out / "scores.tsv", ["id", *PCS], ((s, *scores[s]) for s in ids))
    _table(out / "samples.tsv", "id birth_year role pass_qc y age".split(),
           ((s, participants[s][0], "unknown", 1, participants[s][2], participants[s][1]) for s in ids))


def relate(vcf, scores, dest, scratch):
    """Run in a Hail environment. All paths must be visible to Spark executors."""
    import hail as hl

    hl.init(tmp_dir=scratch)
    pcs = hl.import_table(scores, key="id", types={p: hl.tfloat64 for p in PCS})
    pcs = pcs.select(pc=hl.array([pcs[p] for p in PCS]))
    mt = hl.import_vcf(vcf, reference_genome="GRCh38", force_bgz=True)
    mt = mt.annotate_cols(pc=pcs[mt.s].pc)
    if mt.count_cols() != pcs.count() or mt.aggregate_cols(hl.agg.count_where(hl.is_missing(mt.pc))):
        raise ValueError("Genotype columns and candidate IDs disagree")
    mt = mt.filter_rows(mt.locus.in_autosome() & (hl.len(mt.alleles) == 2))
    mt = mt.filter_rows(hl.is_snp(mt.alleles[0], mt.alleles[1]))
    mt = hl.variant_qc(mt)
    mt = mt.filter_rows((mt.variant_qc.call_rate >= .99) &
                        (mt.variant_qc.AF[1] >= .05) & (mt.variant_qc.AF[1] <= .95))
    pruned = hl.ld_prune(mt.GT, r2=.1, bp_window_size=500000)
    mt = mt.filter_rows(hl.is_defined(pruned[mt.row_key]))
    mt = mt.checkpoint(scratch.rstrip("/") + "/pruned.mt")
    count = mt.count_rows()
    if count < 10000:
        raise ValueError("Too few dispersed common markers for this screen")
    print("PC-Relate markers", count)
    rel = hl.pc_relate(mt.GT, .01, scores_expr=mt.pc, min_kinship=.1, statistics="kin20")
    rel.flatten().export(dest)


def merge(kin_path, rel_path, out):
    """Retain weak/discordant links so connected families cannot be split silently."""
    ids = set((out / "candidates.txt").read_text().splitlines())
    estimates = []
    for path, extra in ((kin_path, ""), (rel_path, " ibd0")):
        table = {}
        for row in _rows(path, "i.s j.s kin" + extra):
            key = tuple(sorted((row["i.s"], row["j.s"])))
            if key[0] not in ids or key[1] not in ids:
                continue
            if key in table or key[0] == key[1]:
                raise ValueError("Invalid repeated or self edge")
            v = row.get("ibd0")
            table[key] = (_finite(row["kin"]), None if v in (None, "", "NA") else _finite(v))
        estimates.append(table)
    release, new = estimates
    pairs = []
    for key in sorted(release.keys() | new.keys()):
        old = release.get(key, (0., None))[0]
        fresh, ibd = new.get(key, (0., None))
        if (old >= .177) != (fresh >= .177) or max(old, fresh) >= .354:
            ibd = None
        pairs.append((*key, max(old, fresh), ibd, old, fresh))
    _table(out / "pairs.tsv", "i.s j.s kin ibd0 release_kin recomputed_kin".split(), pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="stage", required=True)
    for name, flags in (("cohort", "kin qc out project issue8"), ("relate", "vcf scores dest scratch"),
                        ("merge", "kin rel out")):
        sub = commands.add_parser(name)
        for opt in flags.split():
            sub.add_argument("--" + opt, required=True, type=Path if opt == "out" else str)
    args = parser.parse_args()
    if args.stage == "cohort":
        if os.environ.get("WORKSPACE_CDR") != CDR:
            raise ValueError(f"Check the selected Controlled Tier release. Expected WORKSPACE_CDR={CDR}")
        cohort(args.kin, args.qc, args.out, args.project, args.issue8)
    elif args.stage == "relate":
        relate(args.vcf, args.scores, args.dest, args.scratch)
    else:
        merge(args.kin, args.rel, args.out)


if __name__ == "__main__":
    main()
