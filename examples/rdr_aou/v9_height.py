#!/usr/bin/env python3
"""Prepare controlled-workspace inputs for adult height from released CDR v9 resources."""
import argparse
import csv
import io
import hashlib
import itertools
import json
import math
import os
import re
import subprocess
import zipfile
from collections import defaultdict
from pathlib import Path

CDR = "wb-silky-artichoke-2408.C2025Q4R6"
AUX = Path("wgs/short_read/snpindel/aux")
MAP_URL = "https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip"


def rows(path, required):
    with path.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not set(required).issubset(reader.fieldnames or ()):
            raise ValueError(f"{path}: required columns {required}; found {reader.fieldnames}")
        yield from reader


def known_issue_ids(path):
    with path.open() as f:
        ids = {line.strip() for line in f if line.strip()}
    ids -= {"research_id", "sample_id", "s", "person_id", "id"}
    if any(not s.isdigit() for s in ids):
        raise ValueError(f"{path}: expected one numeric research ID per line")
    return ids


def omop_rows(args, candidates):
    if args.omop_rows:
        yield from rows(args.omop_rows, ["id","sex","common_age","measurement_age","height_cm"])
        return
    from google.cloud import bigquery
    client = bigquery.Client(project=args.billing_project)
    sql = Path(__file__).with_name("height_v9.sql").read_text().replace("__CDR__", CDR)
    config = None
    if args.pilot_max_people is not None:
        # Bound the result to selected genotype candidates while retaining people
        # without a height measurement for parentage and relationship inference.
        config = bigquery.QueryJobConfig(query_parameters=[
            bigquery.ArrayQueryParameter("pilot_ids", "INT64", [int(k) for k in sorted(candidates)])
        ])
        clause = "WHERE p.person_id IN UNNEST(@pilot_ids)"
    else:
        clause = ""
    sql = sql.replace("/* OPTIONAL_PILOT_ROSTER */", clause)
    yield from client.query(sql, job_config=config).result(page_size=10000)


def write_rows(path, header, data):
    with path.open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        if header:
            writer.writerow(header)
        writer.writerows(data)


def chrom_num(contig):
    number = contig.removeprefix("chr")
    return int(number) if number.isdigit() and 1 <= int(number) <= 22 else None


def cmd_text(args):
    return subprocess.check_output([str(v) for v in args], text=True)


def locate_vcfs(aux, bcf, chromosomes):
    # Use the index rather than guessing filenames or parsing interval suffixes.
    found = defaultdict(list)
    for path in sorted((aux/"phasing").rglob("*")):
        if not path.name.endswith((".vcf.gz",".vcf.bgz",".bcf")):
            continue
        records = cmd_text([bcf,"index","-s",path]).splitlines()
        contigs = [r.split("\t")[0] for r in records if r.split("\t")[-1] != "0"]
        if len(contigs) == 1 and chrom_num(contigs[0]) in chromosomes:
            found[chrom_num(contigs[0])].append((contigs[0], path))
        elif any(chrom_num(c) in chromosomes for c in contigs):
            raise ValueError(f"{path}: expected a single indexed chromosome per phased shard")
    absent = set(chromosomes)-found.keys()
    if absent:
        raise ValueError(f"No indexed phased VCF for autosomes {sorted(absent)} under {aux/'phasing'}")
    for n, files in found.items():
        if len({c for c,_ in files}) != 1:
            raise ValueError(f"Inconsistent VCF contig names on chromosome {n}")
    return found


def select_pilot(candidates, kinship, limit, seed):
    """Sample intact dependency components, before consulting any clinical outcomes."""
    from king_batches import components
    if limit < 2:
        raise ValueError("The pilot needs room for at least two genotyped relatives")
    by_id, _, _ = components(candidates, kinship, .10, collect_edges=False)
    groups = [people for people in by_id.values() if len(people) >= 2]
    def sort_key(people):
        return hashlib.sha256(f"{seed}\0{people[0]}".encode()).digest()
    ordered = sorted(groups, key=sort_key)
    selected = set()
    count = 0
    for people in ordered:
        if len(selected) + len(people) <= limit:
            selected.update(people)
            count += 1
    if not selected:
        raise ValueError("No complete dependency component fits the pilot size")
    return selected, dict(max_people=limit, seed=seed, block_kin=.10,
                          candidate_components=len(groups), selected_components=count,
                          selected_people=len(selected),
                          isolated_candidates=len(by_id)-len(groups),
                          oversized_components=sum(len(g)>limit for g in groups),
                          largest_component=max(map(len, groups)))


def eligible_cohort(args, aux, vcfs, dest):
    flagged = {r["s"] for r in rows(aux/"qc/flagged_samples.tsv", ["s"])}
    issue = known_issue_ids(args.release/"known_issues/v9_known_issue_8_wgs.txt")
    excluded = flagged | issue
    kinship = aux/"relatedness/samples_relatedness.tsv"
    candidates = set()
    for r in rows(kinship, ["i.s","j.s","kin"]):
        if float(r["kin"]) >= args.min_kin and not {r["i.s"],r["j.s"]} & excluded:
            candidates.update([r["i.s"], r["j.s"]])
    if not candidates:
        raise ValueError("No QC-passed endpoints of prospective family edges")
    first_path = vcfs[min(vcfs)][0][1]
    first_samples = set(cmd_text([args.bcftools,"query","-l",first_path]).splitlines())
    missing_vcf = candidates-first_samples
    candidates &= first_samples
    n_with_vcf = len(candidates)
    pilot = None
    if args.pilot_max_people is not None:
        candidates, pilot = select_pilot(candidates, kinship, args.pilot_max_people, args.pilot_seed)
    # WGS phasing normally has the same samples in every shard. A changed sample
    # set in a subsequent shard is reported by the downstream strict bcftools -S.
    pcs = {}
    for r in rows(aux/"ancestry/ancestry_preds.tsv", ["research_id","pca_features"]):
        k = r["research_id"]
        if k in candidates:
            if k in pcs:
                raise ValueError("Duplicate ancestry row")
            values = json.loads(r["pca_features"])
            if len(values)>=args.pcs and all(v is not None and math.isfinite(float(v)) for v in values[:args.pcs]):
                pcs[k] = values[:args.pcs]
    # FS status is available from KING even if the potential proxy has no age
    # or listed parental sex. Keep its agesex row for snipar's inner join.
    agesex = {k:(k,k,"U","NA") for k in candidates}
    phen = []
    known_age_sex = 0
    seen = set()
    for r in omop_rows(args, candidates):
        k = str(r["id"])
        if k not in candidates:
            continue
        if k in seen:
            raise ValueError("Duplicate OMOP person")
        seen.add(k)
        sex = r["sex"] if r["sex"] in ("M","F") else "U"
        raw_age = r["common_age"]
        age = float(raw_age) if raw_age not in (None,"") else math.nan
        age_known = math.isfinite(age) and 0 <= age <= 120
        agesex[k] = (k,k,sex,age if age_known else "NA")
        if not age_known or sex=="U":
            continue
        known_age_sex += 1
        if k in pcs and r["height_cm"] not in (None,"") and r["measurement_age"] not in (None,""):
            h, age_at_h = float(r["height_cm"]), float(r["measurement_age"])
            if 100<=h<=250 and math.isfinite(age_at_h):
                phen.append((k,h,age_at_h,int(r["sex"]=="M"),*pcs[k]))
    if not phen:
        raise ValueError("No eligible adult height observations with complete covariates; inspect OMOP mapping and units")
    write_rows(dest/"candidates.txt", None, [(k,) for k in sorted(candidates)])
    write_rows(dest/"agesex.tsv", ["FID","IID","sex","age"], sorted(agesex.values()))
    write_rows(dest/"phenotypes.tsv", ["id","y","age","male",*[f"pc{i+1}" for i in range(args.pcs)]], sorted(phen))
    write_rows(dest/"excluded.txt", None, [(k,) for k in sorted(excluded)])
    return {"flagged_release":len(flagged),"known_issue_8_release":len(issue),
            "eligible_edge_endpoints_absent_first_vcf":len(missing_vcf),"with_first_vcf":n_with_vcf,"analysis_candidates":len(candidates),"pilot":pilot,
            "candidates_with_age_sex":known_age_sex,"phenotypes":len(phen),"kinship":str(kinship)}


def scaffold_from_bim(bims, vcfs, dest):
    sites = defaultdict(set)
    for path in bims:
        with path.open() as f:
            for ln in f:
                chrom, _, _, bp, a, b = ln.split()
                n = chrom_num(chrom)
                if n in vcfs and a.upper() in {"A","C","G","T"} and b.upper() in {"A","C","G","T"} and a!=b:
                    sites[n].add(int(bp))
    for n in vcfs:
        if not sites[n]:
            raise ValueError(f"No array scaffold on chromosome {n} in {bims}")
        write_rows(dest/f"chr{n}.scaffold.tsv", None, [(vcfs[n][0][0],bp) for bp in sorted(sites[n])])


def prepare_maps(archive, vcfs, dest):
    if archive is None:
        from snipar.map_panel import export_reference, warn_default
        warn_default()
        for n,files in vcfs.items():
            export_reference(files[0][0],dest/f"chr{n}.map",warn=False)
        return
    found = set()
    with zipfile.ZipFile(archive) as z:
        # Browning's public archive includes identical numeric and chr-prefixed
        # maps in separate directories. Use the numeric copy, then match the VCF.
        members = z.namelist()
        if any(m.startswith("no_chr_in_chrom_field/") for m in members):
            members = [m for m in members if m.startswith("no_chr_in_chrom_field/")]
        for member in members:
            if not member.endswith(".map") or member.startswith("__MACOSX/"):
                continue
            with z.open(member) as raw:
                source = io.TextIOWrapper(raw)
                first = next(source, "").split()
                if not first or chrom_num(first[0]) not in vcfs:
                    continue
                n = chrom_num(first[0])
                if n in found:
                    raise ValueError(f"Duplicate GRCh38 map for chromosome {n}")
                found.add(n)
                contig = vcfs[n][0][0]
                with (dest/f"chr{n}.map").open("w") as out:
                    last_bp, last_cm, nsites = 0, -math.inf, 0
                    for parts in itertools.chain([first], (line.split() for line in source)):
                        if not parts:
                            continue
                        if len(parts)!=4 or chrom_num(parts[0])!=n:
                            raise ValueError(f"Invalid PLINK map in {member}")
                        bp,cm = int(parts[3]),float(parts[2])
                        if bp==last_bp and cm==last_cm:
                            continue
                        if bp<=last_bp or cm<last_cm or not math.isfinite(cm):
                            raise ValueError(f"Unordered GRCh38 map in {member}")
                        out.write(f"{contig}\t{parts[1]}\t{parts[2]}\t{bp}\n")
                        last_bp,last_cm,nsites = bp,cm,nsites+1
                if nsites<2:
                    raise ValueError(f"Insufficient map coverage for chromosome {n}")
    if vcfs.keys()-found:
        raise ValueError(f"GRCh38 map missing chromosomes {vcfs.keys()-found}")


def combine_shards(files, n, args, dest):
    # An AoU release may split a chromosome into several non-overlapping site
    # ranges. Reduce each shard to the analysis candidates/panel before writing.
    if len(files)==1:
        return files[0][1]
    bcf = args.bcftools
    products = []
    for i, (_, path) in enumerate(files):
        subset = dest/f"part_{n}_{i}.vcf.gz"
        subprocess.run([bcf,"view","-T",dest/f"chr{n}.scaffold.tsv","-S",dest/"candidates.txt",
                        "-m2","-M2","-v","snps","-Oz","-o",subset,path],check=True)
        # Position queries stream the smaller variant panel, never the original WGS file.
        positions = [int(x) for x in cmd_text([bcf,"query","-f","%POS\n",subset]).splitlines()]
        if positions:
            products.append((positions[0],positions[-1],subset))
        else:
            subset.unlink()
    products.sort()
    if not products or any(x[1]>=y[0] for x,y in zip(products,products[1:])):
        raise ValueError(f"Empty or overlapping chr{n} coordinate shards; verify the phasing release layout")
    merged = dest/f"chr{n}.panel.vcf.gz"
    subprocess.run([bcf,"concat","-Oz","-o",merged,*[p for _,_,p in products]],check=True)
    subprocess.run([bcf,"index","-t",merged],check=True)
    for _,_,p in products:
        p.unlink()
    return merged


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--release",required=True,type=Path,help="Mounted CDR v9 directory containing wgs/, known_issues/, microarray/")
    p.add_argument("--out",required=True,type=Path,help="New, workspace-local output directory")
    p.add_argument("--map-zip",type=Path,help=f"Use a GRCh38 PLINK archive instead of bundled deCODE, e.g. {MAP_URL}")
    p.add_argument("--bim",action="append",type=Path,help="Override GRCh38 array BIM paths, repeat if needed")
    p.add_argument("--pcs",type=int,default=10)
    p.add_argument("--min-kin",type=float,default=.15,help="Initial candidate screen; KING verifies the relationships")
    p.add_argument("--billing-project",default=os.environ.get("GOOGLE_PROJECT") or os.environ.get("GOOGLE_CLOUD_PROJECT"))
    p.add_argument("--omop-rows",type=Path,help="Use saved workspace-local TSV with height_v9.sql result, also supports synthetic tests")
    p.add_argument("--chromosomes",type=int,nargs="+",default=list(range(1,23)),choices=range(1,23))
    p.add_argument("--bcftools",default=os.environ.get("BCFTOOLS","bcftools"))
    p.add_argument("--pilot-max-people", type=int, help="Maximum QC-passed candidates in intact kinship components")
    p.add_argument("--pilot-seed", type=int, default=20261203)
    args=p.parse_args()
    if args.pcs<1 or not 0<args.min_kin<.5:
        p.error("require at least one PC and 0 < min_kin < 0.5")
    if not args.billing_project and not args.omop_rows:
        p.error("supply a billing project or set GOOGLE_PROJECT")
    args.release = args.release.resolve()
    aux = args.release/AUX
    dest = args.out.resolve()
    dest.mkdir(parents=True,exist_ok=False)
    vcfs=locate_vcfs(aux,args.bcftools,set(args.chromosomes))
    report=eligible_cohort(args,aux,vcfs,dest)
    bims=args.bim or sorted((args.release/"microarray/plink").rglob("*.bim"))
    if not bims:
        raise ValueError("Cannot locate released array BIM in microarray/plink; supply --bim")
    scaffold_from_bim(bims,vcfs,dest)
    prepare_maps(args.map_zip,vcfs,dest)
    manifest=[]
    for n,files in sorted(vcfs.items()):
        path=combine_shards(files,n,args,dest)
        manifest.append((files[0][0],path,dest/f"chr{n}.map",dest/f"chr{n}.scaffold.tsv"))
    write_rows(dest/"manifest.tsv",["chrom","vcf","map","scaffold"],manifest)
    report.update({"dataset":CDR,"min_kin":args.min_kin,"pcs":args.pcs,"common_age_date":"2025-01-01",
                   "vcf_shards":{str(n):len(p) for n,p in vcfs.items()},"array_bims":[str(p) for p in bims]})
    (dest/"audit.json").write_text(json.dumps(report,indent=2)+"\n")
    print(f"Prepared {len(manifest)} chromosome(s). Inputs and participant counts are workspace-local.")


if __name__=="__main__":
    main()
