"""Compare the completed synthetic Workbench run to its held-out generation truth."""
import argparse
import csv
import gzip
import json
from pathlib import Path
from collections import Counter, defaultdict
import sqlite3
import subprocess
import numpy as np
from check_sibling_fixture import check_sibling_truth, compare_hap_only


def rows(p):
    opener=gzip.open if str(p).endswith(".gz") else open
    with opener(p,"rt") as f:
        yield from csv.DictReader(f,delimiter="\t")


def check(fixture,run):
    typed={r["id"] for r in rows(run/"genotyped.tsv")}
    ped={r["child_id"]:r for r in rows(run/"families.tsv")}
    audit=json.loads((run/"inputs/audit.json").read_text())
    candidates=set((run/"inputs/candidates.txt").read_text().splitlines())
    assert typed==candidates
    count=Counter()
    for r in rows(fixture/"offspring_truth.tsv"):
        if r["id"] not in candidates:
            continue
        actual=ped[r["id"]]
        for truth,role in (("typed_mother","mother_id"),("typed_father","father_id")):
            expected=r[truth]
            observed=actual[role] if actual[role] in typed else "0"
            if expected!=observed:
                raise ValueError(f"incorrect {role} for synthetic child {r['id']}")
        count[r["nparents"]]+=1
    if audit.get("pilot"):
        info=audit["pilot"]
        assert len(typed)==info["selected_people"]<=info["max_people"]
        excluded=set((run/"inputs/excluded.txt").read_text().splitlines())
        eligible_ids={ind for r in rows(fixture/"offspring_truth.tsv")
                      for ind in [r["id"],r["typed_mother"],r["typed_father"]] if ind!="0"} - excluded
        kin=fixture/"release/wgs/short_read/snpindel/aux/relatedness/samples_relatedness.tsv"
        for row in rows(kin):
            i,j=row["i.s"],row["j.s"]
            if {i,j}<=eligible_ids and float(row["kin"])>=info["block_kin"]:
                assert (i in typed)==(j in typed), "Pilot split an eligible dependency component"
    else:
        assert len(typed)==144 and count=={"0":32,"1":32,"2":32}
    checks=list(rows(run/"joined/trio_origin_check.tsv"))
    eligible,called,correct=[sum(int(r[k]) for r in checks) for k in
                             ("informative_markers","called_markers","concordant_markers")]
    assert called>0 and correct/called>.98
    mask=sum(float(r["end_cm"])-float(r["start_cm"]) for r in rows(run/"joined/mask.tsv"))
    with sqlite3.connect(run/"design.sqlite") as db:
        design_info=json.loads(db.execute("SELECT json FROM metadata").fetchone()[0])
    hybrid = {}
    if design_info.get("sibling_ibd_source") in ("snipar_phased", "snipar_hbd"):
        # Audit that the optional marker GRM uses the same within-family states.
        if not (run/"diploid.npz").is_file():
            subprocess.run(["bash", str(Path(__file__).with_name("marker_grm.sh")),
                            str(run), str(run)], check=True)
        hybrid = check_sibling_truth(fixture,run)
        quality = hybrid.pop("truth_checks")
        total = sum(1 for _ in rows(run/"joined/segments.tsv.gz"))
    else:
        truth={tuple(sorted((r["id1"],r["id2"]))):(r["relationship"],float(r["true_R"]))
               for r in rows(fixture/"relationships_truth.tsv") if {r["id1"], r["id2"]} <= typed}
        # On this genotyping fixture each phased homolog-pair call is disjoint.
        # Merge before summing to make the comparison invariant to duplicated records.
        tracts=defaultdict(list); total=0
        for r in rows(run/"joined/segments.tsv.gz"):
            total+=1
            i,j=r["id1"],r["id2"]
            a,b=r["hap1"],r["hap2"]
            if i>j:
                i,j=j,i; a,b=b,a
            if (i,j) in truth: tracts[(i,j,a,b,r["chrom"])].append((float(r["start_cm"]),float(r["end_cm"])))
        lengths=Counter()
        for (i,j,_,__,___),t in tracts.items():
            prev=-float("inf")
            for lo,hi in sorted(t):
                lengths[i,j]+=max(0,hi-max(prev,lo))
                prev=max(prev,hi)
        quality={}
        for kind in ("sibling","cousin"):
            pairs=[(v,lengths[k]/(2*mask)) for k,(rel,v) in truth.items() if rel==kind]
            known,estimated=np.asarray(pairs).T
            quality[kind]=dict(pairs=len(pairs),mean_true_R=float(known.mean()),mean_called_R=float(estimated.mean()),
                               mean_absolute_error_R=float(np.mean(abs(estimated-known))),
                               correlation=float(np.corrcoef(known,estimated)[0,1]))
            assert quality[kind]["mean_absolute_error_R"]<.025,quality[kind]
    meta={"primary":None, "cross_primary":None}
    sibling_counts={}
    if (run/"height.qc.json").exists():
        meta=json.loads((run/"height.qc.json").read_text())
        estimates=list(rows(run/"height.estimates.tsv"));assert any(r["estimator"]=="cross_pooled" for r in estimates)
        components=list(rows(run/"height.components.tsv"))
        sibling_counts={r["component"]:int(r["informative_pairs"]) for r in components if r["component"] in ("within","within_sum")}
        assert len(sibling_counts)==2 and min(sibling_counts.values())>0
        assert meta["primary"] in ("joint_pooled","joint_gmm")
        assert any(r["component"]=="trio_rdr" and int(r["informative_pairs"])>0 for r in components)
    principal=list(rows(run/"height_joint12.estimates.tsv"))
    assert {"joint12","joint","existing"}.issubset({r["method"] for r in principal})
    joint_qc=json.loads((run/"height_joint12.qc.json").read_text())
    if sibling_counts:
        assert joint_qc["sibling_pairs"]==sibling_counts["within"]
    assert joint_qc["sibling_pairs"]>0
    assert {"within","within_sum"}.issubset(joint_qc["components"])
    if (run/"family_plan.json").exists():
        plan=json.loads((run/"family_plan.json").read_text())["traits"]["y"]
        assert plan["measured_pairs"]==joint_qc["sibling_pairs"]
        assert plan["measured"]==joint_qc["people"]
    assert "contrast_reml" in joint_qc["weights"]["joint12"]
    primary = next(r for r in principal if r["method"] == "joint12")
    assert float(primary["working_se"]) > 0 and float(primary["interval_se"]) > 0
    assert primary["interval_method"] == joint_qc["interval_method"]
    if joint_qc["jackknife_groups"]:
        assert float(primary["jackknife_se"]) > 0
        assert len(joint_qc["jackknife_h2"]["joint12"]) == joint_qc["jackknife_groups"]
    else:
        assert primary["interval_method"] == "working" and primary["jackknife_se"] == ""
    return dict(sibling_pipeline_checks=hybrid,primary_method="joint12",pilot=audit.get("pilot"),joint_measured_sibling_dyads=joint_qc["sibling_pairs"],
                joint_jackknife_groups=joint_qc["jackknife_groups"],regression_estimator=meta["primary"],measured_sibling_dyads=joint_qc["sibling_pairs"],all_data="synthetic",observed_genomes=len(typed),offspring_by_typed_parent_count=count,
                target_phenotyped_offspring=sum(1 for _ in rows(run/"inputs/phenotypes.tsv")),
                chromosomes=22,phased_release_shards=23,hap_ibd_segment_records=total,
                total_map_cm=mask,truth_checks=quality,trio_marker_calls=called,
                trio_validation_markers=eligible,trio_called_fraction=called/eligible,
                trio_marker_concordance=correct/called,terminal_cross=meta["cross_primary"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("fixture","run","out"): p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--hap-only-control",type=Path,help="Optional hap-IBD-only fit of identical inputs and map")
    a=p.parse_args(); ans=check(a.fixture,a.run)
    if a.hap_only_control is not None:
        ans["paired_hap_only_control"] = compare_hap_only(a.run,a.hap_only_control)
    a.out.write_text(json.dumps(ans,indent=2)+"\n")
    print(json.dumps(ans,indent=2))
