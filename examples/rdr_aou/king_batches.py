"""Run native KING without its internal prescreen on bounded sets of relatives."""
import argparse
import csv
import json
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path


def components(ids, kinship, min_kin, collect_edges=True):
    parent = {k:k for k in ids}
    def root(k):
        while parent[k]!=k:
            parent[k]=parent[parent[k]]
            k=parent[k]
        return k
    edges = set()
    with kinship.open() as f:
        rows=csv.DictReader(f,delimiter="\t")
        if not {"i.s","j.s","kin"}.issubset(rows.fieldnames or []):
            raise ValueError("kinship TSV must contain i.s, j.s, kin")
        for r in rows:
            a,b=r["i.s"],r["j.s"]
            if a==b or a not in ids or b not in ids or float(r["kin"])<min_kin:
                continue
            if collect_edges:
                edges.add(tuple(sorted((a,b))))
            u,v=root(a),root(b)
            if u!=v:
                parent[max(u,v)]=min(u,v)
    groups=defaultdict(list)
    for k in sorted(ids):
        groups[root(k)].append(k)
    links=defaultdict(list)
    for e in sorted(edges):
        links[root(e[0])].append(e)
    return groups,links,{k:root(k) for k in ids}


def batches(groups,links,limit):
    """Pack intact small components. Cover every screened edge of an oversized one."""
    packed=[]
    for label,g in sorted(groups.items(),key=lambda entry:(-len(entry[1]),entry[0])):
        if len(g)<2:
            continue
        if len(g)>limit:
            members, edges=set(),set()
            for edge in links[label]:
                if len(members.union(edge))>limit:
                    yield sorted(members),edges
                    members,edges=set(),set()
                members.update(edge)
                edges.add(edge)
            if members:
                yield sorted(members),edges
            continue
        if len(packed)+len(g)>limit:
            yield packed,None
            packed=[]
        packed.extend(g)
    if packed:
        yield packed,None


def merge_file(path,owner,members,allowed,output,counts):
    if not path.is_file():
        # Native KING with no inferred relatives reports the result in stdout
        # and does not always create a .kin0. The caller verifies its log.
        return
    with path.open() as f:
        rows=csv.DictReader(f,delimiter="\t")
        if not {"ID1","ID2","InfType"}.issubset(rows.fieldnames or ()):
            raise ValueError("Native KING --related output must have ID1, ID2, InfType")
        for r in rows:
            a,b=r["ID1"],r["ID2"]
            pair=tuple(sorted((a,b)))
            if a not in members or b not in members or owner[a]!=owner[b] or (allowed is not None and pair not in allowed):
                counts["outside_batch_comparison_scope"]+=1
                continue
            kind=r["InfType"]
            if kind in {"Dup/MZTwin","Dup/MZTwins"}:
                kind="Dup/MZ"
            if kind not in {"PO","FS","Dup/MZ"}:
                counts["other_relationship_type"]+=1
                continue
            if pair in output:
                raise ValueError("duplicate within-scope pair across disjoint edge batches")
            output[pair]=kind
            counts[kind]+=1


def run(args):
    ids=set(args.ids.read_text().split())
    if len(ids)<2 or args.batch_size<2:
        raise ValueError("need at least two candidates and batch size >=2")
    groups,links,owner=components(ids,args.kinship,args.min_kin)
    planned=batches(groups,links,args.batch_size)
    out=args.prefix.parent
    out.mkdir(parents=True,exist_ok=True)
    counts=Counter()
    result={}
    sizes=[]
    # Very small or closely related-only sets can elicit a kinship-only table
    # in KING. Add diverse representatives for IBD classification and discard
    # all resulting comparisons outside the intended batch.
    representatives=[group[0] for group in groups.values()]
    padding_pool=list(dict.fromkeys([*representatives,*sorted(ids)]))
    padding_target=min(len(ids),args.batch_size,64)
    with tempfile.TemporaryDirectory(prefix=".king-",dir=out) as tmpdir:
        tmp=Path(tmpdir)
        for number,(members,allowed) in enumerate(planned,1):
            scoring_members=set(members)
            if len(members)<padding_target:
                extra=(k for k in padding_pool if k not in scoring_members)
                members=members+[next(extra) for _ in range(padding_target-len(members))]
            # PLINK2 accepts two keep columns without a header as FID, IID.
            with (tmp/"keep").open("w") as f:
                for iid in members:
                    print(iid,iid,sep="\t",file=f)
            base=tmp/"batch"
            with (tmp/"plink.stdout").open("w") as log:
                subprocess.run([args.plink2,"--bfile",args.bfile,"--keep",tmp/"keep","--maj-ref","force","--make-bed","--out",base],
                               stdout=log,check=True)
            # Prefix is unique per pass so a no-result batch cannot reuse older calls.
            prefix=tmp/f"rel-{number}"
            logpath=tmp/"king.stdout"
            with logpath.open("w") as log:
                subprocess.run([args.king,"-b",str(base)+".bed","--related","--degree","1","--noscreen","1",
                                "--prefix",prefix],stdout=log,stderr=subprocess.STDOUT,check=True)
            rel=Path(str(prefix)+".kin0")
            if not rel.exists() and "no close relatives" not in logpath.read_text().lower():
                raise ValueError("KING produced neither a .kin0 nor an explicit no-close-relatives result")
            merge_file(rel,owner,scoring_members,allowed,result,counts)
            sizes.append(len(members))
            # All genotype intermediates stay in this private temporary directory.
            for artifact in tmp.glob(prefix.name+"*"):
                artifact.unlink()
    report={"id_count":len(ids),"release_edges":sum(map(len,links.values())),"kinship_cutoff":args.min_kin,
            "components":len(groups),"singletons":sum(len(g)==1 for g in groups.values()),
            "oversized_components":sum(len(g)>args.batch_size for g in groups.values()),
            "individuals_in_oversized_components":sum(len(g) for g in groups.values() if len(g)>args.batch_size),
            "largest_component":max(map(len,groups.values())),"max_batch":args.batch_size,
            "batch_count":len(sizes),"max_actual_batch":max(sizes,default=0),"counts":dict(counts)}
    Path(str(args.prefix)+".kin_qc.json").write_text(json.dumps(report,indent=2)+"\n")
    if not result:
        raise ValueError("No eligible first-degree relationships recovered. Inspect the KING QC file and marker panel")
    dest=Path(str(args.prefix)+".kin0")
    with tempfile.NamedTemporaryFile("w",dir=out,delete=False) as f:
        print("FID1","ID1","FID2","ID2","InfType",sep="\t",file=f)
        for (a,b),kind in sorted(result.items()):
            print(a,a,b,b,kind,sep="\t",file=f)
    Path(f.name).replace(dest)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("bfile","ids","kinship","prefix"):
        p.add_argument("--"+flag,required=True,type=Path)
    p.add_argument("--batch-size",type=int,default=1000)
    p.add_argument("--min-kin",type=float,default=.10)
    p.add_argument("--king",default="king")
    p.add_argument("--plink2",default="plink2")
    args=p.parse_args()
    run(args)


if __name__=="__main__":
    main()
