#!/usr/bin/env python3
"""Mask genotyped parents and audit signed IBD without using phenotypes.

A retained parent's origin calls must be supplied for the duo channel. Input
uses the same TSVs as snipar_rdr.py, except no phenotype table is needed.
Use --min-children 2 for an identical eligible roster across separate
--mode trio/duo/sib runs. Use a pedigree stratum/ancestry-specific roster to
repeat the check by origin-call quality, ancestry, or relationship class.

Across distinct eligible family pairs, report sum(Q R)/sum(Q²), expected
to equal 1 with perfect calls under complete-mask Mendelian calibration,
and sum(Q B)/sum(Q²), sum(Q C)/sum(Q²), expected to be zero. Here B is the
midparent-midparent kernel and C is the sum of two offspring-midparent terms,
both computed from held-out genotyped parents' called IBD. R, B and C are
call-based comparators, not sequence-level ground truth. Under partial origin
coverage or changing recovered copies, the first ratio can differ from one
even for perfect IBD. Inspect both directions of the child-parent product.
The *_sign_sd columns describe ideal complement symmetry at the family level.
Use --focal-only to avoid identities caused by complete grids of siblings.
"""
import argparse
import hashlib
import json
import sqlite3
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

from . import rdr_ibd as m
from .rdr_balance import ComplementMoments


def code(name,seed):
    token=f"{seed}:{name}".encode("utf-8")
    return int.from_bytes(hashlib.blake2b(token,digest_size=8).digest(),"little")


def holdout_families(args,masks,length,origins,qc):
    qc["one_parent_origin_fractions"]=[]
    full,_=m.family_input(args,masks,length,origins,qc)
    selected=[]
    assignments=[]
    nodes=defaultdict(list)
    for f in full:
        if f.mode!="trio" or len(f.kids)<args.min_children: continue
        options=["trio","duo","sib"] if len(f.kids)>1 else ["trio","duo"]
        z=code(f.name,args.seed)
        mode=options[z%len(options)] if args.mode=="mixed" else args.mode
        if mode=="sib" and len(f.kids)<2: continue
        observed=(list(f.parents) if mode=="trio" else
                  [f.parents[(z//len(options))%2]] if mode=="duo" else [])
        use=m.Family(f.name,f.kids,f.parents,f.block,observed,origins,masks,length,args.origin_policy)
        assignments.append(dict(family_id=f.name,requested=mode,used=use.mode,
                                retained_parents=",".join(use.known),origin_fraction=use.origin_fraction))
        if not use.known and len(f.kids)<2: continue
        use.ancestor_ids=f.ancestor_ids
        for p in use.members: nodes[p].append(len(selected))
        selected.append(use)
    if not selected:
        raise ValueError("no usable families with two genuinely genotyped parents")
    return selected,nodes,assignments


def directed(con, families):
    """Hold each family pair together for a complement variance calculation."""
    size = len(families)
    stats = [ComplementMoments(size) for _ in m.LABELS]
    # Order is determined before examining the child's sharing. If the two
    # masks differ, the less observed family supplies the first child.
    order = [(len(f.known), f.name) for f in families]
    rows = [[] for _ in stats]
    def flush(c):
        if rows[c]:
            stats[c].update(*zip(*rows[c]))
            rows[c].clear()
    query = "SELECT f,g,q,r,par,cp,cp1 FROM xrel ORDER BY f,g,i,j"
    last = None
    for a,b,q,r,par,cp,first in con.execute(query):
        if abs(q) <= 1.e-14:
            continue
        second = cp-first
        if order[a] > order[b]:
            a,b,first,second = b,a,second,first
        c = m.COMPONENT[tuple(sorted((families[a].mode,families[b].mode)))]
        if last != (a,b) and len(rows[c]) >= 32768:
            flush(c)
        rows[c].append((a,b,q,r,par,first,second))
        last = (a,b)
    for c in range(1,len(stats)):
        flush(c)
    return [x.summary() for x in stats]


def diagnostics(con,families):
    # For each family-type category the four values combine additively over
    # edges. Work on compact block IDs for the dyadic influence calculation.
    names=sorted({f.block for f in families})
    bx={v:i for i,v in enumerate(names)}
    summary=np.zeros((len(m.LABELS),4))
    counts=np.zeros(len(summary),dtype=int)
    nodes=np.zeros((len(names),len(summary),4))
    cache={}
    con.execute("CREATE TABLE cal(a INTEGER,b INTEGER,c INTEGER,d REAL,r REAL,p REAL,x REAL,PRIMARY KEY(a,b,c)) WITHOUT ROWID")
    def flush():
        con.executemany("INSERT INTO cal VALUES (?,?,?,?,?,?,?) ON CONFLICT(a,b,c) DO UPDATE SET "
                        "d=d+excluded.d,r=r+excluded.r,p=p+excluded.p,x=x+excluded.x",
                        ((*key,*v) for key,v in cache.items()))
        cache.clear()
    for a,b,q,r,par,cp in con.execute("SELECT f,g,q,r,par,cp FROM xrel"):
        if abs(q)<=1e-16: continue
        c=m.COMPONENT[tuple(sorted((families[a].mode,families[b].mode)))]
        i,j=sorted((bx[families[a].block],bx[families[b].block]))
        v=np.array((q*q,q*r,q*par,q*cp))
        summary[c]+=v; counts[c]+=1
        nodes[i,c]+=v
        if i!=j:
            nodes[j,c]+=v
            key=i,j,c
            if key in cache: cache[key]+=v
            else: cache[key]=v.copy()
            if len(cache)>50000: flush()
    flush()
    dup=np.zeros((len(summary),4,4))
    for c,*v in con.execute("SELECT c,d,r,p,x FROM cal"):
        dup[c]+=np.outer(v,v)
    rows=[]
    extra=directed(con, families)
    for c in range(1,len(summary)):
        d=summary[c,0]
        row=dict(component=m.LABELS[c],informative_pairs=int(counts[c]),sum_q2=d,
                 incident_blocks=int(np.count_nonzero(nodes[:,c,0])))
        ratios=summary[c,1:]/d if d else np.full(3,np.nan)
        for j,(lab,value) in enumerate(zip(("child","midparent","child_midparent"),ratios)):
            se=np.nan
            if d and row["incident_blocks"]>1:
                w=np.zeros(4); w[0]=-value; w[j+1]=1
                inf=nodes[:,c]@w
                raw=np.sum((inf-inf.mean())**2)
                var=raw-w@dup[c]@w
                if var<0: var=raw
                se=np.sqrt(var*len(nodes)/(len(nodes)-1))/d
            row[lab+"_slope"]=value
            row[lab+"_se"]=se
        for k,x in extra[c].items():
            if k not in row:
                row[k] = np.nan if x is None else x
        rows.append(row)
    return rows


def run(args):
    qc=defaultdict(int)
    mask,length,orig=m.mask_and_origins(args.mask,args.origins)
    families,nodes,roles=holdout_families(args,mask,length,orig,qc)
    if getattr(args, "copy_reference", False):
        from .rdr_copies import configure
        configure(families, args, mask, qc)
    if getattr(args,"focal_only",False):
        selected=[min(f.kids,key=lambda k:code(k,args.seed+1)) for f in families]
    else:
        selected=[k for f in families for k in f.kids]
    idx={k:i for i,k in enumerate(selected)}
    with tempfile.TemporaryDirectory(dir=args.tmpdir,prefix="rdr-mask-") as temp:
        with sqlite3.connect(str(Path(temp,"audit.sqlite"))) as con:
            con.execute("PRAGMA temp_store=FILE")
            m.ingest_segments(con,args.segments,mask,nodes,qc,calibration=True)
            m.accumulate(con,families,nodes,length,idx,qc,calibration=True)
            rows=diagnostics(con,families)
    p=Path(args.out); p.parent.mkdir(parents=True,exist_ok=True)
    m.write_tsv(Path(str(p)+".calibration.tsv"),rows)
    m.write_tsv(Path(str(p)+".roles.tsv"),roles)
    if "copy_reference" in qc:
        Path(str(p)+".copies.json").write_text(json.dumps(qc["copy_reference"], indent=2)+"\n")
    print(f"Audited {len(families)} original complete-parent families and {len(idx)} offspring.")
    return rows,roles


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("pedigree","genotyped","mask","segments","out"):
        p.add_argument("--"+key,required=True)
    p.add_argument("--origins")
    p.add_argument("--copy-reference", action="store_true",
                   help="recover distinct observed copies for three or more genotyped siblings")
    p.add_argument("--sibling-states", help="cM sibling IBD states for --copy-reference")
    p.add_argument("--hbd", help="optional HBD tracks to revert to ordinary centering over autozygosity")
    p.add_argument("--tmpdir")
    p.add_argument("--seed",type=int,default=4021)
    p.add_argument("--mode",choices=("mixed","trio","duo","sib"),default="mixed")
    p.add_argument("--origin-policy",choices=("partial","fallback","strict"),default="partial")
    p.add_argument("--min-children",type=int,default=1)
    p.add_argument("--focal-only",action="store_true",help="retain one hash-selected focal child "
                   "per family in the audit; every genotyped sibling still informs Q. Complete "
                   "sib-only grids satisfy all three aggregate identities algebraically.")
    a=p.parse_args(argv)
    if a.min_children<1: p.error("--min-children must be positive")
    run(a)


if __name__=="__main__":
    main()
