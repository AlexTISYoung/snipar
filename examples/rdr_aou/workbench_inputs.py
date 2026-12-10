"""Prepare snipar pedigrees, callable maps, parent-of-origin intervals and hap-IBD calls."""
import argparse
import csv
import gzip
import json
import subprocess
import sys
from collections import defaultdict
from itertools import islice
from pathlib import Path

import numpy as np


def read_text(path):
    return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


def lines(path):
    with read_text(path) as f:
        for line in f:
            if line.strip():
                yield line.split()


def emit(f, row):
    print(*row, sep="\t", file=f)


def candidate_ids(args):
    keep = set()
    with read_text(args.kinship) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if float(r["kin"]) >= args.min_kin:
                keep.update((r["i.s"], r["j.s"]))
    if args.exclude:
        keep -= {r[0] for r in lines(args.exclude)}
    if not keep:
        raise ValueError("no prospective family members survived kinship/QC selection")
    with open(args.out, "w") as f:
        print(*sorted(keep), sep="\n", file=f)


def pedigree(args):
    """FID is a verified nuclear family identifier; common parent roles link blocks."""
    import pandas as pd
    if args.king:
        if not args.agesex:
            raise ValueError("--agesex is required to orient KING parent-offspring pairs")
        from snipar.pedigree import create_pedigree
        ped = create_pedigree(args.king, args.agesex)
    else:
        ped = pd.read_csv(args.snipar_ped, sep=r"\s+", dtype=str, keep_default_na=False)
    ids = {r[0] for r in lines(args.ids)}
    groups = defaultdict(list)
    seen = set()
    missing = {"0", "", ".", "NA", "-9"}
    # Numeric snipar nuclear-family labels can start at zero. Escape all
    # reserved IDs into a namespace checked against the inputs.
    raw_fids=set(ped.FID.astype(str))
    replacements={v:"snipar_fid_"+(v or "empty") for v in raw_fids & missing}
    if any(k in raw_fids for k in replacements.values()):
        raise ValueError("reserved family-label escape collides with an existing FID")
    for row in ped.itertuples(index=False):
        fid, iid, mom, dad = map(str, (row.FID,row.IID,row.MOTHER_ID,row.FATHER_ID))
        fid=replacements.get(fid,fid)
        if iid not in ids:
            continue
        if iid in seen:
            raise ValueError("duplicate child ID in snipar pedigree")
        seen.add(iid)
        if mom == iid or dad == iid or (mom == dad and mom not in missing):
            raise ValueError("invalid pedigree parent assignment")
        groups[fid].append((iid,mom,dad))
    # snipar gives private dummy IDs to missing parents. Preserve them.
    families = {}
    for fid, rows in groups.items():
        pp = {(m,f) for _,m,f in rows}
        if len(pp) != 1:
            raise ValueError("FID contains multiple parent pairs; supply verified nuclear FIDs")
        mom,dad = pp.pop()
        if len(rows)>1 or mom in ids or dad in ids:
            families[fid] = (rows,mom,dad)
    if not families:
        raise ValueError("no eligible families")
    roots = {}
    def root(k):
        roots.setdefault(k,k)
        while roots[k] != k:
            roots[k] = roots[roots[k]]
            k = roots[k]
        return k
    def link(a,b):
        x,y=root(a),root(b)
        if x!=y:
            roots[max(x,y)] = min(x,y)
    for fid,(rows,mom,dad) in families.items():
        for i in [k for k,_,_ in rows]+[p for p in (mom,dad) if p not in missing]:
            link("f|"+fid,"i|"+i)
    if args.kinship:
        with read_text(args.kinship) as f:
            for r in csv.DictReader(f,delimiter="\t"):
                a,b="i|"+r["i.s"],"i|"+r["j.s"]
                if a in roots and b in roots and float(r["kin"])>=args.block_kin:
                    link(a,b)
    # External block IDs can include more distant genealogical links.
    blocks = {}
    if args.blocks:
        with read_text(args.blocks) as f:
            for row in csv.DictReader(f,delimiter="\t"):
                name, block = row["family_id"], row["block_id"]
                name=replacements.get(name,name)
                if not block or name in blocks or name not in families:
                    raise ValueError("invalid explicit block assignment")
                blocks[name]=block
                link("b|"+block,"f|"+name)
    with open(args.out,"w") as f:
        emit(f,["family_id","child_id","mother_id","father_id","block_id"])
        for fid,(rows,mom,dad) in sorted(families.items()):
            for iid,_,_ in rows:
                emit(f,[fid,iid,mom,dad,root("f|"+fid)])
    selected={k for rows,m,d in families.values() for k in [r[0] for r in rows]+[m,d] if k in ids}
    with open(args.genotyped,"w") as f:
        print("id",*sorted(selected),sep="\n",file=f)


def genetic_map(path,chrom):
    points=[(int(r[3]),float(r[2])) for r in lines(path) if r[0]==chrom]
    if len(points)<2:
        raise ValueError(f"need at least two map rows for {chrom} with matching contig spelling")
    # NumPy interpolation uses contiguous coordinate vectors.
    bp,cm=np.array(points, order="F").T
    if np.any(np.diff(bp)<=0) or np.any(np.diff(cm)<0) or not np.isfinite(cm).all() or cm[-1]<=cm[0]:
        raise ValueError("GRCh38 PLINK map needs strictly increasing bp and nondecreasing cM")
    return bp,cm


def write_segments(out, rows, chrom, loc, bp, cm):
    """Map bounded batches of hap-IBD endpoints, preserving the input row order."""
    emit(out, ["id1", "hap1", "id2", "hap2", "chrom", "start_cm", "end_cm"])
    rows = iter(rows)
    written = 0
    batch_size = 8192
    while True:
        batch, endpoints = [], []
        try:
            for row in islice(rows, batch_size):
                if len(row) != 8 or row[4] != chrom or row[1] not in ("1", "2") or row[3] not in ("1", "2"):
                    raise ValueError("invalid raw hap-IBD row")
                if row[0] not in loc or row[2] not in loc:
                    raise ValueError("segment names outside input VCF")
                left, right = map(int, row[5:7])
                if left > right or left < bp[0] or right > bp[-1]:
                    raise ValueError("segment endpoints outside map")
                batch.append(row)
                endpoints.extend((left, right))
        finally:
            # The streaming converter writes the valid prefix even when the next row fails.
            if batch:
                mapped = np.interp(endpoints, bp, cm).reshape(-1, 2)
                output = [
                    f"{row[0]}\t{int(row[1])-1}\t{row[2]}\t{int(row[3])-1}\t{chrom}\t{lo:.9f}\t{hi:.9f}\n"
                    for row, (lo, hi) in zip(batch, mapped) if hi > lo
                ]
                out.write("".join(output))
                written += len(output)
        if len(batch) < batch_size:
            return written


def origins_from_votes(v0, v1, step, max_dist, threshold, min_anchors):
    """Binned two-state phase-switch HMM. Votes are capped to limit LD overconfidence."""
    # A homozygous observed parent identifies its copy at a heterozygous child.
    odds=np.clip((v0-v1)*np.log(19.), -10., 10.)
    # Switch rate is an analysis tuning parameter, in switches per cM.
    p = np.clip(0.5*(1-np.exp(-2*.05*step)),1e-7,.49)
    flip,stay=np.log(p),np.log1p(-p)
    def transition(x):
        return np.logaddexp(stay+x,flip)-np.logaddexp(flip+x,stay)
    forward=np.zeros_like(odds)
    back=np.zeros_like(odds)
    for i in range(len(odds)):
        forward[i]=odds[i]+(transition(forward[i-1]) if i else 0.)
    for i in range(len(odds)-2,-1,-1):
        back[i]=transition(odds[i+1]+back[i+1])
    post=forward+back
    anchors=(v0+v1>=min_anchors) & (np.maximum(v0,v1)>=.9*(v0+v1))
    grid=np.arange(len(odds))[:,None]
    left=grid-np.maximum.accumulate(np.where(anchors,grid,-10**7),axis=0)
    right=np.minimum.accumulate(np.where(anchors,grid,10**7)[::-1],axis=0)[::-1]-grid
    supported=(np.minimum(left,right)*step<=max_dist) & (abs(post)>=np.log(threshold/(1-threshold)))
    return np.where(supported, (post<0).astype(int), -1)


def chrom_inputs(args):
    """Stream GT-only VCF queries. Keep one chromosome of marker counts in memory."""
    bp,cm=genetic_map(args.map,args.chrom)
    sample=subprocess.check_output([args.bcftools,"query","-l",args.vcf],text=True).splitlines()
    loc={k:i for i,k in enumerate(sample)}
    if len(loc)!=len(sample):
        raise ValueError("duplicate VCF sample IDs")
    parents=[]
    expected_copies=[]
    trio_edges=[]
    with read_text(args.pedigree) as f:
        for row in csv.DictReader(f,delimiter="\t"):
            kid=row["child_id"]
            if kid not in loc:
                raise ValueError(f"genotyped pedigree child absent from {args.chrom} VCF")
            typed_parents=[p for p in (row["mother_id"],row["father_id"]) if p in loc]
            if len(typed_parents)==2:
                trio_edges.extend([(len(parents),loc[typed_parents[1]]),
                                   (len(parents)+1,loc[typed_parents[0]])])
            parents.extend((kid,p) for p in typed_parents)
            expected_copies.extend(1 if p==row["mother_id"] else 0 for p in typed_parents)
    kids=np.array([loc[c] for c,p in parents],dtype=int)
    adult=np.array([loc[p] for c,p in parents],dtype=int)
    nbins=max(1,int(np.ceil((cm[-1]-cm[0])/args.bin_cm)))
    step=(cm[-1]-cm[0])/nbins
    edges=np.linspace(cm[0],cm[-1],nbins+1)
    votes=np.zeros((2,nbins,len(kids)),dtype=np.int32)
    # Withhold the other parent. A validation marker must be uninformative for
    # the retained-parent anchor because that parent is heterozygous there.
    edge_ids=np.array([i for i,_ in trio_edges],dtype=int)
    other=np.array([i for _,i in trio_edges],dtype=int)
    audit_index={i:j for j,i in enumerate(edge_ids)}
    audit_votes=np.zeros((2,nbins,len(other)),dtype=np.int32)
    last=None
    ranges=[]
    nmarker=0
    fmt=r"%CHROM\t%POS\t[%GT]\n"
    query=subprocess.Popen([args.bcftools,"query","-f",fmt,args.vcf],stdout=subprocess.PIPE)
    try:
        for raw in query.stdout:
            name,pos,data=raw.rstrip(b"\n").split(b"\t")
            pos=int(pos)
            if name.decode()!=args.chrom or pos<bp[0] or pos>bp[-1]:
                raise ValueError("marker outside the chromosome map; restrict the VCF to mapped markers")
            if last is not None and pos<=last:
                raise ValueError("require biallelic SNPs at unique increasing coordinates")
            g=np.frombuffer(data,dtype=np.uint8)
            if len(g)!=3*len(sample):
                raise ValueError("invalid/haploid/multiallelic GT in prepared VCF")
            g=g.reshape(-1,3)
            if np.any(g[:,1]!=124) or np.any((g[:,::2]!=48)&(g[:,::2]!=49)):
                raise ValueError("hap-IBD requires fully phased, nonmissing biallelic GT")
            x=float(np.interp(pos,bp,cm))
            if not ranges or x-ranges[-1][1]>args.max_gap_cm:
                ranges.append([x,x])
            else:
                ranges[-1][1]=x
            b=min(nbins-1,int((x-cm[0])/step))
            if len(parents):
                a=g[adult,0]
                good=(a==g[adult,2]) & (g[kids,0]!=g[kids,2])
                votes[0,b]+=good & (a==g[kids,0]); votes[1,b]+=good & (a==g[kids,2])
            if trio_edges:
                ki=kids[edge_ids]
                pa=adult[edge_ids]
                eligible=(g[ki,0]!=g[ki,2]) & (g[pa,0]!=g[pa,2]) & (g[other,0]==g[other,2])
                audit_votes[0,b]+=eligible & (g[ki,0]!=g[other,0])
                audit_votes[1,b]+=eligible & (g[ki,2]!=g[other,0])
            last=pos
            nmarker+=1
    finally:
        query.stdout.close()
        status=query.wait()
    if status or nmarker<2:
        raise ValueError(f"bcftools GT extraction failed or insufficient markers on {args.chrom}")
    ranges=[(lo,hi) for lo,hi in ranges if hi>lo]
    for mask_path in (args.callable_mask, getattr(args, "sibling_support", None)):
        if not mask_path:
            continue
        with read_text(mask_path) as f:
            mask_rows=sorted((float(r["start_cm"]),float(r["end_cm"]))
                             for r in csv.DictReader(f,delimiter="\t") if r["chrom"]==args.chrom)
        if any(not (np.isfinite(a) and np.isfinite(b) and a<b) for a,b in mask_rows):
            raise ValueError("invalid common mask coordinates")
        if any(a<prev for (_,prev),(a,_) in zip(mask_rows,mask_rows[1:])):
            raise ValueError("overlapping common mask intervals")
        from snipar.rdr_ibd import Intervals
        restriction = Intervals((lo, hi, None) for lo, hi in mask_rows)
        ranges = [(lo, hi) for a, b in ranges for lo, hi, _ in restriction.clips(a, b)]
    if not ranges:
        raise ValueError("empty callable genetic map")
    with open(args.out+".mask.tsv","w") as f:
        emit(f,["chrom","start_cm","end_cm"])
        for lo,hi in ranges:
            emit(f,[args.chrom,f"{lo:.9f}",f"{hi:.9f}"])
    full_bin=np.zeros(nbins,dtype=bool)
    for a,b in ranges:
        full_bin|=(edges[:-1]>=a-1e-9)&(edges[1:]<=b+1e-9)
    audit_rows=[]
    supported=0
    role_disagreements=0
    with open(args.out+".origins.tsv","w") as f:
        emit(f,["child_id","parent_id","chrom","start_cm","end_cm","hap"])
        # The forward/backward and anchor-distance buffers scale with the
        # number of edges in a batch, independently of cohort size.
        for offset in range(0,len(parents),256):
            batch=slice(offset,offset+256)
            state=origins_from_votes(votes[0,:,batch],votes[1,:,batch],step,
                                     args.max_anchor_cm,args.posterior,args.min_anchors)
            if args.family_phased:
                # Standalone duoHMM orders the typed father first and mother second.
                # A contradictory supported interval is unresolved for signed IBD.
                conflict=(state>=0) & (state!=np.asarray(expected_copies[batch])[None,:])
                role_disagreements+=int(conflict.sum())
                state[conflict]=-1
            supported+=int(np.count_nonzero(state>=0))
            for j,(kid,parent) in enumerate(parents[batch]):
                s=state[:,j]
                if offset+j in audit_index:
                    held=audit_index[offset+j]
                    n0,n1=audit_votes[:,:,held]
                    total=int((n0+n1)[full_bin].sum())
                    called=int((n0+n1)[full_bin & (s>=0)].sum())
                    match=int(n0[full_bin & (s==0)].sum()+n1[full_bin & (s==1)].sum())
                    audit_rows.append([args.chrom,kid,parent,total,called,match])
                boundaries=np.r_[0,np.flatnonzero(np.diff(s))+1,nbins]
                for start,end in zip(boundaries[:-1],boundaries[1:]):
                    if s[start]<0:
                        continue
                    for lo,hi in ranges:
                        a,b=max(edges[start],lo),min(edges[end],hi)
                        if a<b:
                            emit(f,[kid,parent,args.chrom,f"{a:.9f}",f"{b:.9f}",s[start]])
    with open(args.out+".trio_origin_check.tsv","w") as f:
        emit(f,["chrom","child_id","retained_parent_id","informative_markers","called_markers","concordant_markers"])
        for row in audit_rows:
            emit(f,row)
    # hap-IBD writes within-individual homolog matches to the separate HBD
    # file. Preserve that observation channel for the optional self-IBD fit.
    if args.hbd is not None:
        with gzip.open(args.out+".hbd.tsv.gz","wt") as f:
            emit(f,["id","chrom","start_cm","end_cm"])
            for r in lines(args.hbd):
                if len(r)!=8 or r[4]!=args.chrom or r[0]!=r[2] or {r[1],r[3]}!={"1","2"} or r[0] not in loc:
                    raise ValueError("invalid hap-IBD within-individual HBD row")
                left,right=map(int,r[5:7])
                if left>right or left<bp[0] or right>bp[-1]:
                    raise ValueError("HBD coordinates outside chromosome map")
                a,b=np.interp([left,right],bp,cm)
                if b>a:
                    emit(f,[r[0],args.chrom,f"{a:.9f}",f"{b:.9f}"])
    with gzip.open(args.out+".segments.tsv.gz","wt") as f:
        nseg = write_segments(f, lines(args.ibd), args.chrom, loc, bp, cm)
    with open(args.out+".qc.json","w") as f:
        json.dump(dict(chromosome=args.chrom,markers=nmarker,samples=len(sample),segments=nseg,
                       map_length_cm=sum(b-a for a,b in ranges),origin_edges=len(parents),
                       family_phased=args.family_phased,conflicting_role_bins=role_disagreements,
                       supported_origin_bin_fraction=supported/(nbins*len(parents)) if len(parents) else None),f,indent=2)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="stage",required=True)
    c=sp.add_parser("candidates")
    c.add_argument("--kinship",required=True); c.add_argument("--exclude")
    c.add_argument("--min-kin",type=float,default=.17); c.add_argument("--out",required=True)
    d=sp.add_parser("pedigree")
    source=d.add_mutually_exclusive_group(required=True)
    source.add_argument("--king"); source.add_argument("--snipar-ped")
    for k in ("agesex","kinship","blocks"):
        d.add_argument("--"+k)
    d.add_argument("--block-kin",type=float,default=.10)
    for k in ("ids","out","genotyped"):
        d.add_argument("--"+k,required=True)
    q=sp.add_parser("chromosome")
    q.add_argument("--family-phased",action="store_true",
                   help="Require anchors to agree with duoHMM paternal-first offspring orientation")
    for k in ("vcf","map","chrom","pedigree","ibd","out"):
        q.add_argument("--"+k,required=True)
    q.add_argument("--hbd",help="raw hap-IBD within-person .hbd.gz file")
    q.add_argument("--bcftools",default="bcftools")
    q.add_argument("--sibling-support",help="map intervals supported by native sibling IBD markers")
    q.add_argument("--callable-mask",help="additional common mask TSV chrom/start_cm/end_cm")
    q.add_argument("--bin-cm",type=float,default=.10)
    q.add_argument("--max-gap-cm",type=float,default=.5)
    q.add_argument("--max-anchor-cm",type=float,default=.5)
    q.add_argument("--min-anchors",type=int,default=2)
    q.add_argument("--posterior",type=float,default=.99)
    args=p.parse_args()
    if args.stage=="chromosome" and (min(args.max_gap_cm,args.bin_cm,args.max_anchor_cm)<=0 or args.min_anchors<1 or not .5<args.posterior<1):
        p.error("invalid map or origin tuning")
    {"chromosome":chrom_inputs,"pedigree":pedigree,"candidates":candidate_ids}[args.stage](args)


if __name__=="__main__":
    main()
