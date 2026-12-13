"""Self-relatedness-aware sibling sensitivity analysis from observed HBD tracts."""

from collections import defaultdict
from itertools import combinations,groupby
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import math

from . import rdr_ibd as ibd


def mask_signature(masks):
    h=hashlib.sha256()
    for chrom in sorted(masks):
        for lo,hi,_ in masks[chrom].ranges:
            h.update(f"{chrom}\t{lo.hex()}\t{hi.hex()}\n".encode())
    return h.hexdigest()


def load_hbd(path,idx,masks,genome,digest=None):
    """Union duplicate/overlapping positive HBD calls and intersect the common mask."""
    if path is None:
        return {}, defaultdict(float)
    by=defaultdict(list)
    for row in ibd.records(path,["id","chrom","start_cm","end_cm"],digest):
        if row["id"] not in idx or row["chrom"] not in masks:
            continue
        a,b=ibd.interval(row)
        j=idx[row["id"]]
        ch=row["chrom"]
        by[j,ch].extend((lo,hi,1) for lo,hi,_ in masks[ch].clips(a,b))
    tracks={key:ibd.Intervals(vals) for key,vals in by.items()}
    fraction=defaultdict(float)
    for (j,ch),intervals in tracks.items():
        fraction[j]+=sum(hi-lo for lo,hi,_ in intervals.ranges)/genome
    return tracks,fraction


def compatible(active,fa,fb):
    """Positive edges must describe complete bipartite IBD classes on the four copies."""
    if not active:
        return True
    if fa and fb:
        return len(active)==4
    if fa:
        return len(active)==2 and len({b for _,b in active})==1
    if fb:
        return len(active)==2 and len({a for a,_ in active})==1
    return len(active)==len({a for a,_ in active})==len({b for _,b in active})


def local_sharing(rows,left,right,genome,only_hbd=False):
    events=defaultdict(list)
    for _,_,ch,h,k,lo,hi in rows:
        pos=2*h+k
        events[lo].append((pos,1));events[hi].append((pos,-1))
    for c,track in enumerate((left,right),4):
        if track:
            for lo,hi,_ in track.ranges:
                events[lo].append((c,1));events[hi].append((c,-1))
    state=[0]*6
    before=None; r=0.; delta2=0.; valid=True
    for x in sorted(events):
        if before is not None:
            active={divmod(t,2) for t,v in enumerate(state[:4]) if v}
            if active and (not only_hbd or state[4] or state[5]):
                width=(x-before)/genome
                r+=len(active)*width/2
                delta2+=(len(active)==2 and not (state[4] or state[5]))*width
                valid &= compatible(active,state[4]>0,state[5]>0)
        for c,k in events[x]:
            state[c]+=k
        before=x
    return r,delta2,valid


def _from_tracts(scratch,segments,sibling_states,idx,home,groups,masks,tracks,genome,sharing,metadata):
    with sqlite3.connect(Path(scratch)/"within.sqlite") as con:
        con.execute("CREATE TABLE edge(i,j,ch,h,k,lo,hi)")
        def relevant_rows():
            fields=["id1","id2","hap1","hap2","chrom","start_cm","end_cm"]
            for row in ibd.records(segments,fields):
                a,b,ch=row["id1"],row["id2"],row["chrom"]
                if a==b or a not in idx or b not in idx or home[a]!=home[b] or ch not in masks:
                    continue
                i,j=idx[a],idx[b];h,k=ibd.hap(row["hap1"]),ibd.hap(row["hap2"])
                if sibling_states and (i,ch) not in tracks and (j,ch) not in tracks:
                    continue
                if j<i:
                    i,j,h,k=j,i,k,h
                lo,hi=ibd.interval(row)
                for l,u,_ in masks[ch].clips(lo,hi):
                    yield i,j,ch,h,k,l,u
        con.executemany("INSERT INTO edge VALUES(?,?,?,?,?,?,?)",relevant_rows())
        cur=con.execute("SELECT * FROM edge ORDER BY i,j,ch")
        for (i,j,ch),rs in groupby(cur,lambda v:v[:3]):
            r,d,ok=local_sharing(rs,tracks.get((i,ch)),tracks.get((j,ch)),genome,only_hbd=bool(sibling_states))
            z=sharing[i,j];z[0]+=r;z[1]+=d;z[2]&=ok
        if sibling_states:
            from .rdr_sibling_states import integrate
            metadata.update(integrate(con,sibling_states,idx,home,groups,masks,tracks,genome,sharing))


def update_siblings(dest,segments,hbd,masks,genome,metadata,scratch,sibling_states=None):
    people=dest.execute("SELECT person,id,family FROM people ORDER BY person").fetchall()
    idx={who:i for i,who,_ in people}
    home={who:f for _,who,f in people}
    groups=defaultdict(list)
    for i,_,f in people:
        groups[f].append(i)
    hbd_digest = hashlib.sha256() if sibling_states else None
    tracks,frac=load_hbd(hbd,idx,masks,genome,hbd_digest)
    sharing=defaultdict(lambda:[0.,0.,True])
    from . import rdr_sibling_hbd
    if rdr_sibling_hbd.is_summary(sibling_states):
        metadata.update(rdr_sibling_hbd.integrate(sibling_states,idx,home,groups,masks,frac,genome,sharing))
    else:
        _from_tracts(scratch,segments,sibling_states,idx,home,groups,masks,tracks,genome,sharing,metadata)
    if sibling_states:
        metadata["hbd_signature"] = hbd_digest.hexdigest()
        metadata["sibling_ibd_signature"] = hashlib.sha256(
            "".join(metadata[k] for k in ("mask_signature","sibling_states_signature","genotyped_signature",
                                           "hbd_signature","segments_signature")).encode()
        ).hexdigest()
    # When attaching HBD to an older cache, compare all previously accepted
    # raw sibling totals. A mismatch indicates a different mask or IBD source.
    if not sibling_states:
        for i,j,r0,_ in dest.execute("SELECT i,j,r,ibd2 FROM sib_pairs"):
            r=sharing[min(i,j),max(i,j)][0]
            if not math.isclose(r,r0,rel_tol=1e-8,abs_tol=1e-9):
                raise ValueError("supplied segments or mask differ from the cached sibling relatedness")
    dest.execute("DROP TABLE sib_pairs")
    dest.execute("CREATE TABLE sib_pairs(i INTEGER,j INTEGER,r REAL,ibd2 REAL,r_self REAL,coherent INTEGER)")
    dest.execute("CREATE TABLE self_relatedness(person INTEGER PRIMARY KEY, f REAL)")
    dest.executemany("INSERT INTO self_relatedness VALUES(?,?)",((i,frac[i]) for i,_,_ in people))
    counts={"hbd_positive_children":sum(v>0 for v in frac.values()),"hbd_incompatible_sib_pairs":0,
            "within_predictor":"r_minus_mean_hbd","mask_signature":mask_signature(masks)}
    def all_siblings():
        for family in groups.values():
            for i,j in combinations(family,2):
                r,d,ok=sharing[i,j]
                if not ok:
                    counts["hbd_incompatible_sib_pairs"]+=1
                yield i,j,r,d if ok and not (frac[i] or frac[j]) else None,r-.5*(frac[i]+frac[j]),int(ok)
    dest.executemany("INSERT INTO sib_pairs VALUES(?,?,?,?,?,?)",all_siblings())
    if dest.execute("SELECT count(*) FROM sqlite_master WHERE name='trio_members'").fetchone()[0]:
        trio_index={name:key for key,name in dest.execute("SELECT k,id FROM trio_members")}
        trio_f=load_hbd(hbd,trio_index,masks,genome)[1]
        dest.executemany("UPDATE trio_members SET f=? WHERE k=?",((trio_f.get(k,0.),k) for k in trio_index.values()))
    metadata.update(counts,sib_pairs=dest.execute("SELECT count(*) FROM sib_pairs").fetchone()[0])


def add_hbd(a):
    """Add observed within-person IBD to a copy of an otherwise immutable design."""
    masks,length,_=ibd.mask_and_origins(a.mask,None)
    out=Path(a.out);out.parent.mkdir(parents=True,exist_ok=True)
    if out.exists():
        raise FileExistsError(f"choose a new design path: {out}")
    with sqlite3.connect(Path(a.design).resolve().as_uri()+"?mode=ro",uri=True) as src:
        meta=json.loads(src.execute("SELECT json FROM metadata").fetchone()[0])
        if meta.get("within_predictor")=="r_minus_mean_hbd":
            raise ValueError("this design already contains observed HBD")
        if (not math.isclose(meta["mask_cm"],length,rel_tol=1e-10) or
                meta.get("mask_signature",mask_signature(masks))!=mask_signature(masks)):
            raise ValueError("HBD sensitivity needs the same mask as the original design")
        with tempfile.TemporaryDirectory(dir=out.parent,prefix=".rdr-hbd-") as stage:
            f=Path(stage)/"design.sqlite"
            with tempfile.TemporaryDirectory(dir=a.tmpdir,prefix="rdr-self-") as scratch,sqlite3.connect(f) as dest:
                src.backup(dest)
                update_siblings(dest,a.segments,a.hbd,masks,length,meta,scratch)
                dest.execute("UPDATE metadata SET json=?",(json.dumps(meta,allow_nan=False),))
            os.link(f,out)
    return meta
