"""Sparse haplotype IBD operations for the observational segregation design."""
import bisect
import csv
import gzip
import hashlib
import itertools
import math
from collections import defaultdict

import numpy as np


MISSING = {"", "0", ".", "NA", "N/A", "nan", "-9"}
CLASSES = ("sib", "duo", "trio")
LABELS = ["within"] + [f"{a}_{b}" for a,b in itertools.combinations_with_replacement(CLASSES,2)]
COMPONENT = {tuple(sorted((a,b))): j+1 for j,(a,b) in enumerate(itertools.combinations_with_replacement(CLASSES,2))}
M = len(LABELS)


def records(path, required, digest=None):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        def signed_lines():
            for line in handle:
                digest.update(line.encode("utf-8"))
                yield line
        reader = csv.DictReader(handle if digest is None else signed_lines(), delimiter="\t")
        if not set(required).issubset(reader.fieldnames or ()):
            raise ValueError(f"{path} requires columns {', '.join(required)}")
        yield from reader


def roster_signature(ids):
    digest = hashlib.sha256()
    for sample in sorted(ids):
        value = sample.encode("utf-8")
        digest.update(len(value).to_bytes(8, "big") + value)
    return digest.hexdigest()


def num(x):
    v = float(x)
    if not math.isfinite(v):
        raise ValueError("expected a finite cM coordinate or phenotype")
    return v


def interval(row):
    lo, hi = num(row["start_cm"]), num(row["end_cm"])
    if hi <= lo:
        raise ValueError("each interval must have positive genetic length")
    return lo, hi


def hap(v):
    if v not in ("0","1"):
        raise ValueError("haplotype number must be 0 or 1")
    return int(v)


class Intervals:
    """Sorted, disjoint intervals for mask (None value) or parental origin."""
    def __init__(self, items):
        self.ranges = []
        for a,b,v in sorted(items):
            if self.ranges:
                x,y,prev = self.ranges[-1]
                if a < y and v != prev:
                    raise ValueError("contradictory parental-origin intervals")
                if a <= y and v == prev:
                    self.ranges[-1] = (x,max(y,b),v)
                    continue
            self.ranges.append((a,b,v))
        self.ends = [b for _,b,_ in self.ranges]

    def clips(self,a,b):
        i = bisect.bisect_right(self.ends,a)
        while i < len(self.ranges):
            x,y,v = self.ranges[i]
            if x >= b:
                break
            yield max(x,a), min(y,b), v
            i += 1

    def value(self, p):
        i = bisect.bisect_right(self.ends,p)
        if i < len(self.ranges) and self.ranges[i][0] <= p:
            return self.ranges[i][2]
        raise ValueError("missing interval in a required parental-origin map")


def mask_and_origins(mask_path, origin_path):
    raw = defaultdict(list)
    for r in records(mask_path, ["chrom","start_cm","end_cm"]):
        raw[r["chrom"]].append((*interval(r), 0))
    masks = {c:Intervals(items) for c,items in raw.items()}
    length = sum(b-a for intervals in masks.values() for a,b,_ in intervals.ranges)
    if length <= 0:
        raise ValueError("empty common callable mask")
    calls = defaultdict(list)
    if origin_path:
        for r in records(origin_path, ["child_id","parent_id","chrom","start_cm","end_cm","hap"]):
            key = (r["child_id"],r["parent_id"],r["chrom"])
            calls[key].append((*interval(r),hap(r["hap"])))
    return masks, length, {k:Intervals(items) for k,items in calls.items()}


class Family:
    def __init__(self, name, kids, parents, block, known, origins, mask, genome, policy):
        self.name, self.kids, self.parents, self.block = name, tuple(kids), parents, block
        self.known = list(known)
        self.n_typed_parents = len(known)
        self.covered = {}
        self.origin_fraction = 1.
        self.origin_fallback = False
        if len(known)==1:
            total=0.
            for c,mask_range in mask.items():
                pieces=[(a,b) for a,b,_ in mask_range.ranges]
                for kid in kids:
                    calls=origins.get((kid, known[0], c))
                    pieces=([(ll,uu) for lo,hi in pieces for ll,uu,_ in calls.clips(lo,hi)]
                            if calls else [])
                self.covered[c]=Intervals([(a,b,1) for a,b in pieces])
                total+=sum(b-a for a,b,_ in self.covered[c].ranges)
            self.origin_fraction=total/genome
            if not np.isclose(total,genome,rtol=1e-10,atol=1e-10):
                if policy=="strict":
                    raise ValueError(f"origin coverage is incomplete for {name}")
                if policy=="fallback" or total<=0:
                    self.known=[]
                    self.origin_fallback=True
        self.mode = CLASSES[len(self.known)]
        self.members = frozenset(kids) | frozenset(parents)
        self.origins = origins
        self.copy_reference = {}
        n_kids = len(self.kids)
        self._kid_index = {kid: k for k, kid in enumerate(self.kids)}
        self._known_set = frozenset(self.known)
        self._zeros = np.zeros(n_kids, dtype=float)
        self._neg_half = np.full(n_kids, -0.5, dtype=float)
        self._kid_raw = [np.eye(1, n_kids, k, dtype=float).ravel() for k in range(n_kids)]
        default_w = 1.0 / n_kids if n_kids else 0.0
        self._kid_centered = [r - default_w for r in self._kid_raw]
        for vec in (self._zeros, self._neg_half, *self._kid_raw, *self._kid_centered):
            vec.flags.writeable = False

    def coverage_parts(self,chrom,lo,hi):
        prev=lo
        for l,u,_ in self.covered[chrom].clips(lo,hi):
            if prev<l: yield prev,l,False
            yield l,u,True
            prev=u
        if prev<hi: yield prev,hi,False

    def untyped_parts(self, k, raw, chrom, lo, hi):
        """The same reference is subtracted for every child on this side."""
        centered = self._kid_centered[k]
        track = self.copy_reference.get(chrom)
        if track is not None:
            for a, b, weights in track.clips(lo, hi):
                if a > lo:
                    yield lo, a, centered, raw
                yield a, b, raw-weights[k], raw
                lo = b
        if lo < hi:
            yield lo, hi, centered, raw

    def coeff(self, person, side, chrom, lo, hi):
        """Weights of a single observed haplotype in each focal child's Z and G.

        For one parent and k siblings the split is T_i - (P_0+P_1)/2
        on the typed side and U_i - sum_j U_j/k on the other side. Origin
        is local to each child's phased copies. All k genotyped full siblings
        enter the mean, irrespective of phenotype availability.
        """
        k = self._kid_index.get(person)
        if k is None and person not in self._known_set:
            # Masked genotyped parent retained only for validation kernels.
            yield lo, hi, self._zeros, self._zeros
            return
        if person in self._known_set:
            if len(self.known)==2:
                yield lo, hi, self._neg_half, self._zeros
            else:
                for l,u,ok in self.coverage_parts(chrom,lo,hi):
                    yield l, u, self._neg_half if ok else self._zeros, self._zeros
            return
        raw = self._kid_raw[k]
        if len(self.known)==2:
            yield lo,hi,raw,raw
        elif not self.known:
            yield from self.untyped_parts(k, raw, chrom, lo, hi)
        else:
            for l,u,ok in self.coverage_parts(chrom,lo,hi):
                if ok:
                    for a,b,h in self.origins[person,self.known[0],chrom].clips(l,u):
                        if side == h:
                            yield a, b, raw, raw
                        else:
                            yield from self.untyped_parts(k, raw, chrom, a, b)
                else:
                    yield from self.untyped_parts(k, raw, chrom, l, u)



def family_input(args,masks,genome,origins,qc, *, allow_empty=False):
    typed = {r["id"] for r in records(args.genotyped, ["id"])}
    byfam, parentdata, parentof, childmap = defaultdict(list), {}, {}, {}
    for r in records(args.pedigree,["family_id","child_id","mother_id","father_id","block_id"]):
        kid,name = r["child_id"], r["family_id"]
        parents=tuple(v for v in (r["mother_id"],r["father_id"]) if v not in MISSING)
        meta=(r["mother_id"],r["father_id"],r["block_id"])
        if kid in childmap or name in parentdata and parentdata[name]!=meta:
            raise ValueError("duplicate child, inconsistent parent IDs or inconsistent block ID")
        if kid not in typed or kid in parents or len(set(parents)) != len(parents):
            raise ValueError("check proband genotype membership and biological parent IDs")
        if not name or not kid or r["block_id"] in MISSING:
            raise ValueError("family, child and independent pedigree block IDs are required")
        byfam[name].append(kid)
        parentdata[name]=meta
        parentof[kid]=parents
        childmap[kid]=name

    # Detect all direct-lineage comparisons available in the supplied genealogy.
    ancestors={}
    def lineage(kid, visiting):
        if kid in ancestors:
            return ancestors[kid]
        if kid in visiting:
            raise ValueError("pedigree contains a directed cycle")
        acc=set(parentof.get(kid,()))
        for p in parentof.get(kid,()):
            acc.update(lineage(p,visiting|{kid}))
        ancestors[kid]=acc
        return acc
    for k in parentof:
        lineage(k,set())
    families=[]
    for name,kids in byfam.items():
        m,f,block=parentdata[name]
        pp=tuple(v for v in (m,f) if v not in MISSING)
        fam=Family(name,kids,pp,block,[v for v in pp if v in typed],origins,masks,genome,args.origin_policy)
        if fam.origin_fraction < 1-1e-10:
            qc["families_incomplete_origin"]+=1
            if fam.known:
                qc["families_using_partial_origin"]+=1
        if sum(p in typed for p in pp)==1:
            qc["one_parent_origin_fractions"].append(fam.origin_fraction)
        if not fam.known and len(kids)<2:
            qc["singletons_without_informative_relative"]+=1
            continue
        if len(kids)>1 and len(pp)<2:
            qc["sibships_verified_by_family_id_only"]+=1
        fam.ancestor_ids=set().union(*(ancestors[k] for k in kids))
        families.append(fam)
        qc["families_"+fam.mode]+=1
    if not families and not allow_empty:
        raise ValueError("no eligible family")
    nodes=defaultdict(list)
    for i,f in enumerate(families):
        for p in (*f.kids,*f.known):
            nodes[p].append(i)
    return families,nodes


def split_sibship_coverage(families):
    """Report what part of one-parent sibships actually used separate origins."""
    homes = [family for family in families if len(family.kids) >= 2
             and family.n_typed_parents == 1]
    children = sum(len(family.kids) for family in homes)
    supported = [family for family in homes if family.known]
    supported_child_fraction = sum(
        len(family.kids) * family.origin_fraction for family in supported
    ) / children if children else None
    return dict(families=len(homes), genotyped_children=children,
                families_with_any_split=len(supported),
                fraction_of_child_map_split=supported_child_fraction)


def ingest_segments(con, path, masks, nodes, qc, calibration=False, digest=None, origin_columns=()):
    con.execute("CREATE TABLE segments (p INTEGER,h INTEGER,t INTEGER,k INTEGER,c TEXT,a REAL,b REAL)")
    # Map long cohort IDs to compact integer keys for the disk sort/index.
    ids=sorted(nodes)
    ix={person:i for i,person in enumerate(ids)}
    buffer=[]
    for row in records(path,["id1","hap1","id2","hap2","chrom","start_cm","end_cm"],digest):
        qc["segment_rows_read"]+=1
        i,j,c=row["id1"],row["id2"],row["chrom"]
        if i not in nodes or j not in nodes or c not in masks or i==j:
            continue
        h,k=hap(row["hap1"]),hap(row["hap2"])
        if i>j: i,j,h,k=j,i,k,h
        lo,hi=interval(row)
        for a,b,_ in masks[c].clips(lo,hi):
            buffer.append((ix[i],h,ix[j],k,c,a,b))
        if len(buffer)>=50000:
            con.executemany("INSERT INTO segments VALUES (?,?,?,?,?,?,?)",buffer)
            buffer.clear()
    con.executemany("INSERT INTO segments VALUES (?,?,?,?,?,?,?)",buffer)
    con.execute("CREATE INDEX seg_idx ON segments(p,t,c,h,k,a,b)")
    extra=",par REAL,cp REAL,cp1 REAL" if calibration else ""
    extra += "".join(","+key+" REAL" for key in origin_columns)
    con.execute("CREATE TABLE xrel(f INTEGER,g INTEGER,i INTEGER,j INTEGER,q REAL,r REAL"+extra+
                ",PRIMARY KEY(f,g,i,j)) WITHOUT ROWID")


def merged_segments(con,nodes):
    ids=sorted(nodes)
    rows=con.execute("SELECT p,h,t,k,c,a,b FROM segments ORDER BY p,t,c,h,k,a,b")
    for key,group in itertools.groupby(rows,lambda r:r[:5]):
        p,h,t,k,c=key
        converted=(ids[p],h,ids[t],k,c)
        left=right=None
        for *_,a,b in group:
            if left is None: left,right=a,b
            elif a<=right: right=max(right,b)
            else:
                yield (*converted,left,right)
                left,right=a,b
        yield (*converted,left,right)


def diploid_interval_sums(events,genome):
    count,ibd2=0.,0.
    active=set()
    previous=None
    valid=True
    for point in sorted(events):
        if previous is not None and active:
            d=(point-previous)/genome
            count+=d*len(active)/2
            ibd2+=d*(len(active)==2)
            valid &= (len(active)<=2 and len({v[0] for v in active})==len(active)
                      and len({v[1] for v in active})==len(active))
        for flag,h,k in sorted(events[point]):
            if flag==-1: active.discard((h,k))
            else: active.add((h,k))
        previous=point
    return np.array([count,ibd2]),valid


def accumulate(con,families,nodes,genome,elig,qc,calibration=False,trio_kin=None,within_from_segments=True,origin_maps=None,retain_sibling_kinship=False):
    buffer={}
    sib=defaultdict(lambda:np.zeros(2))
    invalid=set()
    trio_members={k for f in families if len(f.known)==2 for k in (*f.kids,*f.known)}
    # Offspring transmissions exclude some pairs (e.g. overlapping families).
    # Their raw sharing is still required by the sibling-contrast covariance.
    child_home = ({kid: i for i, f in enumerate(families) if len(f.kids) > 1
                   for kid in f.kids if kid in elig} if retain_sibling_kinship else {})
    nbase=5 if calibration else 2
    cols=["q","r","par","cp","cp1"][:nbase]
    if origin_maps is not None:
        from .rdr_origins import ORIGIN_COLUMNS, score_parts
        cols.extend(ORIGIN_COLUMNS)
    nval=len(cols)
    active=[[(i,elig[kid]) for i,kid in enumerate(f.kids) if kid in elig] for f in families]
    query=("INSERT INTO xrel VALUES ("+",".join(["?"]*(4+nval))+") ON CONFLICT(f,g,i,j) "
           "DO UPDATE SET "+",".join(k+"="+k+"+excluded."+k for k in cols))
    def flush():
        con.executemany(query,((*key,*val) for key,val in buffer.items()))
        buffer.clear()
    # Group by individual pair/chromosome, so endpoint sweep memory is
    # bounded by this diploid pair's intervals on one chromosome.
    stream=merged_segments(con,nodes)
    for (person,other,chrom),local in itertools.groupby(stream,lambda s:(s[0],s[2],s[4])):
        events=defaultdict(list)
        routes=[]
        siblings=False
        for a in nodes[person]:
            for b in nodes[other]:
                A,B=families[a],families[b]
                if a==b:
                    siblings|=(within_from_segments and person in A.kids and other in A.kids
                               and person in elig and other in elig)
                    continue
                if not active[a] or not active[b] or A.members & B.members:
                    continue
                if A.ancestor_ids.intersection(B.kids) or B.ancestor_ids.intersection(A.kids):
                    continue
                reverse = (len(A.known), A.name) > (len(B.known), B.name) if origin_maps is not None else False
                routes.append((a,b,A,B,reverse))
        in_trios=trio_kin is not None and person in trio_members and other in trio_members
        extra = None
        if person in child_home and other in child_home:
            a, b = child_home[person], child_home[other]
            if a != b and not any(p == a and t == b for p, t, *_ in routes):
                i, j = elig[person], elig[other]
                extra = (a,b,i,j) if a < b else (b,a,j,i)
        trio_length=0.
        for _,h,_,k,_,lo,hi in local:
            if in_trios or extra is not None:
                trio_length+=hi-lo
            qc["unique_masked_hap_segments"]+=1
            if siblings:
                events[lo].append((1,h,k)); events[hi].append((-1,h,k))
            for a,b,A,B,reverse in routes:
                ma=.5 if person in A.parents else 0.
                mb=.5 if other in B.parents else 0.
                for l,u,za,ra in A.coeff(person,h,chrom,lo,hi):
                    for ll,uu,zb,rb in B.coeff(other,k,chrom,l,u):
                        scale=(uu-ll)/(2*genome)
                        if origin_maps is not None:
                            parts = score_parts(origin_maps[A.name],origin_maps[B.name],
                                                person,other,h,k,chrom,ll,uu,reverse)
                        for i,ix in active[a]:
                            for j,jx in active[b]:
                                q,r=za[i]*zb[j]*scale,ra[i]*rb[j]*scale
                                par=ma*mb*scale if calibration else 0.
                                cp=(ra[i]*mb+ma*rb[j])*scale if calibration else 0.
                                if q==0 and r==0 and par==0 and cp==0: continue
                                key=(a,b,ix,jx) if a<b else (b,a,jx,ix)
                                val=buffer.setdefault(key,[0.]*nval)
                                val[0]+=q; val[1]+=r
                                if calibration:
                                    val[2]+=par; val[3]+=cp
                                    val[4]+=(ra[i]*mb if a<b else ma*rb[j])*scale
                                if origin_maps is not None and q:
                                    for channel,fraction in parts:
                                        val[nbase+channel] += q*fraction
            if len(buffer)>50000: flush()
        if extra is not None:
            buffer.setdefault(extra,[0.]*nval)[1] += trio_length/(2*genome)
        if in_trios:
            if hasattr(trio_kin, "add"):
                trio_kin.add(person, other, trio_length/(2*genome))
            else:
                trio_kin[person,other]+=trio_length/(2*genome)
        if events:
            value,ok=diploid_interval_sums(events,genome)
            sib[person,other]+=value
            if not ok: invalid.add((person,other))
    flush()
    for key in invalid:
        sib[key][1]=np.nan
    if within_from_segments:
        qc["within_dyads_incompatible_outbred_call"]=len(invalid)
    return sib


def write_tsv(path, rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],delimiter="\t")
        writer.writeheader()
        for r in rows:
            writer.writerow({k:("NA" if isinstance(v,(float,np.floating)) and not np.isfinite(v) else v)
                             for k,v in r.items()})
