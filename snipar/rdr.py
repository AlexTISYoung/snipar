"""Genotype design and observed-segregation estimating equations for quantitative traits.

Cross-family instruments use only typed full siblings, and/or observed parental
transmissions. The genotype design is computed once, independently of phenotype.
"""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
import json
import hashlib
import os
from pathlib import Path
import sqlite3
import tempfile

import numpy as np

from snipar import rdr_inputs

from . import rdr_ibd as ibd
from . import rdr_hbd, rdr_trios, rdr_origins, rdr_blocks

LABELS = ibd.LABELS
N = len(LABELS)
JOINT_LABELS = LABELS + ["within_sum","trio_rdr"]
SCHEMA = 1
TOL = 1e-16
BATCH = 65536
MISSING = {"", ".", "NA", "N/A", "nan", "NaN"}
CROSS_SELECT = "SELECT i,j,channel,q,r,edge FROM cross_pairs ORDER BY rowid"


def _reference(pedigree, genotyped):
    """All structurally eligible measured children may define the phenotype scale."""
    typed = set(rdr_inputs.participant_ids(genotyped))
    homes = defaultdict(list)
    for r in rdr_inputs.pedigree_rows(pedigree, typed=typed):
        homes[r["family_id"]].append(r)
    roster = []
    for home, children in homes.items():
        if home in ibd.MISSING:
            raise ValueError("a verified nuclear-family ID is required")
        first = children[0]
        parents = [first[p] for p in ("mother_id", "father_id") if first[p] not in ibd.MISSING]
        available = sum(p in typed for p in parents)
        if available or len(children) > 1:
            for child in children:
                roster.append((child["child_id"], first["block_id"], home, ibd.CLASSES[available]))
    return sorted(roster)


def _origin_cache_policy(args, families, roster):
    """Plan the optional transmission columns before reading IBD segments.

    A partially phased family counts as a duo only if family_input retained
    the typed side under the chosen origin policy. The phenotype reference
    roster also includes children whose phase supplies no usable transmission.
    """
    from .rdr_power.policy import DUO_THRESHOLD

    requested = getattr(args, "origin_resolved", None)
    duos = sum(len(f.kids) for f in families if f.mode == "duo")
    fraction = duos / len(roster)
    if requested is not None:
        enabled, reason = requested, "explicit_request"
    elif getattr(args, "copy_reference", False):
        enabled, reason = False, "copy_reference"
    elif not duos:
        enabled, reason = False, "no_usable_duos"
    elif fraction < DUO_THRESHOLD:
        enabled, reason = False, "below_duo_threshold"
    elif len(families) < 2:
        enabled, reason = False, "no_between_family_comparison"
    else:
        enabled, reason = True, "duo_threshold_met"
    return dict(request="auto" if requested is None else ("on" if requested else "off"),
                enabled=enabled, reason=reason, effective_duo_offspring=duos,
                reference_offspring=len(roster), fraction=fraction, threshold=DUO_THRESHOLD)


def build_design(args):
    """Build an immutable SQLite cache. Publish via an atomic link to a new path."""
    out = Path(args.out)
    if out.exists():
        raise FileExistsError(f"choose a new design path: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    sibling_states = getattr(args, "sibling_states", None)
    from .rdr_sibling_hbd import is_summary
    posterior_siblings = is_summary(sibling_states)
    if posterior_siblings and getattr(args,"copy_reference",False):
        raise ValueError("--copy-reference requires local transmission states, not sibling-hbd summaries")
    if sibling_states and not posterior_siblings and not getattr(args, "hbd", None):
        raise ValueError("--sibling-states requires measured --hbd on the same mask")
    segments_digest = hashlib.sha256() if sibling_states else None
    cache_contrasts = bool(getattr(args, 'hbd', None)) or posterior_siblings
    qc = defaultdict(int)
    qc["one_parent_origin_fractions"] = []
    mask, length, origins = ibd.mask_and_origins(args.mask, args.origins)
    origin_maps = None
    labels = getattr(args, "origin_labels", None)
    if labels:
        # Direct labels also supply typed-side calls for the pooled analysis.
        origin_maps = rdr_origins.prepare(args.pedigree, mask, origins, labels,
                                          typed=set(rdr_inputs.participant_ids(args.genotyped)))
    families, nodes = ibd.family_input(args, mask, length, origins, qc, allow_empty=True)
    if getattr(args, "copy_reference", False):
        from .rdr_copies import configure
        configure(families, args, mask, qc)
    roster = _reference(args.pedigree, args.genotyped)
    if not roster:
        raise ValueError("no genotyped child has an observed sibling or biological parent")
    qc["origin_cache_policy"] = _origin_cache_policy(args, families, roster)
    resolve = qc["origin_cache_policy"]["enabled"]
    if resolve and origin_maps is None:
        origin_maps = rdr_origins.prepare(args.pedigree, mask, origins,
                                          typed=set(rdr_inputs.participant_ids(args.genotyped)))
    if not resolve:
        origin_maps = None
    if posterior_siblings and not getattr(args,"hbd",None):
        from collections import Counter
        sizes = Counter(row[2] for row in roster)
        covered = {row[0] for row in roster if sizes[row[2]]>1}
        if any(iid not in covered for iid in rdr_inputs.participant_ids(args.genotyped)):
            raise ValueError("Supply --hbd for genotyped people without a sibling in the native HBD analysis")
    ix = {row[0]: j for j, row in enumerate(roster)}
    block_names = sorted({row[1] for row in roster})
    block_ix = {name:i for i,name in enumerate(block_names)}
    fam_modes = {f.name:f.mode for f in families}
    # ix refers to the structural roster, even where a duo has zero phase support.
    with tempfile.TemporaryDirectory(dir=args.tmpdir, prefix="rdr-shares-") as scratch:
        scratch_path = Path(scratch)/"accumulate.sqlite"
        with sqlite3.connect(scratch_path) as con:
            con.execute("PRAGMA temp_store=FILE")
            ibd.ingest_segments(con, args.segments, mask, nodes, qc, digest=segments_digest,
                                origin_columns=rdr_origins.ORIGIN_COLUMNS if resolve else ())
            trio_kin = rdr_trios.PairStore(con, families)
            sib = ibd.accumulate(con, families, nodes, length, ix, qc, trio_kin=trio_kin,
                                 within_from_segments=sibling_states is None, origin_maps=origin_maps,
                                 retain_sibling_kinship=cache_contrasts)
            trio_kin.flush()
            con.commit()
        with tempfile.TemporaryDirectory(dir=out.parent, prefix=".rdr-design-") as stage:
            publish = Path(stage)/"design.sqlite"
            with sqlite3.connect(publish) as dest:
                dest.execute("ATTACH DATABASE ? AS raw", (str(scratch_path),))
                dest.execute("CREATE TABLE people(person INTEGER PRIMARY KEY,id TEXT UNIQUE,block TEXT, family TEXT,mode TEXT, block_num INTEGER,effective_mode TEXT)")
                dest.executemany("INSERT INTO people VALUES(?,?,?,?,?,?,?)",
                                 ((j, who, block, home, mode, block_ix[block],fam_modes.get(home,"none"))
                                  for j,(who,block,home,mode) in enumerate(roster)))
                dest.execute("CREATE TEMP TABLE homes(f INTEGER PRIMARY KEY,mode INTEGER,nkids INTEGER)")
                dest.executemany("INSERT INTO homes VALUES(?,?,?)",
                                 ((i,ibd.CLASSES.index(f.mode),len(f.kids)) for i,f in enumerate(families)))
                dest.execute("CREATE TEMP TABLE categories(ma INTEGER,mb INTEGER,channel INTEGER,PRIMARY KEY(ma,mb))")
                dest.executemany("INSERT INTO categories VALUES(?,?,?)",
                                 ((i,j,ibd.COMPONENT[tuple(sorted((a,b)))]) for i,a in enumerate(ibd.CLASSES)
                                  for j,b in enumerate(ibd.CLASSES)))
                query = """SELECT x.i,x.j,c.channel,x.q,x.r,
                    MIN(a.block_num,b.block_num)*?+MAX(a.block_num,b.block_num) AS edge
                    FROM raw.xrel AS x JOIN people a ON a.person=x.i JOIN people b ON b.person=x.j
                    JOIN homes f ON f.f=x.f JOIN homes g ON g.f=x.g
                    JOIN categories c ON c.ma=f.mode AND c.mb=g.mode
                    WHERE ABS(x.q)>? ORDER BY edge,x.f,x.g,x.i,x.j"""
                parameters = (len(block_names), TOL)
                from .rdr_compute import pair_storage
                packed = pair_storage(dest, getattr(args, "pack_pairs", None), rdr_blocks.BATCH)
                if packed:
                    pair_count = rdr_blocks.save(dest, dest.execute(query, parameters), len(roster))
                else:
                    dest.execute("CREATE TABLE cross_pairs AS "+query, parameters)
                    pair_count = dest.execute("SELECT count(*) FROM cross_pairs").fetchone()[0]
                qc["cross_order"] = "block_family_pair"
                if cache_contrasts:
                    # Complement of cross_pairs among sibships. Include zero-Q
                    # and excluded family pairs in K only. Neither enters Q.
                    dest.execute("""CREATE TABLE contrast_extra AS
                        SELECT x.i,x.j,x.r FROM raw.xrel x
                        JOIN homes f ON f.f=x.f JOIN homes g ON g.f=x.g
                        WHERE abs(x.q)<=? AND x.r>0 AND f.nkids>1 AND g.nkids>1""",(TOL,))
                    qc["contrast_extra_pairs"] = dest.execute("SELECT count(*) FROM contrast_extra").fetchone()[0]
                    qc["sibling_contrast_cache"] = 1
                if resolve:
                    rdr_origins.publish(dest, len(block_names), TOL, qc)
                dest.execute("CREATE TABLE sib_pairs(i INTEGER,j INTEGER,r REAL,ibd2 REAL,coherent INTEGER)")
                def sibling_rows():
                    for f in families:
                        for a,b in combinations(f.kids,2):
                            value = sib.get(tuple(sorted((a,b))),(0.,0.))
                            if value is not None:
                                yield ix[a],ix[b],float(value[0]),float(value[1]),int(np.isfinite(value[1]))
                if not sibling_states:
                    dest.executemany("INSERT INTO sib_pairs VALUES(?,?,?,?,?)",sibling_rows())
                coverage = qc.pop("one_parent_origin_fractions")
                qc["one_parent_sibship_split"] = ibd.split_sibship_coverage(families)
                qc.update(schema=rdr_blocks.SCHEMA if packed else SCHEMA,joint_design_version=1, people=len(roster), blocks=len(block_names),
                          nuclear_families=len({row[2] for row in roster}), mask_cm=length,
                          origin_policy=args.origin_policy,
                          mean_duo_origin_coverage=float(np.mean(coverage)) if coverage else None,
                          cross_pairs=pair_count,
                          sib_pairs=dest.execute("SELECT count(*) FROM sib_pairs").fetchone()[0])
                qc["mask_signature"]=rdr_hbd.mask_signature(mask)
                qc["within_predictor"]="r"
                if sibling_states:
                    qc["segments_signature"] = segments_digest.hexdigest()
                    qc["genotyped_signature"] = ibd.roster_signature(
                        rdr_inputs.participant_ids(args.genotyped))
                if cache_contrasts:
                    rdr_hbd.update_siblings(dest,args.segments,getattr(args,"hbd",None),mask,length,qc,scratch,sibling_states)
                original_segments = {}
                if sibling_states:
                    # Siblings can also occur as parents of children in other trios.
                    members = {s for f in families if len(f.known)==2 for s in (*f.kids,*f.known)}
                    for a,b,r in dest.execute("""SELECT l.id,t.id,s.r FROM sib_pairs s
                              JOIN people l ON s.i=l.person JOIN people t ON s.j=t.person"""):
                        if a in members and b in members:
                            pair = tuple(sorted((a,b)))
                            original_segments[pair] = trio_kin.replace(dest, pair, r)
                rdr_trios.store(dest,families,ix,trio_kin,mask,length,getattr(args,"hbd",None),
                                segment_overrides=original_segments)
                if posterior_siblings:
                    # An offspring can also be a parent in another trio.
                    dest.execute("""UPDATE trio_members SET f=COALESCE((
                        SELECT s.f FROM people p JOIN self_relatedness s ON s.person=p.person
                        WHERE p.id=trio_members.id),f)""")
                qc["trio_sibling_substitutions"] = len(original_segments)
                dest.execute("CREATE TABLE metadata(json TEXT)")
                dest.execute("INSERT INTO metadata VALUES(?)",(json.dumps(dict(qc),allow_nan=False),))
            # Same filesystem. Existing output is never replaced, even in a race.
            os.link(publish,out)
    return dict(qc)


@dataclass
class Design:
    path: Path
    ids: np.ndarray
    blocks: np.ndarray
    block_names: tuple
    sib: tuple
    metadata: dict
    cross: tuple | None
    r_plus: np.ndarray | None = None
    trios: object | None = None

    def chunks(self):
        if self.cross is not None:
            if len(self.cross[0]):
                yield self.cross
            return
        with sqlite3.connect(self.path.resolve().as_uri()+"?mode=ro",uri=True) as con:
            if rdr_blocks.is_packed(self.metadata):
                nb = len(self.block_names)
                for i, j, c, q, r in rdr_blocks.blocks(con, self.metadata):
                    a, b = self.blocks[i], self.blocks[j]
                    edge = np.minimum(a, b)*nb+np.maximum(a, b)
                    yield i, j, c, q, r, edge
                return
            cursor=con.execute(CROSS_SELECT)
            while rows:=cursor.fetchmany(BATCH):
                yield _columns(rows, (int,int,int,float,float,np.int64))


def _columns(rows, types):
    columns = zip(*rows) if rows else [[]]*len(types)
    return tuple(np.asarray(column,dtype=kind) for column,kind in zip(columns,types))


def load_design(path, memory=False, strict_siblings=False):
    path = Path(path)
    with sqlite3.connect(path.resolve().as_uri()+"?mode=ro",uri=True) as con:
        mt = json.loads(con.execute("SELECT json FROM metadata").fetchone()[0])
        if mt.get("schema") not in (SCHEMA, rdr_blocks.SCHEMA):
            raise ValueError("unrecognized segregation design schema")
        roster=con.execute("SELECT id,block_num,block FROM people ORDER BY person").fetchall()
        ids,blocks,tags=_columns(roster,(str,int,str))
        bnames=tuple(sorted(set(tags.tolist())))
        if rdr_blocks.is_packed(mt) and (len(ids) != mt.get('people') or mt.get('cross_order') != rdr_blocks.ORDER):
            raise ValueError('Invalid roster size or order in packed GRDR design')
        predictor="r_self" if mt.get("within_predictor")=="r_minus_mean_hbd" else "r"
        has_coherent=any(v[1]=="coherent" for v in con.execute("PRAGMA table_info(sib_pairs)"))
        where=" WHERE coherent=1" if strict_siblings and has_coherent else ""
        sib=_columns(con.execute(f"SELECT i,j,{predictor},ibd2 FROM sib_pairs"+where).fetchall(),(int,int,float,float))
        r_plus=np.array([r[0] for r in con.execute(f"SELECT 2*r-{predictor} FROM sib_pairs"+where)])
        trios=rdr_trios.Kernels(con) if mt.get("joint_design_version") else None
        cross=None
    design=Design(path,ids,blocks,bnames,sib,mt,cross,r_plus,trios)
    if memory:
        parts = list(design.chunks())
        design.cross = (tuple(np.concatenate(col) for col in zip(*parts)) if parts else
                        _columns([], (int,int,int,float,float,np.int64)))
    return design


def _edge_totals(node,duplicate,keys,values,nb,rdr_edges=None):
    """Add sorted, complete block-dyad vectors to endpoint and duplicate matrices."""
    if len(keys)==0:
        return
    a,b=keys//nb, keys%nb
    np.add.at(node,a,values)
    cross=a!=b
    np.add.at(node,b[cross],values[cross])
    v=values[cross]
    duplicate+=v.T@v
    # The off-diagonal cross-channel/legacy-RDR block-edge product is
    # duplicated at two endpoints, just like a within-channel product.
    if rdr_edges is not None and len(rdr_edges[0]) and len(v):
        joined, other=rdr_edges
        k=keys[cross]
        idx=np.minimum(np.searchsorted(joined,k),len(joined)-1)
        same=joined[idx]==k
        cols=[8,node.shape[1]//2+8]
        product=v[same].T@other[idx[same]]
        duplicate[:,cols]+=product
        duplicate[cols,:]+=product.T


def _collect(design, observed, x, residual, vp, ibd2, denominator, joint=False):
    N=len(JOINT_LABELS) if joint else len(LABELS)
    nb=len(design.block_names)
    nobs=np.count_nonzero(observed)
    stats=np.zeros((2,N))
    gradient=np.zeros((N,x.shape[1]))
    q2=np.zeros(N)
    qr=np.zeros(N)
    count=np.zeros(N,dtype=np.int64)
    support=np.zeros((nb,N))
    node=np.zeros((nb,2*N))
    dup=np.zeros((2*N,2*N))
    rdr_edges=None
    if joint:
        keys,values,grad,npairs=rdr_trios.score(design.trios,observed,x,residual,design.blocks,nb)
        rdr_edges=(keys,values)
        for lo in range(0,len(keys),BATCH):
            k=keys[lo:lo+BATCH]
            mv=values[lo:lo+BATCH]
            rv=np.zeros((len(k),2*N))
            rv[:,[8,N+8]]=mv
            _edge_totals(node,dup,k,rv,nb)
        if len(values):
            stats[:,8]=values.sum(axis=0)
            qr[8]=q2[8]=stats[1,8]
            count[8]=npairs
            support[:,8]=node[:,N+8]
            gradient[8]=grad
    pending_key=None
    pending=np.zeros(2*N)
    for i,j,c,q,r,edge in design.chunks():
        use=observed[i]&observed[j]
        if not use.any():
            continue
        i,j,c,q,r,edge=(v[use] for v in (i,j,c,q,r,edge))
        score=q*residual[i]*residual[j]
        qq=q*q
        dq=q*r
        d=qq if denominator=="q2" else dq
        for a,w in ((stats[0],score),(stats[1],d),(q2,qq),(qr,dq)):
            a+=np.bincount(c,weights=w,minlength=N)
        count+=np.bincount(c,minlength=N)
        for k in range(x.shape[1]):
            w=q*(x[i,k]*residual[j]+x[j,k]*residual[i])
            gradient[:,k]-=np.bincount(c,weights=w,minlength=N)
        a,b=edge//nb,edge%nb
        support+=np.bincount(a*N+c,weights=qq,minlength=nb*N).reshape(nb,N)
        separate=a!=b
        support+=np.bincount(b[separate]*N+c[separate],weights=qq[separate],minlength=nb*N).reshape(nb,N)
        starts=np.r_[0,np.flatnonzero(np.diff(edge))+1]
        keys=edge[starts]
        group=np.repeat(np.arange(len(keys)),np.diff(np.r_[starts,len(edge)]))
        slot=group*N+c
        size=len(keys)*N
        v=np.column_stack((np.bincount(slot,weights=score,minlength=size).reshape(-1,N),
                           np.bincount(slot,weights=d,minlength=size).reshape(-1,N)))
        if pending_key is not None:
            if pending_key == keys[0]:
                v[0]+=pending
            else:
                _edge_totals(node,dup,np.asarray([pending_key]),pending[None,:],nb,rdr_edges)
        _edge_totals(node,dup,keys[:-1],v[:-1],nb,rdr_edges)
        pending_key,pending=keys[-1],v[-1].copy()
    if pending_key is not None:
        _edge_totals(node,dup,np.asarray([pending_key]),pending[None,:],nb,rdr_edges)

    ii,jj,r,d=design.sib
    use=observed[ii]&observed[jj]
    if ibd2:
        use &= np.isfinite(d)
    if use.any():
        plus=design.r_plus[use] if design.r_plus is not None else r[use]
        ii,jj,r,d=(v[use] for v in (ii,jj,r,d))
        z=np.column_stack((np.ones_like(r),d)) if ibd2 else np.ones((len(r),1))
        within=design.blocks[ii]
        for c,sign,predictor in ([(0,-1.,r),(7,1.,plus)] if joint else [(0,-1.,r)]):
            xr=predictor-z@np.linalg.lstsq(z,predictor,rcond=None)[0]
            contrast=residual[ii]+sign*residual[jj]
            u=.5*sign*contrast**2
            ur=u-z@np.linalg.lstsq(z,u,rcond=None)[0]
            sc=xr*ur
            ds=xr*xr
            stats[:,c]=[sc.sum(),ds.sum()]
            qr[c]=q2[c]=ds.sum()
            count[c]=len(ii)
            support[:,c]=np.bincount(within,ds,minlength=nb)
            node[:,c]+=np.bincount(within,sc,minlength=nb)
            node[:,N+c]+=support[:,c]
            gradient[c]=-sign*(xr*contrast)@(x[ii]+sign*x[jj])
    # Blocks containing complete-case individuals define the sampling units.
    active=np.bincount(design.blocks[observed],minlength=nb)>0
    block=design.blocks[observed]
    xx,ee=x[observed],residual[observed]
    beta_if=np.zeros((nb,x.shape[1]))
    np.add.at(beta_if,block,xx*ee[:,None])
    node[:,:N]+=np.linalg.solve(xx.T@xx,beta_if.T).T@gradient.T
    vp_if=np.bincount(block,weights=ee*ee-vp,minlength=nb)/nobs
    node=node[active]
    vp_if=vp_if[active]
    # Cov(D) for the signed first-stage stability diagnostic uses raw D.
    nd=node[:,N:]-node[:,N:].mean(axis=0)
    cf=len(node)/(len(node)-1) if len(node)>1 else 1.
    var_d=cf*(np.einsum("ij,ij->j",nd,nd)-np.diag(dup[N:,N:]))
    var_d=np.where(var_d>0,var_d,cf*np.sum(nd**2,axis=0))
    # The stochastic derivative column for h contains Vp*D and D_total*IF(Vp).
    node[:,N:]=vp*node[:,N:]+np.outer(vp_if,stats[1])
    node-=node.mean(axis=0)
    scale=np.r_[np.ones(N),np.full(N,vp)]
    dup*=np.outer(scale,scale)
    end=node.T@node*cf
    return stats, count, q2,qr,support[active],var_d,(end-cf*dup,end)


def _covariance(polynomials, t, cols):
    N=len(polynomials[0])//2
    def evaluate(mat):
        a=mat[:N,:N]
        b=mat[:N,N:]
        d=mat[N:,N:]
        result=(a-t*(b+b.T)+t*t*d)[np.ix_(cols,cols)]
        return .5*(result+result.T)
    robust,endpoint=map(evaluate,polynomials)
    tol=1e-9*max(1e-30,float(np.diag(endpoint).max()))
    if np.linalg.eigvalsh(robust).min() < -tol:
        return endpoint,True
    return robust,False


def _score_confidence_set(numer, derivative, covariance, cols, z=1.95996398454):
    """Invert a fixed pooled score with the PSD endpoint-only sandwich.

    Its polynomial in h remains defined when the first stage is arbitrarily weak.
    Null endpoints denote unbounded rays; an empty list denotes an empty set.
    """
    N=len(covariance)//2
    m=np.zeros(N)
    m[cols]=1.
    vs=float(m@covariance[:N,:N]@m)
    vsd=float(m@covariance[:N,N:]@m)
    vd=float(m@covariance[N:,N:]@m)
    a=derivative**2-z**2*vd
    b=-2*numer*derivative+2*z**2*vsd
    c=numer**2-z**2*vs
    scale=max(abs(a),abs(b),abs(c),1e-300)
    a,b,c=a/scale,b/scale,c/scale
    if abs(a)<1e-13:
        if abs(b)<1e-13:
            return [[None,None]] if c<=0 else []
        return [[None,-c/b]] if b>0 else [[-c/b,None]]
    disc=b*b-4*a*c
    if disc<0:
        return [[None,None]] if a<0 else []
    root=np.sqrt(disc)
    # Use the companion product to avoid cancellation for a large and a small root.
    t=-.5*(b+np.copysign(root,b))
    r0,r1=sorted((t/a,c/t)) if t!=0 else (-b/(2*a),-b/(2*a))
    return [[float(r0),float(r1)]] if a>0 else [[None,float(r0)],[float(r1),None]]


def fit_arrays(design, y, X=None, *, include_within=True, ibd2=False, denominator="qr",
               min_first_stage_f=10., weights=None):
    """Fit a phenotype aligned to design.ids; X excludes the intercept.

    NaN rows are excluded on a trait-specific basis. When fewer than two
    effective dependence blocks remain, slopes are still returned without SE.
    """
    if ibd2 and design.metadata.get("within_predictor")=="r_minus_mean_hbd":
        raise ValueError("--ibd2 uses the classic outbred-pair model; omit it for observed-HBD adjusted regression")
    if denominator not in {"qr","q2"} or min_first_stage_f<0:
        raise ValueError("choose a supported denominator and nonnegative first-stage threshold")
    if denominator == "q2" and design.metadata.get("copy_reference"):
        raise ValueError("Use the qr denominator with a recovered-copy design")
    if denominator=="q2" and design.metadata.get("families_using_partial_origin",0):
        raise ValueError("partial-origin designs require --denominator qr")
    y=np.asarray(y,dtype=float)
    if y.shape!=(len(design.ids),):
        raise ValueError("outcome vector must be aligned to design.ids")
    if X is None:
        X=np.empty((len(y),0))
    X=np.asarray(X,dtype=float)
    if X.ndim!=2 or X.shape[0]!=len(y):
        raise ValueError("covariates must have one row per design participant")
    observed=np.isfinite(y)&np.isfinite(X).all(axis=1)
    x=np.column_stack((np.ones(len(y)),X))
    xx,yy=x[observed],y[observed]
    if len(yy)<=xx.shape[1]:
        raise ValueError("insufficient complete-case outcomes")
    beta,_,rank,_=np.linalg.lstsq(xx,yy,rcond=None)
    if rank<xx.shape[1]:
        raise ValueError("complete-case fixed-effect design is rank deficient")
    e=np.zeros(len(y))
    e[observed]=yy-xx@beta
    vp=np.mean(e[observed]**2)
    if not np.isfinite(vp) or vp<=0:
        raise ValueError("residual phenotype variance must be positive")
    collected=_collect(design,observed,x,e,vp,ibd2,denominator,joint=include_within)
    return fit_moments(collected,vp,beta,len(yy),include_within,ibd2,denominator,min_first_stage_f,weights)


def fit_moments(collected, vp, beta, n_people, include_within=False, ibd2=False,
                denominator="qr", min_first_stage_f=10., weights=None):
    """Combine affine estimating equations and their full dyadic covariance.

    collected is the return value of _collect in the ordering of LABELS:
    (totals[2,N], count[N], q2[N], qr[N], support[blocks,N], var_d[N],
     (dyad_polynomial[2N,2N], endpoint_polynomial[2N,2N])).
    The polynomials contain the OLS and residual-phenotype-scale adjustments.
    """
    totals,count,q2,qr,support,var_d,poly=collected
    numer,den=totals
    N=len(numer)
    labels=JOINT_LABELS if N==len(JOINT_LABELS) else LABELS
    if len(labels)!=N: raise ValueError("unexpected number of segregation channels")
    nb=len(support)
    incident=(support>0).sum(axis=0)
    fstat=np.divide(den*den,var_d,out=np.full(N,np.inf),where=var_d>0)
    flags=[]
    for j in range(N):
        if q2[j]<=TOL: flag="no_variation"
        elif den[j]<=TOL: flag="nonpositive_derivative"
        elif incident[j]<3: flag="fewer_than_three_incident_blocks"
        elif 1<=j<=6 and denominator=="qr" and fstat[j]<min_first_stage_f: flag="weak_signed_derivative"
        else: flag=""
        flags.append(flag)
    results=[]
    qc=dict(people=int(n_people),block_ids=nb,reference_variance=float(vp),
            fixed_effect_coefficients=beta.tolist(),denominator=denominator,
            within_ibd2_adjusted=ibd2,min_first_stage_f=min_first_stage_f,
            excluded_from_adaptive={labels[j]:f for j,f in enumerate(flags) if f},
            adaptive_status={},pooled_score_confidence_95={},endpoint_covariance_fallback_for=[])
    def estimate(name,cols,coef):
        jac=float(coef@den[cols])
        if abs(jac)<=TOL:
            return None
        h=float(coef@numer[cols]/(vp*jac))
        cv,conservative=_covariance(poly,h,cols)
        if conservative:
            qc["endpoint_covariance_fallback_for"].append(name)
        support_rows=np.any(support[:,cols]>0,axis=1).sum()
        unc=float(np.sqrt(max(0.,coef@cv@coef))/abs(vp*jac)) if support_rows>1 else None
        fractions=coef*den[cols]/jac
        return dict(estimator=name,h2=h,se=unc,additive_variance=float(h*vp),
                    lower_95=h-1.95996398454*unc if unc is not None else None,
                    upper_95=h+1.95996398454*unc if unc is not None else None,
                    weighting=",".join(f"{labels[j]}={v:.8g}" for j,v in zip(cols,fractions)))
    def pooled_optimal(label,requested):
        cols=np.asarray([j for j in requested if q2[j]>TOL],dtype=int)
        if not len(cols):
            qc["adaptive_status"][label]="no informative moment"
            return
        if nb>1 and np.count_nonzero(support[:,cols].sum(axis=1))>1:
            qc["pooled_score_confidence_95"][label]=_score_confidence_set(
                numer[cols].sum(),vp*den[cols].sum(),poly[1],cols)
        pooled=estimate(label+"_pooled",cols,np.ones(len(cols)))
        if pooled:
            results.append(pooled)
        strong=np.asarray([j for j in cols if not flags[j]],dtype=int)
        status=None
        if not len(strong): status="no well-supported signed derivative"
        elif nb<=len(strong)+1: status="too few dependence blocks to estimate weights"
        elif pooled is None: status="pooled derivative vanishes"
        if status:
            qc["adaptive_status"][label]=status
            return
        cv,fallback=_covariance(poly,pooled["h2"],strong)
        if fallback:
            qc["endpoint_covariance_fallback_for"].append(label+"_gmm_weight")
        scale=np.sqrt(np.maximum(0.,np.diag(cv)))
        if np.any(scale<=0):
            qc["adaptive_status"][label]="one or more estimating equations have zero score variance"
            return
        corr=cv/np.outer(scale,scale)
        eig=np.linalg.eigvalsh(corr)
        if eig[0]<=1e-8*eig[-1]:
            qc["adaptive_status"][label]="near-singular estimated score correlation"
            return
        weight=np.linalg.solve(corr,den[strong]/scale)/scale
        fitted=estimate(label+"_gmm",strong,weight)
        if fitted is not None:
            results.append(fitted)
            qc["adaptive_status"][label]="estimated"
        else:
            qc["adaptive_status"][label]="weighted derivative vanishes"

    pooled_optimal("cross",range(1,7))
    if include_within:
        if q2[0]>TOL:
            results.append(estimate("within_only",np.array([0]),np.ones(1)))
        pooled_optimal("augmented",range(7))
        if N==len(JOINT_LABELS):
            pooled_optimal("sibling",[0,7])
            pooled_optimal("existing",[0,7,8])
            pooled_optimal("joint",range(N))
            qc["primary"]=next((r["estimator"] for name in ("joint_gmm","joint_pooled")
                                for r in results if r["estimator"]==name),None)
            if weights is not None:
                if set(weights)-set(labels) or not all(np.isfinite(v) for v in weights.values()):
                    raise ValueError("unknown component or nonfinite fixed coefficient")
                cols=np.array([i for i,label in enumerate(labels) if weights.get(label,0.)!=0.],int)
                if not len(cols) or any(q2[j]<=TOL for j in cols):
                    raise ValueError("fixed coefficients require supported components")
                given=estimate("joint_fixed",cols,np.array([weights[labels[j]] for j in cols]))
                if given is None:
                    raise ValueError("fixed coefficients have zero combined derivative")
                results.append(given)
                qc["primary"]="joint_fixed"
    components=[]
    for j in range(N):
        theta=estimate(labels[j],np.array([j]),np.ones(1)) if abs(den[j])>TOL else None
        components.append(dict(component=labels[j],informative_pairs=int(count[j]),sum_q2=float(q2[j]),
                               sum_q_r=float(qr[j]),incident_blocks=int(incident[j]),
                               max_incident_information_share=float(support[:,j].max()/support[:,j].sum())
                               if q2[j]>TOL else None,first_stage_signal_to_noise_sq=(
                                   float(fstat[j]) if q2[j]>TOL and np.isfinite(fstat[j]) and 1<=j<=6 and denominator=="qr"
                                   else None),adaptive_exclusion=flags[j] or ".",
                               h2=theta["h2"] if theta else None,se=theta["se"] if theta else None))
    qc["cross_primary"]=next((name for name in ("cross_gmm","cross_pooled")
                             if any(v["estimator"]==name for v in results)),None)
    if include_within:
        qc["augmented_primary"]=next((name for name in ("augmented_gmm","augmented_pooled","within_only")
                                      if any(v["estimator"]==name for v in results)),None)
    return results,components,qc


def phenotypes(design,path,trait,covariates, **options):
    if not trait or trait=="id" or len(set(["id",trait,*covariates]))!=2+len(covariates):
        raise ValueError("trait and covariate names must be distinct")
    ids={k:i for i,k in enumerate(design.ids)}
    y=np.full(len(ids),np.nan)
    x=np.full((len(ids),len(covariates)),np.nan)
    seen=set()
    for row in rdr_inputs.outcome_records(path, trait, covariates, **options):
        k=row["id"]
        if k not in ids:
            continue
        if k in seen:
            raise ValueError("duplicate phenotype for ID "+k)
        seen.add(k)
        vals=[row[c] for c in [trait,*covariates]]
        if not any(v in MISSING for v in vals):
            v=list(map(ibd.num,vals))
            y[ids[k]],x[ids[k]]=v[0],v[1:]
    return y,x


def fit_files(args):
    d=load_design(args.design,strict_siblings=getattr(args,"strict_siblings",False))
    if getattr(args,"trio_grms",None):
        d.trios=rdr_trios.from_npz(args.trio_grms,d)
    if not d.metadata.get("joint_design_version") and args.include_within and d.trios is None:
        import warnings
        warnings.warn("Older design: rebuild with design to include complete-trio RDR and all recorded additive sibling relationships. A supplied --trio-grms enables the RDR channel.")
    coefficients=None
    if getattr(args,"weights",None):
        if not args.include_within:
            raise ValueError("--weights requires the joint estimator")
        coefficients={}
        for row in ibd.records(args.weights,["component","coefficient"]):
            if row["component"] in coefficients: raise ValueError("duplicate fixed-weight component")
            coefficients[row["component"]]=ibd.num(row["coefficient"])
    y,x=phenotypes(d,args.phenotypes,args.trait,args.covariates, **rdr_inputs.sample_options(args))
    results,components,qc=fit_arrays(d,y,x,include_within=args.include_within,ibd2=args.ibd2,
                                     denominator=args.denominator,min_first_stage_f=args.min_first_stage_f,weights=coefficients)
    qc.update(trait=args.trait,covariates=args.covariates,design=d.metadata)
    out=Path(args.out)
    out.parent.mkdir(parents=True,exist_ok=True)
    ibd.write_tsv(Path(str(out)+".components.tsv"),components)
    # Leave an explicit empty table if the structural data cannot identify the requested point.
    estimates_path=Path(str(out)+".estimates.tsv")
    if results:
        ibd.write_tsv(estimates_path,results)
    else:
        estimates_path.write_text("estimator\th2\tse\tadditive_variance\tlower_95\tupper_95\tweighting\n")
    Path(str(out)+".qc.json").write_text(json.dumps(qc,indent=2,allow_nan=False)+"\n")
    return results,components,qc
