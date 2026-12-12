"""A partial-regression RDR moment on measured complete-trio offspring."""
from collections import defaultdict
import numpy as np
from scipy import sparse

from . import rdr_hbd


class PairStore:
    """Persist diploid sharing among members of complete families.

    A highly connected sample can have many millions of nonzero pairs.
    Accumulate in the same disk-backed scratch database as the cross scores.
    The member ordering matches trio_members in the published design.
    """
    def __init__(self, con, families):
        self.db = con
        members = sorted({s for f in families if len(f.known) == 2 for s in (*f.kids, *f.known)})
        self.index = {s: i for i, s in enumerate(members)}
        self.buffer = {}
        con.execute("CREATE TABLE trio_raw(i INTEGER,j INTEGER,r REAL,PRIMARY KEY(i,j)) WITHOUT ROWID")

    def add(self, a, b, value):
        key = self.index[a], self.index[b]
        self.buffer[key] = self.buffer.get(key, 0.) + value
        if len(self.buffer) >= 32768:
            self.flush()

    def flush(self):
        self.db.executemany("INSERT INTO trio_raw VALUES(?,?,?) ON CONFLICT(i,j) "
                            "DO UPDATE SET r=r+excluded.r",
                            ((a, b, r) for (a,b),r in self.buffer.items()))
        self.buffer.clear()

    def replace(self, dest, pair, value):
        """The chromosome-sorted scratch database is now attached as raw."""
        a, b = (self.index[p] for p in pair)
        prev = dest.execute("SELECT r FROM raw.trio_raw WHERE i=? AND j=?", (a,b)).fetchone()
        dest.execute("INSERT OR REPLACE INTO raw.trio_raw VALUES(?,?,?)", (a,b,value))
        return 0. if prev is None else prev[0]


def _kinship(con, f):
    """Avoid a Python tuple and Python integers for every stored pair."""
    n = len(f)
    count = con.execute("SELECT count(*) FROM trio_kin").fetchone()[0]
    if not count:
        return sparse.diags(1+f, shape=(n,n), format="csr") if n else sparse.csr_matrix((0,0))
    dtype = np.int64 if max(n,2*count+n) > np.iinfo(np.int32).max else np.int32
    i = np.empty(count, dtype)
    j = np.empty(count, dtype)
    r = np.empty(count, float)
    cur = con.execute("SELECT i,j,r FROM trio_kin")
    lo = 0
    while rows := cur.fetchmany(32768):
        stop = lo+len(rows)
        i[lo:stop],j[lo:stop],r[lo:stop] = np.asarray(rows).T
        lo = stop
    if lo != count:
        raise ValueError("Incomplete trio kinship records")
    cross = sparse.coo_matrix((r,(i,j)),shape=(n,n)).tocsr()
    del i,j,r
    return cross+cross.T+sparse.diags(1+f)


def store(dest, families, index, kin, masks, genome, hbd, *, segment_overrides=None):
    trios = [f for f in families if len(f.known) == 2]
    members = sorted({j for f in trios for j in (*f.kids, *f.known)})
    loc = {s: i for i, s in enumerate(members)}
    fractions = rdr_hbd.load_hbd(hbd, loc, masks, genome)[1] if hbd else {}
    dest.execute("CREATE TABLE trio_members(k INTEGER PRIMARY KEY,id TEXT,f REAL)")
    dest.executemany("INSERT INTO trio_members VALUES(?,?,?)",
                     ((j, s, fractions.get(j, 0.)) for s,j in loc.items()))
    # The likelihood uses sibling-state IBD for siblings. Preserve the raw
    # segment values needed to audit the independent between-family score.
    if segment_overrides is not None:
        dest.execute("CREATE TABLE trio_segment_overrides(i INTEGER,j INTEGER,r REAL)")
        dest.executemany("INSERT INTO trio_segment_overrides VALUES(?,?,?)",
                         ((loc[a], loc[b], r) for (a,b),r in segment_overrides.items()))
    dest.execute("CREATE TABLE trio_offspring(person INTEGER PRIMARY KEY,k INTEGER,p INTEGER,m INTEGER)")
    dest.executemany("INSERT INTO trio_offspring VALUES(?,?,?,?)",
                     ((index[s], loc[s], loc[f.known[0]], loc[f.known[1]]) for f in trios for s in f.kids))
    dest.execute("CREATE TABLE trio_lineage(i INTEGER,j INTEGER,PRIMARY KEY(i,j))")
    dest.executemany("INSERT INTO trio_lineage VALUES(?,?)",
                     (tuple(sorted((index[s], index[t]))) for f in trios for s in f.kids
                      for t in f.ancestor_ids if t in loc and t in index))
    dest.execute("CREATE TABLE trio_kin(i INTEGER,j INTEGER,r REAL)")
    if isinstance(kin, PairStore):
        if loc != kin.index or kin.buffer:
            raise ValueError("Trio scratch roster changed or writes are pending")
        dest.execute("INSERT INTO trio_kin SELECT i,j,r FROM raw.trio_raw")
    else:
        dest.executemany("INSERT INTO trio_kin VALUES(?,?,?)", ((loc[a],loc[b],r) for (a,b),r in kin.items()))


class Kernels:
    def __init__(self, con):
        rows = con.execute("SELECT person,k,p,m FROM trio_offspring ORDER BY person").fetchall()
        self.people = np.array([r[0] for r in rows], dtype=int)
        f = np.array([r[0] for r in con.execute("SELECT f FROM trio_members ORDER BY k")])
        k = _kinship(con, f)
        self.excluded = defaultdict(set)
        for i,j in con.execute("SELECT i,j FROM trio_lineage"):
            self.excluded[i].add(j)
        # Expand kinship and common-member exclusions before dropping
        # unphenotyped children. RDR itself still uses its own lineage mask.
        from .rdr_power.trio_score import blocked_pairs
        self.between_excluded = blocked_pairs(rows, self.excluded)
        if len(rows):
            _, child, mother, father = np.array(rows).T
            self.r = k[child,:][:,child].tocsr()
            self.b = ((k[mother,:][:,mother] + k[mother,:][:,father] +
                       k[father,:][:,mother] + k[father,:][:,father]) * .25).tocsr()
            cm = (k[child,:][:,mother] + k[child,:][:,father])*.5
            self.c = (cm+cm.T).tocsr()

    def pairs(self, observed):
        selected = np.flatnonzero(observed[self.people])
        for lo in range(0,len(selected),64):
            rows = selected[lo:lo+64]
            # Include every measured off-diagonal pair, even when all three
            # covariances are zero. Avoid an n-trio squared dense allocation.
            a,b = np.nonzero(rows[:,None] < selected[None,:])
            if not len(a):
                continue
            i,j = self.people[rows[a]],self.people[selected[b]]
            if self.excluded:
                keep = np.fromiter((y not in self.excluded.get(x,()) for x,y in zip(i,j)),bool,len(i))
                i,j,a,b=i[keep],j[keep],a[keep],b[keep]
            r,m,c=(k[rows,:][:,selected].toarray()[a,b] for k in (self.r,self.b,self.c))
            yield i,j,r,np.column_stack((np.ones(len(r)),m,c))


def score(kernels, observed, x, residual, block, nb):
    """Compute FWL residuals, with the regression nuisance and mean-fit influence."""
    empty=(np.empty(0,np.int64),np.empty((0,2)),np.zeros(x.shape[1]),0)
    if kernels is None or len(kernels.people)<3:
        return empty
    gram=np.zeros((3,3)); rhs=np.zeros((3,2)); n=0
    for i,j,r,z in kernels.pairs(observed):
        gram+=z.T@z
        rhs+=z.T@np.column_stack((r,residual[i]*residual[j]))
        n+=len(i)
    if n<4:
        return empty
    coef=np.linalg.lstsq(gram,rhs,rcond=1e-12)[0]
    by_edge={}; grad=np.zeros(x.shape[1])
    for i,j,r,z in kernels.pairs(observed):
        zr=r-z@coef[:,0]
        yr=residual[i]*residual[j]-z@coef[:,1]
        edge=np.minimum(block[i],block[j])*nb+np.maximum(block[i],block[j])
        keys,rev=np.unique(edge,return_inverse=True)
        sums=np.column_stack((np.bincount(rev,weights=zr*yr),np.bincount(rev,weights=zr*zr)))
        for k,v in zip(keys,sums):
            if k in by_edge: by_edge[k]+=v
            else: by_edge[k]=v
        grad-=((zr*residual[j])@x[i]+(zr*residual[i])@x[j])
    keys=np.array(sorted(by_edge),dtype=np.int64)
    return keys,np.array([by_edge[k] for k in keys]).reshape(-1,2),grad,n


def from_npz(path,design):
    """Read externally measured, person-aligned, complete-trio R, B and C matrices."""
    out=object.__new__(Kernels)
    with np.load(path,allow_pickle=False) as z:
        fields=set(z.files)
        name=next((n for n in ("ids","id","child_ids","children") if n in fields),None)
        if name is None: raise ValueError("trio GRMs require ids and symmetric R, B, C")
        ids=z[name].astype(str)
        ix={v:j for j,v in enumerate(design.ids)}
        if ids.ndim!=1 or len(set(ids))!=len(ids) or any(s not in ix for s in ids):
            raise ValueError("trio matrix IDs must be unique eligible children in the design")
        order=np.argsort([ix[v] for v in ids])
        out.people=np.array([ix[v] for v in ids[order]],int)
        import sqlite3
        with sqlite3.connect(design.path.resolve().as_uri()+"?mode=ro",uri=True) as con:
            allowed={v[0] for v in con.execute("SELECT person FROM people WHERE mode='trio'")}
        if set(out.people)!=allowed:
            raise ValueError("trio matrix IDs must cover exactly the complete-trio children")
        for name in ("r","b","c"):
            key=name.upper() if name.upper() in fields else name
            a=z[key]
            if a.shape!=(len(ids),len(ids)) or not np.isfinite(a).all() or not np.allclose(a,a.T,rtol=1e-7,atol=1e-10):
                raise ValueError("trio matrices must be complete, finite and symmetric")
            setattr(out,name,sparse.csr_matrix(a[np.ix_(order,order)]))
        if design.trios is not None:
            out.excluded=design.trios.excluded
            out.between_excluded=getattr(design.trios,'between_excluded',None)
        elif "excluded_pairs" in fields:
            out.excluded=defaultdict(set)
            for a,b in z["excluded_pairs"].astype(str):
                i,j=sorted((ix[a],ix[b]));out.excluded[i].add(j)
        else:
            # Legacy caches do not store the pedigree's directed ancestor pairs.
            # Explicitly attest the exclusion set, even when empty.
            raise ValueError("older design needs excluded_pairs in the trio NPZ (empty for a single birth generation)")
    return out
