"""Normalized whole-sibship variance-component score."""
from dataclasses import dataclass
from collections import defaultdict
import sqlite3
import numpy as np
from scipy import sparse

@dataclass
class Quadratic:
    matrix: sparse.csr_matrix
    u: np.ndarray
    theta: np.ndarray
    weights: np.ndarray

    def estimate(self, Y):
        residual = Y - self.u @ Y
        v = np.sum(residual*(self.matrix @ residual), axis=0)
        return v/np.var(Y,axis=0)

    def save(self, path, ids):
        A = self.matrix.tocoo()
        np.savez_compressed(path, ids=np.array(ids,dtype=str), row=A.row, col=A.col, data=A.data,
                            u=self.u, theta=self.theta, component_weights=self.weights)


class SibshipDesign:
    def __init__(self, ids, groups, K):
        self.ids = np.asarray(ids, dtype=str)
        self.groups = []
        grouped = defaultdict(list)
        for family in groups:
            if len(family)>1:
                grouped[len(family)].append(family)
        for k, homes in sorted(grouped.items()):
            ii = np.array(homes)
            R = np.stack([K[x[:,None],x].toarray() for x in ii])
            self.groups.append((ii, np.stack([R,np.ones_like(R),np.broadcast_to(np.eye(k),R.shape)])))
        if not self.groups:
            raise ValueError("No measured sibships of size at least two")

    @classmethod
    def from_sqlite(cls, database, ids):
        pos = {str(k):i for i,k in enumerate(ids)}
        homes = defaultdict(list)
        with sqlite3.connect(database) as db:
            idx = {}
            for person, sample, home in db.execute("SELECT person,id,family FROM people"):
                if sample in pos:
                    idx[person] = pos[sample]
                    homes[home].append(pos[sample])
            d = np.ones(len(ids))
            has_hbd=db.execute("SELECT 1 FROM sqlite_master WHERE name='self_relatedness'").fetchone()
            if has_hbd:
                for person,f in db.execute("SELECT person,f FROM self_relatedness"):
                    if person in idx: d[idx[person]] += f
            r=[];c=[];v=[]
            for a,b,R in db.execute("SELECT i,j,r FROM sib_pairs"):
                if a in idx and b in idx:
                    r.append(idx[a]); c.append(idx[b]); v.append(R)
        K = sparse.coo_matrix((v,(r,c)),shape=(len(ids),len(ids))).tocsr()
        K = K+K.T+sparse.diags(d)
        return cls(ids,homes.values(),K.tocsr())

    @classmethod
    def from_observed(cls, ids, full, K, families):
        sel = {str(k):i for i,k in enumerate(full)}
        take = [sel[str(k)] for k in ids]
        homes=defaultdict(list)
        for i,j in enumerate(take):
            homes[families[j]].append(i)
        return cls(ids,homes.values(),K[take][:,take].tocsr())

    def prepare(self, theta):
        total=0.
        t=np.zeros(3)
        raw=np.zeros((3,3)); correction=np.zeros((3,3))
        u=np.zeros(len(self.ids)); components=[]
        for ii,D in self.groups:
            V=np.einsum("a,agij->gij",theta,D)
            np.linalg.cholesky(V)  # positive-definite working covariance for each home
            W=np.linalg.inv(V)
            A=W @ D @ W
            WD=W @ D
            raw+=np.einsum("agij,bgji->ab",WD,WD)
            w=W.sum(axis=2)
            v=D @ w[...,None]
            t+=np.einsum("gi,agi->a",w,v[...,0])
            correction+=np.einsum("agix,bgix->ab",v,W @ v)
            u[ii]=w
            total+=w.sum()
            components.append((ii,A))
        u/=total
        F=.5*(raw-2*correction/total+np.outer(t,t)/total**2)
        if np.linalg.cond(F)>1e12:
            raise ValueError("The full-sibship covariance components are numerically unidentified")
        inv=np.linalg.inv(F)
        return components,u,.5*inv

    def kernel(self,theta=(.4,.1,.5)):
        theta=np.asarray(theta)
        components,u,weights=self.prepare(theta)
        rows=[];cols=[];values=[]
        for ii,A in components:
            B=np.einsum("a,agij->gij",weights[0],A)
            rows.append(np.broadcast_to(ii[:,:,None],B.shape).ravel())
            cols.append(np.broadcast_to(ii[:,None,:],B.shape).ravel())
            values.append(B.ravel())
        matrix=sparse.coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),
                                 shape=(len(self.ids),len(self.ids))).tocsr()
        return Quadratic(matrix,u,theta,weights[0])
