"""Validate slope weights and exact conditional variance under the two-child model."""
import argparse
import csv
from pathlib import Path

import numpy as np
from thresholds import loadings


def check(folder, out):
    with np.load(folder/"integrated.npz",allow_pickle=False) as data:
        calls,truth,kind=data["hard"],data["truth"],data["kind"]
    x,b=calls[:,:,0],truth[:,:,0]
    assert np.allclose(truth[:,:,2],0) and np.allclose(truth.sum(axis=2),1)
    assert np.allclose(calls.sum(axis=2),1)
    minor=1-truth[:,:2].mean(axis=1).max(axis=1)
    assert np.allclose(minor[kind==0],0)
    assert np.all((minor[kind==1]>=.005-1e-10)&(minor[kind==1]<.05+1e-10))
    assert np.all((minor[kind==2]>=.15-1e-10)&(minor[kind==2]<=.5+1e-10))
    assert np.allclose(b[kind==0],b[kind==0,:1])
    rng=np.random.default_rng(805)
    with (out/"slopes.tsv").open() as f:
        results=list(csv.DictReader(f,delimiter="\t"))
    for beta in [0.,1.]:
        mu=beta*b[:,2:]+.5*b[:,:2].mean(axis=1,keepdims=True)
        tau=1-np.var(mu)
        for design in ["trios","sibs"]:
            w,_,_=loadings(x,design)
            target=next(r for r in results if r["arm"]==folder.name and r["design"]==design
                        and r["method"]=="hard" and r["cutoff"]=="all" and float(r["true_beta"])==beta)
            if design=="trios":
                z=np.column_stack((np.ones(x.size//2),np.repeat(x[:,:2],2,axis=0),x[:,2:].ravel()))
                direct=np.linalg.lstsq(z,mu.ravel(),rcond=None)[0][-1]
            else:
                direct=np.linalg.lstsq(np.diff(x[:,2:],axis=1),np.diff(mu,axis=1),rcond=None)[0][0,0]
            np.testing.assert_allclose(direct,float(target["expected_beta"]),atol=1e-10)
            slopes=[]
            for _ in range(100):
                y=(mu+np.sqrt(tau*.3)*rng.normal(size=(500,len(x),1))
                     +np.sqrt(tau*.7)*rng.normal(size=(500,len(x),2)))
                slopes.extend(np.einsum("ijk,jk->i",y,w))
            sd=float(target["conditional_sd"])
            assert abs(np.mean(slopes)-direct)<.025*sd
            assert abs(np.std(slopes)/sd-1)<.025
            print(design,beta,"mean/SD from formula",round(direct,5),round(sd,5),
                  "observed",round(np.mean(slopes),5),round(np.std(slopes),5))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--folder",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    check(args.folder,args.out)
