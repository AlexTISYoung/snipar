"""Family-only LAI screening, conditional slope bias and noise variance."""
import argparse
import csv
import gzip
import json
from itertools import zip_longest
from pathlib import Path

import numpy as np


GROUPS = ["single","low","higher"]
CUTS = [("all",0.),("positive",1e-12),("0.005",.005),("0.01",.01),
        ("0.02",.02),("0.05",.05),("0.10",.10)]


def data(stream):
    mapping=None
    for line in stream:
        if line.startswith(b"##ANCESTRY="):
            pairs = [s.split("=") for s in line.decode().strip().split("=",1)[1].strip("<>").split(",")]
            mapping = {s:int(k) for s,k in pairs}
        if line.startswith(b"#CHROM"):
            return line.strip().split()[9:],mapping
    raise ValueError("Missing VCF header")


def integrate(folder):
    """Verify all positions, REF, ALT and phased GT before integrating HAP labels."""
    with np.load(folder/"truth.npz",allow_pickle=False) as d:
        weight, truth, kind, pos = [d[k] for k in ["weight","truth","kind","pos"]]
    n = len(kind)
    actual = np.stack([np.einsum('i,ijkh->jk',weight,truth==k)/2 for k in range(3)],axis=-1)
    hard = np.zeros((4*n,3))
    soft = np.zeros_like(hard)
    translation=bytes.maketrans(b"|:,\t",b"    ")
    with gzip.open(folder/"chr22.anc.vcf.gz","rb") as calls,(folder/"phased.vcf").open("rb") as gt:
        ids, code = data(calls)
        assert data(gt)[0]==ids==[f"S{i:04d}".encode() for i in range(4*n)]
        order = [code[s] for s in "ABC"]
        assert sorted(order)==[0,1,2]
        for i,(call,line) in enumerate(zip_longest(calls,gt)):
            x,y = call.rstrip().split(b"\t",9), line.rstrip().split(b"\t",9)
            assert x[0:2]==y[0:2] and int(x[1])==pos[i] and x[3:5]==y[3:5]
            assert x[8]==b"GT:AN1:AN2:ANP1:ANP2" and y[8]==b"GT"
            z = np.fromstring(x[9].translate(translation),sep=" ").reshape(4*n,10)
            expected = np.frombuffer(y[9]+b"\t",np.uint8).reshape(4*n,4)[:,::2]-48
            assert np.array_equal(z[:,:2],expected)
            h = z[:,2:4].reshape(-1).astype(int)
            p = z[:,4:].reshape(-1,3)
            denom = p.sum(axis=1)
            assert (np.abs(denom-1)<.016).all() and ((p>=0)&(p<=1)).all()
            assert (p[np.arange(len(h)),h]==p.max(axis=1)).all()
            hard += weight[i]*(h[:,None]==np.arange(3)).reshape(4*n,2,3).mean(axis=1)
            soft += weight[i]*(p/denom[:,None]).reshape(4*n,2,3).mean(axis=1)
    assert i+1==len(weight)
    for x in (hard,soft):
        assert np.allclose(x.sum(axis=1),1)
    np.savez_compressed(folder/"integrated.npz",kind=kind,truth=actual,
                        hard=hard[:,order].reshape(n,4,3),soft=soft[:,order].reshape(n,4,3))


def contrast(x,design):
    if design=="sibs":
        return np.diff(x[:,2:],axis=1)
    return x[:,2:] - x[:,:2].mean(axis=1,keepdims=True)


def loadings(x,design):
    """Weights taking the 2n child outcomes to a scalar OLS coefficient."""
    d = contrast(x,design)
    if design=="sibs":
        r = np.column_stack((-d/2,d/2))
    else:
        z = np.repeat(np.column_stack((np.ones(len(x)),x[:,:2])),2,axis=0)
        v = d.ravel()
        r = (v - z @ np.linalg.lstsq(z,v,rcond=None)[0]).reshape(-1,2)
    ss = (r*r).sum()
    if ss<=1e-12:
        return None,ss,r
    return r/ss,ss,r


def minor(v):
    return np.clip(1-v[:,:2].mean(axis=1).max(axis=1),0.,1.)


def mean(x):
    return float(np.mean(x)) if x.size else None


def rms(x):
    return float(np.sqrt(np.mean(x*x))) if x.size else None


def frac(x,y):
    return float(x/y) if y>1e-12 else None


def summarize(arm, method, x, truth, kind, screens, estimates):
    estimated_mix, true_mix = minor(x),minor(truth)
    a, b = x[:,:,0], truth[:,:,0]
    for design in ["trios","sibs"]:
        d, true = contrast(a,design),contrast(b,design)
        reference_info=loadings(b,design)[1]
        for cutoff, fraction in CUTS:
            selected = estimated_mix>=fraction
            for j,group in enumerate(GROUPS):
                subset=selected & (kind==j)
                screens.append(dict(arm=arm,method=method,design=design,cutoff=cutoff,group=group,
                    total=int((kind==j).sum()),kept=int(subset.sum()),
                    true_parental_minor=mean(true_mix[subset]), inferred_parental_minor=mean(estimated_mix[subset]),
                    mean_false_C=mean(x[subset,:,2]),
                    families_nonzero=int((np.max(abs(d[subset]),axis=1)>1e-12).sum()),
                    families_over_0_01=int((np.max(abs(d[subset]),axis=1)>.01).sum()),
                    true_rms=rms(true[subset]),inferred_rms=rms(d[subset]),
                    transmission_rmse=rms(d[subset]-true[subset]),
                    inferred_ss=float((d[subset]**2).sum()),true_ss=float((true[subset]**2).sum())))
            w,ss,r = loadings(a[selected],design)
            oracle,s0,_=loadings(b[selected],design)
            if w is None or oracle is None:
                raise ValueError("No informative families at threshold")
            for beta in [0.,1.]:
                # Fix the outcome scale before selecting any subset.
                parents=b[:,:2].mean(axis=1,keepdims=True)
                signal=beta*b[:,2:] + .5*parents
                noise=1.-np.var(signal)
                assert noise>0
                def moments(weights):
                    expected=(signal[selected]*weights).sum()
                    variance=noise*(.30*np.sum(weights.sum(axis=1)**2)+.70*np.sum(weights**2))
                    return float(expected),float(variance)
                predicted,var=moments(w)
                truth_predicted,var0=moments(oracle)
                assert abs(truth_predicted-beta)<1e-8
                false_ss=float((r[kind[selected]==0]**2).sum())
                last=selected & (kind==0)
                estimates.append(dict(arm=arm,method=method,design=design,cutoff=cutoff,
                    n=int(selected.sum()),n_single=int(last.sum()),n_low=int((selected&(kind==1)).sum()),
                    n_higher=int((selected&(kind==2)).sum()),true_beta=beta,expected_beta=predicted,
                    bias=predicted-beta,variance=var,conditional_sd=var**.5,
                    oracle_expected_beta=truth_predicted,oracle_variance=var0,oracle_sd=var0**.5,
                    paired_delta_sd=moments(w-oracle)[1]**.5,
                    oracle_information_retained=frac(s0,reference_info),ss=ss,oracle_ss=s0,
                    raw_single_ss_share=frac((d[last]**2).sum(),(d[selected]**2).sum()),
                    residual_single_ss_share=frac(false_ss,ss),
                    slope_vs_true_transmission=float(np.sum(w*true[selected])) if design=="trios"
                    else float(np.sum(w[:,1:]*true[selected]))))


def write(path,rows):
    with path.open("w",newline="") as dest:
        writer=csv.DictWriter(dest,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--folders",nargs="+",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--reuse",action="store_true")
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    screens,estimates,settings=[],[],{}
    for folder in args.folders:
        if not args.reuse:
            integrate(folder)
        settings[folder.name]=json.loads((folder/"setup.json").read_text())
        with np.load(folder/"integrated.npz",allow_pickle=False) as datafile:
            for method in ["hard","soft"]:
                summarize(folder.name,method,datafile[method],datafile["truth"],datafile["kind"],screens,estimates)
    write(args.out/"screens.tsv",screens)
    write(args.out/"slopes.tsv",estimates)
    (args.out/"settings.json").write_text(json.dumps(settings,indent=2)+"\n")


if __name__=="__main__":
    main()
