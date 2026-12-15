"""Conditional chromosome 22 PC1 transmission diagnostic. Save aggregates only."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import numpy as np
from scipy.stats import t

GROUPS = {"AFR":(0,0), "EUR":(1,1), "EAS":(2,2), "EUR_EAS":(1,2),
          "AFR_EUR":(0,1), "AFR_EAS":(0,2)}
PC, LOCAL, AFR, EUR, GEN, CENTERED = range(6)


def reference(root):
    with np.load(root / "truth/donors.npz", allow_pickle=False) as d:
        cm, grid, founder, freq = (d[k] for k in ("cm","grid","founder_gt","freq"))
    meta = json.loads((root / "input.json").read_text())
    assert meta["seed"] == 1167 and meta["markers"] == len(grid) == 10145
    assert list(np.random.default_rng(meta["seed"]).permutation(["AFR","EAS","EUR"])) == ["AFR","EUR","EAS"]
    labels = dict(line.split() for line in (root / "reference.tsv").read_text().splitlines())
    with gzip.open(root / "reference.vcf.gz", "rt") as handle:
        header = next(line for line in handle if line.startswith("#CHROM")).split()[9:]
        groups = np.array(["ABC".index(labels[x]) for x in header])
        assert len(set(header)) == 192 and (np.bincount(groups) == 64).all()
        dosage = np.empty((len(grid), len(header)), float)
        for j,line in enumerate(handle):
            fields = line.split()
            assert [fields[i] for i in (1,3,4)] == list(grid[j]) and fields[0] == "22"
            assert set(fields[9:]) <= {"0|0","0|1","1|0","1|1"}
            dosage[j] = [s.count("1") for s in fields[9:]]
        assert j+1 == len(grid)
    for k in range(3):
        np.testing.assert_allclose(freq[:,k], dosage[:,groups == k].mean(1)/2)
    p = dosage.mean(axis=1)/2
    denom = np.sqrt(2*p*(1-p))
    z = (dosage - 2*p[:,None])/denom[:,None]
    eig, vec = np.linalg.eigh(z.T @ z)
    v = z @ vec[:,-1] / np.sqrt(eig[-1])
    w = v / (np.sqrt(len(v)) * denom)
    mean = 2*(freq-p[:,None]).T @ w
    gap = mean[0]-mean[1:].mean()
    w /= gap
    score = (dosage-2*p[:,None]).T @ w
    means = mean/gap
    assert means[0] > max(means[1:]) and np.isclose(v @ v, 1.)
    donor = founder.reshape(len(grid),-1,3,2).transpose(2,1,3,0).reshape(3,-1,len(grid))
    mu = donor.mean(1)
    # A deliberate stress test. Maximize within-source covariance at fixed effect norm.
    diff = mu[:2]-mu[2]
    direction = sum((g-u).T @ ((g-u) @ w) for g,u in zip(donor,mu)) / donor.shape[1] / 3
    effect = direction - diff.T @ np.linalg.solve(diff @ diff.T,diff @ direction)
    assert np.max(abs(diff @ effect)) < 1e-10
    pos = grid[:,0].astype(float)
    gaps = np.diff(pos)
    mass = (np.r_[0,gaps]+np.r_[gaps,0])/(2*gaps.sum())
    assert (mass > 0).all() and np.all(np.diff(cm)>=0)
    info = dict(markers=len(grid), training=192, heldout_diploid=donor.shape[1]//2,
                variance_pc1=float(eig[-1]/eig.sum()), variance_pc2=float(eig[-2]/eig.sum()),
                raw_gap=float(gap), reference_sd=float(score.std()), reference_means=means.tolist(),
                heldout_means=(2*(mu-p) @ w).tolist(),
                genetic_source_means=(2*(mu-mu.mean(0)) @ effect).tolist())
    def prefix(a):
        return np.pad(np.cumsum(a, axis=-1), [(0,0)]*(a.ndim-1)+[(1,0)])
    return info,(prefix((donor-p)*w),prefix((mu-p)*w),prefix(mass/2),
                 prefix((donor-mu.mean(0))*effect), prefix((mu-mu.mean(0))*effect), (cm-cm[0])/100)


def parents(data, pair, size, rng):
    """Return parental diploid sums and a randomized gamete minus half the sum."""
    pc, local, mass, genetic, gmean, coord = data
    a,b = pair
    n = size if a == b else int(size*1.10)
    # Poisson superposition of two eight-per-Morgan ancestry redraws and meiosis.
    rate = 1 if a==b else 17
    events = rng.poisson(rate*coord[-1],n)
    indexes = np.repeat(np.arange(n),events+1)
    start = np.r_[True,np.diff(indexes)!=0]
    # Draw independent event locations without sorting an extra fictitious event.
    r = np.sort(indexes[~start]+rng.random(int(events.sum())))
    left = np.zeros(len(indexes), int)
    left[~start] = np.searchsorted(coord, (r-np.floor(r))*coord[-1])
    right = np.where(np.r_[start[1:],True],len(coord),np.roll(left,-1))
    kind = rng.integers(rate,size=len(indexes))
    switch = np.cumsum((kind==0)&~start)
    choose = ((switch-switch[start][indexes])%2).astype(bool)
    copy = 2*rng.integers(pc.shape[1]//2,size=(3,n)) + rng.integers(2,size=(3,n))
    q = rng.uniform(.2,.8,n)
    full = np.zeros((n,6))
    delta = np.zeros_like(full)
    for h in (0,1):
        if a == b:
            source = np.full(len(left),a)
        else:
            redraw = start | ((kind > 8*h) & (kind <= 8*(h+1)))
            draw = np.where(rng.random(redraw.sum()) < q[indexes[redraw]],a,b)
            source = draw[np.cumsum(redraw)-1]
        j = copy[source,indexes]^h
        lengths = mass[right]-mass[left]
        g = genetic[source,j,right]-genetic[source,j,left]
        values = (pc[source,j,right]-pc[source,j,left],local[source,right]-local[source,left],
                  lengths*(source==0), lengths*(source==1),
                  g, g - (gmean[source,right]-gmean[source,left]))
        sign = np.where(choose==h,.5,-.5)
        for k,arr in enumerate(values):
            full[:,k] += np.bincount(indexes,weights=arr)
            delta[:,k] += np.bincount(indexes,weights=arr*sign)
    fraction = full[:,AFR if a==0 else EUR]
    keep = np.ones(n,bool) if a==b else ((fraction > .05) & (fraction < .95))
    if keep.sum()<size:
        raise ValueError("Increase candidate pool")
    return np.stack([full[keep][:size],delta[keep][:size]],axis=1)


def describe(pool):
    d = pool[:,1]
    x = d[:,PC]
    norm = x @ x
    def energy(y):
        return float(y @ y/norm)
    proj = d[:,[AFR,EUR]]
    fit = proj @ np.linalg.lstsq(proj,x,rcond=1e-10)[0]
    def correlation(y):
        if np.mean(y*y)<1e-17:
            return None
        return float(x @ y/np.sqrt(norm*(y @ y)))
    return dict(pc_variance=float(norm/len(x)), expected_pc_share=energy(d[:,LOCAL]),
                within_source_share=energy(x-d[:,LOCAL]), global_r2=energy(fit),
                afr_corr=correlation(d[:,AFR]), genetic_corr=correlation(d[:,GEN]),
                pcsd=float(pool[:,0,PC].std()), afr_variance=float(np.mean(d[:,AFR]**2)))


def build(args):
    info, data = reference(args.root)
    rng = np.random.default_rng(args.seed)
    pools = {name: np.concatenate([parents(data,pair,args.pool//5,rng) for _ in range(5)])
             for name,pair in GROUPS.items()}
    dist = {name: describe(pool) for name,pool in pools.items()}
    allrows = np.concatenate(list(pools.values()))
    dist["all"] = describe(allrows)
    dist["no_afr_segregation"] = describe(np.concatenate(list(pools.values())[:4]))
    for name in GROUPS:
        dist[name]["information_share"] = dist[name]["pc_variance"]/dist["all"]["pc_variance"]/6.
    info["subgroups"] = dist
    return pools,info


def estimate(Z,Y):
    """First coefficient, family sandwich with one independent child per family."""
    inv = np.linalg.inv(Z.T@Z)
    b = inv@(Z.T@Y)
    n=len(Z)
    se = np.sqrt(np.square((Y-Z@b)*(Z@inv[:,0,None])).sum(0)*n/(n-1))
    return np.stack([b[0],se])


def experiment(pools,info,args):
    # Parents are independent draws within a stratum. Conditional on each pair
    # of homologues and crossover locations, take a fair complementary gamete.
    groups=list(pools.values())
    def child_variance(k):
        means=[x[:,0,k].mean() for x in groups]
        return np.var(means)+np.mean([x[:,0,k].var()/2+2*np.mean(x[:,1,k]**2) for x in groups])
    beta=.6
    gamma=.2/np.sqrt(child_variance(GEN))
    eta=.2/np.sqrt(child_variance(CENTERED))
    residual=np.sqrt(1-beta**2*child_variance(AFR))
    info.update(seed=args.seed, pool_per_group=args.pool, families_per_group=args.n, replicates=args.reps,
                ancestry_beta=beta, additive_multiplier=gamma, centered_multiplier=eta, ancestry_residual_sd=residual,
                scaled_genetic_means=[v*gamma for v in info["genetic_source_means"]])
    outcomes=["null","ancestry","additive","centered","parent"]
    use={"all":(0,6),"pure":(0,3),"EUR_EAS":(3,4),"no_AFR_change":(0,4),"AFR_admixed":(4,6)}
    targets={}
    for name,(lo,hi) in use.items():
        d=np.concatenate([g[:,1] for g in groups[lo:hi]])
        for mode in (["pc","afr","trio_pc","afr_for_eur"] if name=="all" else ["pc"]):
            x=d[:,[AFR,EUR]] if mode=="afr" else d[:,[PC]]
            if mode=="afr_for_eur":
                x=np.column_stack((d[:,AFR],-d[:,AFR]-d[:,EUR]))
            signal=np.column_stack((d[:,AFR]*beta,d[:,GEN]*gamma,d[:,CENTERED]*eta))
            slopes=np.linalg.solve(x.T@x,x.T@signal)[0]
            targets[name,mode]=[0,*slopes,0]
    rng=np.random.default_rng(args.seed+13)
    noise=np.random.default_rng(args.seed+14)
    fits={key:[] for key in targets}
    N=6*args.n
    for rep in range(args.reps):
        draws=np.concatenate([g[rng.integers(len(g),size=(args.n,2))] for g in groups])
        p,q=draws[:,0,0],draws[:,1,0]
        d,e=(draws[:,:,1]*rng.choice([-1,1],size=(N,2,1))).transpose(1,0,2)
        child=(p+q)/2+d+e
        Y=np.insert(rng.normal(size=(N,4)),3,noise.normal(size=N),axis=1)
        Y[:,1]=beta*child[:,AFR]+residual*Y[:,1]
        Y[:,2]=gamma*child[:,GEN]+np.sqrt(.96)*Y[:,2]
        Y[:,3]=eta*child[:,CENTERED]+np.sqrt(.96)*Y[:,3]
        Y[:,4]=.5*p[:,PC]/info["subgroups"]["all"]["pcsd"]+np.sqrt(.75)*Y[:,4]
        z=np.ones(N)
        pc_design=np.column_stack([d[:,PC],z,p[:,PC]])
        for name,(lo,hi) in use.items():
            s=slice(args.n*lo,args.n*hi)
            fits[name,"pc"].append(estimate(pc_design[s],Y[s]))
        truth=np.column_stack([d[:,AFR],d[:,EUR],z,p[:,AFR],p[:,EUR]])
        fits["all","afr"].append(estimate(truth,Y))
        # Change the omitted fraction to EUR while holding EAS fixed.
        truth_eur=np.column_stack([d[:,AFR],-d[:,AFR]-d[:,EUR],z,p[:,AFR],1-p[:,AFR]-p[:,EUR]])
        fits["all","afr_for_eur"].append(estimate(truth_eur,Y))
        tri=np.column_stack([d[:,PC]+e[:,PC],z,p[:,PC],q[:,PC]])
        fits["all","trio_pc"].append(estimate(tri,Y))
    results=[]
    for (group,mode),records in fits.items():
        lo,hi=use[group]
        n=(hi-lo)*args.n
        crit=t.ppf(.975,n-1)
        for i,outcome in enumerate(outcomes):
            if outcome=="parent" and mode!="pc":
                continue
            b,se=np.array(records)[:,:,i].T
            target=targets[group,mode][i]
            results.append(dict(group=group,model=mode,outcome=outcome,n=n,target=target,
                                mean=b.mean(),empirical_sd=b.std(ddof=1),mean_se=se.mean(),
                                coverage=(abs(b-target)<=crit*se).mean(),reject_zero=(abs(b)>crit*se).mean()))
    return results


def save(args,info,rows):
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/"variance.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
    with (args.out/"calibration.tsv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seed",type=int,default=29031)
    p.add_argument("--pool",type=int,default=100000)
    p.add_argument("--n",type=int,default=2000)
    p.add_argument("--reps",type=int,default=1000)
    args=p.parse_args()
    if args.pool%5 or args.pool<5000 or args.n<20 or args.reps<2:
        p.error("Require pool >=5000 divisible by five, n>=20 and reps>=2")
    pools,info=build(args)
    save(args,info,experiment(pools,info,args))
