"""Source-specific genetic selection into mixed couples, then meiosis in their descendants."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import sys

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from experiments.equilibrium import CHROMOSOMES as C, PER_CHROM as M, _spouses
from snipar.wfadmix.estimate import block, solve

L = C*M
H2 = .5
# Within-source phenotype variance = one. Haploid locus contributions are averaged over 2L.
SCALE = np.sqrt(2*L*H2)
ARCH = {"genetic": (1., 0.), "half": (.5, 0.), "reinforce": (1., 1.),
        "cancel": (1., -1.), "reverse": (1., -2.), "environment": (0., 1.),
        "neither": (0., 0.)}
MATING = {"random": (0., 0.), "ancestry": (.9, 0.), "phenotype": (0., .8),
          "both": (.9, .8), "phenotype_strong": (0., 2.4), "both_strong": (.9, 2.4)}
FIELDS = "mixed_proportion spouse_x spouse_p source_g mixed_a_g mixed_b_g mixed_g mixed_p predicted_g mixed_g_rms chromosome_rms chromosome_rms_pred".split()
MOMENTS = "tag_all tag_admixed local_gap transmission_target var_gamete informative_fraction sibling_g sibling_y marginal".split()
TRIO = "trio_estimate trio_se trio_covers_target".split()


@njit(nogil=True)
def _phenotypes(a, g, environment, delta_e):
    x = np.empty(len(a))
    genetic = np.empty(len(a))
    for i in range(len(a)):
        sx = sg = 0.
        for h in range(2):
            for j in range(L):
                sx += a[i,h,j]
                sg += g[i,h,j]
        x[i] = sx/(2*L)
        genetic[i] = sg/(2*L)
    phenotype = genetic + delta_e * (environment-.5) + np.random.normal(0., np.sqrt(1-H2), len(a))
    return x, genetic, phenotype


@njit(nogil=True)
def _offspring(a, g, left, right):
    """Ancestry and effect inherit the SAME parental copy at each midpoint."""
    new_a, new_g = np.empty_like(a), np.empty_like(g)
    for i in range(len(a)):
        for h in range(2):
            p = left[i//2] if h == 0 else right[i//2]
            for c in range(C):
                hap = int(np.random.random() < .5)
                crossover = np.random.exponential()
                for k in range(M):
                    while crossover < (k+.5)/M:
                        hap = 1-hap
                        crossover += np.random.exponential()
                    j = c*M+k
                    new_a[i,h,j] = a[p,hap,j]
                    new_g[i,h,j] = g[p,hap,j]
    return new_a, new_g


@njit(nogil=True)
def _moments(a, g, x):
    """Marker-average gap, local discordance and exact genetic-map transmission projection."""
    # Rows in tags are all copies then copies among admixed parents. Columns are B and A.
    counts = np.zeros((2,2))
    tags = np.zeros((2,2))
    local_den = local_num = va = cov = informative = 0.
    chrom_sq = chrom_n = 0.
    rho = np.exp(-2./M)
    for i in range(len(x)):
        mixed = 0 < x[i] < 1
        n = 0.
        for j in range(L):
            a0, a1 = a[i,0,j], a[i,1,j]
            g0, g1 = g[i,0,j], g[i,1,j]
            for b, v in ((a0,g0),(a1,g1)):
                counts[0,b] += 1
                tags[0,b] += v
                if mixed:
                    counts[1,b] += 1
                    tags[1,b] += v
            if j % M == 0:
                pa = pg = da_total = dg_total = 0.
            da, dg = float(a0)-float(a1), g0-g1
            n += da*da
            local_num += da*dg
            va += da * (da + 2*pa)
            cov += da * (dg + pg) + dg * pa
            pa, pg = rho*(pa+da), rho*(pg+dg)
            da_total += da
            dg_total += dg
            if j % M == M-1 and abs(da_total) == M:
                chrom_sq += (dg_total/M)**2
                chrom_n += 1
        local_den += n
        informative += int(n>0)
    if va <= 0 or counts.min() == 0:
        raise ValueError("No segregating ancestry")
    means = tags/counts
    return (means[0,1]-means[0,0], means[1,1]-means[1,0], local_num/local_den, cov/va,
            va/(16*len(x)*L**2), informative/len(x), chrom_sq/max(1.,chrom_n))


@njit(nogil=True)
def _corr(a,b):
    return ((a-a.mean())*(b-b.mean())).mean()/(a.std()*b.std())


@njit(nogil=True)
def _run(n, generations, seed, delta_g, delta_e, wx, wy):
    if not 2 <= generations <= 20:
        raise ValueError("Require 2 to 20 generations including the study children")
    np.random.seed(seed)
    # Exactly half A, half B. Every founding homolog in a given adult is from the same source.
    source = np.random.permutation(2*n) < n
    a = np.empty((2*n,2,L), np.uint8)
    g = np.empty(a.shape)
    for i in range(2*n):
        for h in range(2):
            for j in range(L):
                a[i,h,j] = source[i]
                g[i,h,j] = delta_g * (float(a[i,h,j])-.5) + SCALE*np.random.normal()
    x, genetic, y = _phenotypes(a,g,source,delta_e)
    founders = np.empty(12)
    trajectory = np.empty((generations-1,9))
    observed = np.empty((2*n,4))
    for t in range(1,generations+1):
        left, right = _spouses(x, y, wx, wy)
        if t == 1:
            keep = x[left] != x[right]
            if keep.sum() == 0:
                raise ValueError("No mixed founder pairs")
            high = np.where(x[left] > x[right], left, right)[keep]
            low = np.where(x[left] > x[right], right, left)[keep]
            mixed_g = genetic[high]-genetic[low]
            mixed_p = y[high]-y[low]
            founders[0] = keep.mean()
            founders[1] = _corr(x[left], x[right])
            founders[2] = _corr(y[left], y[right])
            founders[3] = genetic[source].mean() - genetic[~source].mean()
            founders[4] = genetic[high].mean()
            founders[5] = genetic[low].mean()
            founders[6] = mixed_g.mean()
            founders[7] = mixed_p.mean()
            founders[8] = delta_g + H2*(mixed_p.mean()-delta_g-delta_e)
            founders[9] = (mixed_g**2).mean()
            # Chromosome-mean variance is 2*C*H2. Given own diploid genetic value
            # each inherited chromosome retains variance (2*C-1)*H2.
            founders[11] = founders[9] + 2*(2*C-1)*H2
        else:
            all_gap, mix_gap, local, target, var, informative, chrom_sq = _moments(a,g,x)
            if t == 2:
                founders[10] = chrom_sq
        p, q = x[left], x[right]
        a,g = _offspring(a,g,left,right)
        x,genetic,y = _phenotypes(a,g,np.repeat((p+q)/2.,2),delta_e)
        if t == 1:
            # Both siblings get the same ancestry fraction from source-pure parents.
            if not np.all(x == np.repeat((p+q)/2.,2)):
                raise ValueError("Unexpected F1 ancestry")
            continue
        if t == 2:
            observed[:,0] = x
            observed[:,1] = y
            observed[:,2] = np.repeat(p,2)
            observed[:,3] = np.repeat(q,2)
        dx = x[::2]-x[1::2]
        dg = genetic[::2]-genetic[1::2]
        dy = y[::2]-y[1::2]
        ss = (dx*dx).sum()
        if ss <= 0:
            raise ValueError("No observed within-sibling ancestry variation")
        marginal = ((x-x.mean())*(y-y.mean())).mean()/x.var()
        trajectory[t-2] = np.array([all_gap, mix_gap, local, target, var, informative,
                                     (dx*dg).sum()/ss, (dx*dy).sum()/ss, marginal])
    return founders, trajectory, observed


def replicate(job):
    architecture, mode, seed, n, generations, rep = job
    k = list(ARCH).index(architecture)
    s = int(np.random.SeedSequence([seed,k,list(MATING).index(mode),rep]).generate_state(1)[0])
    founders, series, observed = _run(n,generations,s,*ARCH[architecture],*MATING[mode])
    x, y, pa, pb = observed.T
    families = np.arange(2*n)//2
    trios = block((x-(pa+pb)*.5)[:,None],y,families,np.column_stack([pa,pb]))
    fit = solve([trios])
    if fit['status'] != 'ok':
        raise ValueError("Unestimable trios")
    covered = fit['lower'][0] <= series[0,3] <= fit['upper'][0]
    return founders, series, [fit['beta'][0],fit['se'][0],float(covered)]


def summarize(cols, values, rms=()):
    result = {}
    for key,x in zip(cols,values.T):
        mean = x.mean()
        se = x.std(ddof=1)/np.sqrt(len(x))
        if key in rms:
            mean = np.sqrt(mean)
            se /= 2*mean
        result[key] = float(mean)
        result[key+"_mcse"] = float(se)
    return result


def table(path, rows):
    with path.open("w") as stream:
        output = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        output.writeheader()
        for r in rows:
            output.writerow({k: format(v,'.8g') if isinstance(v,float) else v for k,v in r.items()})


def run(out, families, reps, generations, seed, workers, suite):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if families < 500 or families%2 or reps < 2 or workers<1 or not 2 <= generations <= 20:
        raise ValueError("Even >=500 families, >=2 populations, >=1 worker, 2 to 20 generations")
    if suite == "primary":
        cells = [("genetic",m) for m in MATING]
    elif suite == "extended":
        cells = [(a,m) for a in list(ARCH)[1:] for m in list(MATING)[:4]]
    else:
        cells = [("genetic","both"),("genetic","phenotype")]
    founders, trajectories, validations = [],[],[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for architecture,mode in cells:
            params = dict(architecture=architecture,mode=mode,delta_g=ARCH[architecture][0],
                          delta_e=ARCH[architecture][1],wx=MATING[mode][0],wy=MATING[mode][1],
                          pairs=families,reps=reps,seed=seed)
            jobs = [(architecture,mode,seed,families,generations,r) for r in range(reps)]
            f,series,trio = (np.asarray(rows) for rows in zip(*pool.map(replicate,jobs)))
            founders.append(dict(**params,**summarize(FIELDS,f,FIELDS[9:])))
            for i in range(generations-1):
                stats = dict(**params,cohort=i+2,**summarize(MOMENTS,series[:,i,:]))
                trajectories.append(stats)
            errors = np.column_stack([f[:,6]-f[:,8], series[:,0,2]-f[:,6],
                                      series[:,0,3]-f[:,6], trio[:,0]-series[:,0,3],
                                      series[:,0,7]-series[:,0,3], f[:,10]-f[:,11]])
            labels = ["mixed_minus_prediction","local_minus_mixed","target_minus_mixed",
                      "trio_minus_target","sib_minus_target","chromosome_mse_residual"]
            validations.append(dict(**params,**summarize(TRIO,trio),**summarize(labels,errors)))
            print(architecture,mode, "mixed", round(f[:,6].mean(),3), "F2 target",
                  round(series[:,0,3].mean(),3), "trios",round(trio[:,0].mean(),3), flush=True)
    for name,rows in (("founders",founders),("trajectory",trajectories),("validation",validations)):
        table(out/(suite+"_"+name+".tsv"),rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--suite",choices=("primary","extended","replication"),default="primary")
    for name,default in (("families",4096),("reps",192),("generations",20),("seed",47051),("workers",6)):
        p.add_argument("--"+name,type=int,default=default)
    run(**vars(p.parse_args()))
