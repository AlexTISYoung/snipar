"""Seeded synthetic stress tests. No participant data, real populations or fitted demographic models."""
from __future__ import annotations

import csv
import json
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
from scipy.special import expit

from snipar.wfadmix.estimate import designs, solve


@dataclass(frozen=True)
class Scenario:
    name: str = "baseline"
    beta: float = 2.
    generations: float = 6.
    history: str = "pulse"
    mating: str = "random"
    mix: tuple = (.3, .3, .4)  # trios, duos, full sibships
    heterogeneous: float = 0.
    parental: float = 2.
    sibling: float = 0.
    tagged: float = 0.
    lai_error: float = 0.
    mismatch: float = 0.
    phase_rate: float = 0.  # switches per Morgan
    label_error: float = 0.
    enrollment: str = "all"


SCENARIOS = [
    Scenario(), Scenario("null", beta=0), Scenario("older", generations=18),
    Scenario("recent", generations=2), Scenario("two_pulses", history="two"),
    Scenario("trio_rich", mix=(.8, .1, .1)), Scenario("duo_rich", mix=(.1, .8, .1)),
    Scenario("sib_rich", mix=(.1, .1, .8)),
    Scenario("assortative", mating="ancestry"), Scenario("heterogeneous", heterogeneous=1.5),
    Scenario("parental", parental=8.), Scenario("sibling", sibling=1.),
    Scenario("lai_noise", lai_error=.08), Scenario("mismatch", mismatch=.18),
    Scenario("switch", phase_rate=.20), Scenario("label", label_error=.1),
    Scenario("individual", enrollment="individual"),
    Scenario("joint_similarity", enrollment="similar"),
    Scenario("joint_concordance", enrollment="concordance", beta=0),
    Scenario("tagged_random", tagged=1.), Scenario("mixed", tagged=1., mating="mixed"),
    Scenario("mixed_assort", tagged=1., mating="trait"),
    Scenario("mixed_recruited", tagged=1., mating="trait", enrollment="individual")]


# Moderate gradients for the larger, prespecified sensitivity run.
EXTRA = [Scenario("weak_individual", enrollment="weak"),
         Scenario("null_weak_individual", beta=0., enrollment="weak"),
         Scenario("null_similarity", beta=0., enrollment="similar")]


# A factorial comparison of mate choice. Each control uses identical source
# and trait distributions before selection. q is the underlying ancestry
# proportion, A is its realized finite-genome counterpart.
ASSORTMENT = [Scenario("match_"+mode, mating="match_"+mode, tagged=1.)
              for mode in ("random", "ancestry", "phenotype", "both")]
ASSORTMENT += [Scenario("match_enrolled", mating="match_both", tagged=1., enrollment="individual"),
               Scenario("match_null", mating="match_both", beta=0.)]


def paired_founders(rng, n, mode):
    """Draw independent proposed pairs. Apply the two similarity kernels before meiosis."""
    if mode not in {"match_random", "match_ancestry", "match_phenotype", "match_both"}:
        raise ValueError("Unknown matching model")
    chunks = []
    total = 0
    while total < n:
        k = max(256, 3*(n-total))
        q = rng.beta(1.2, 1.2, size=(k, 2))
        u = rng.standard_normal((k, 2))
        trait = u + 2.5*(q-.5) + rng.normal(0, .5, q.shape)
        loss = np.zeros(k)
        if mode in ("match_ancestry", "match_both"):
            loss += ((q[:, 0]-q[:, 1])/.24)**2
        if mode in ("match_phenotype", "match_both"):
            loss += ((trait[:, 0]-trait[:, 1])/.85)**2
        keep = rng.random(k) < np.exp(-.5*loss)
        chunks.append(np.stack((q[keep], u[keep], trait[keep]), axis=1))
        total += keep.sum()
    return np.concatenate(chunks, axis=0)[:n].transpose(1, 0, 2)


def paths(rng, prob, length, rate, span, chromosomes):
    """Reset ancestry at Poisson events on an equally spaced, multi-chromosome grid."""
    shape = prob.shape + (length,)
    reset = rng.random(shape) < -np.expm1(-rate*span/length)
    reset[..., ::length//chromosomes] = True
    last = np.maximum.accumulate(reset * np.arange(length), axis=-1)
    draw = rng.random(shape) < prob[..., None]
    return np.take_along_axis(draw, last, axis=-1)


def homologs(rng, shape, length, span, chromosomes, rate=1., random_start=True):
    """Haldane parity switches with independent starting homologs."""
    changes = rng.random(shape + (length,)) < -.5*np.expm1(-2*rate*span/length)
    changes[..., ::length//chromosomes] = False
    parts = changes.reshape(shape + (chromosomes, length//chromosomes))
    parts[..., 0] = (rng.random(parts.shape[:-1]) < .5) if random_start else False
    return (np.cumsum(parts, axis=-1) % 2).reshape(changes.shape).astype(bool)


def segregation(a, b, span, chromosomes):
    """Exact conditional covariance of two diploid-scaled gamete contributions per parent."""
    length = a.shape[-1]
    dim = length // chromosomes
    # Each gamete differs from its expectation by +/- (h0 - h1)/4.
    def diff(arr):
        z = arr[:, :, 0].astype(float) - arr[:, :, 1]
        return z.reshape(z.shape[:2] + (chromosomes, dim))
    kernel = np.exp(-2*span/length*np.abs(np.subtract.outer(np.arange(dim), np.arange(dim))))
    return np.sum((diff(a) @ kernel)*diff(b), axis=(-2, -1))/(16*length**2)


def _founders(rng, s, n, length, span, chrom):
    # u is a heritable background tag, independent of source in the candidate pool.
    # Generate independent candidate couples, then retain a subset before meiosis.
    if s.mating.startswith("match_"):
        q, u, trait = paired_founders(rng, n, s.mating)
        prob = np.repeat(q[..., None], 2, axis=2)
        anc = paths(rng, prob, length, s.generations, span, chrom)
        return anc, u, q, trait
    mult = 16 if s.mating == "trait" else (5 if s.mating == "mixed" else 1)
    q = rng.beta(1.2, 1.2, size=(n*mult, 2))
    u = rng.normal(size=q.shape)
    if s.mating == "ancestry":
        for i in range(2):
            order = np.argsort(q[:, i] + rng.normal(0, .10, n))
            q[:, i], u[:, i] = q[order, i], u[order, i]
    if s.mating in ("mixed", "trait"):
        mixed = (q[:, 0] > .5) != (q[:, 1] > .5)
        if s.mating == "trait":
            # Match a heritable component plus a source-correlated environment.
            trait = u + 2.5*(q-.5)
            gap = trait[:, 0] - trait[:, 1]
            mixed &= rng.random(len(gap)) < np.exp(-.5*(gap/.85)**2)
        idx = np.flatnonzero(mixed)[:n]
        if len(idx) < n:
            raise ValueError("Insufficient candidate couples")
        q, u = q[idx], u[idx]
    prob = np.repeat(q[..., None], 2, axis=2)
    anc = paths(rng, prob, length, s.generations, span, chrom)
    if s.history == "two":
        recent = paths(rng, prob*.4, length, 2, span, chrom)
        anc |= recent
    return anc, u, None, None


def _mean_contrast(x, y):
    return float(np.mean(y[x])) - float(np.mean(y[~x]))


def replicate(s, n, rng, length=64, span=4., chrom=4):
    if n < 30 or length % chrom or length <= chrom:
        raise ValueError("Use >=30 families and at least two markers per equal chromosome")
    a, u, q, mate_trait = _founders(rng, s, n, length, span, chrom)
    f = rng.choice(3, size=n, p=s.mix)
    sibsize = np.where(f == 2, 2 + (rng.random(n) < .35), 1 + (rng.random(n) < .25))
    fam = np.repeat(np.arange(n), sibsize)
    # Synthetic signed allele loadings. Reverse-coded sites are oriented to source A.
    # Conditional mean PC contribution on a haplotype equals its A proportion.
    pc = ((rng.random(a.shape) < (.10 + .80*a)).astype(float) - .10)/.80
    mid = a.mean(axis=(1, 2, 3))
    variance = segregation(a, a, span, chrom)
    b = s.beta + s.heterogeneous*(2*(mid-.5) + variance.sum(1)/.0025 - 1.)
    direct = a*b[:, None, None, None] + s.tagged*u[:, :, None, None]
    # u differs between partners but is constant across each parent's two
    # homologs. To represent inherited source-specific deviations, put the
    # background tag on tracts associated with the parent's majority source.
    if s.tagged:
        majority = a.mean(axis=(2, 3)) > .5
        direct = a*s.beta + s.tagged*u[:, :, None, None]*(a == majority[:, :, None, None])
    h = homologs(rng, (len(fam), 2), length, span, chrom)

    def transmit(arr):
        return np.where(h, arr[fam, :, 1], arr[fam, :, 0])

    gam = transmit(a)
    x = gam.mean(axis=(1, 2))
    g = transmit(direct).mean(axis=(1, 2))
    other = (np.bincount(fam, weights=x)[fam] - x)/np.maximum(sibsize[fam]-1, 1)
    y = (g + s.parental*mid[fam] + s.sibling*other +
         rng.normal(0, .6, n)[fam] + rng.normal(0, .7, len(fam)))
    keep = np.ones(len(fam), bool)
    if s.enrollment == "individual":
        keep = rng.random(len(fam)) < expit(.5 + 2*(x-.5) + .65*(y-y.mean()))
    elif s.enrollment == "weak":
        keep = rng.random(len(fam)) < expit(.5 + .10*(x-.5) + .085*(y-y.mean()))
    elif s.enrollment in ("similar", "concordance"):
        i = np.cumsum(sibsize) - sibsize
        j = i + (sibsize > 1)
        dx, dy = (x[i]-x[j])/.13, (y[i]-y[j])
        logit = (1.3 - .8*abs(dx) - .8*abs(dy) if s.enrollment == "similar"
                 else .25 + 1.4*dx*dy)
        keep = (rng.random(n) < expit(logit))[fam]
    elif s.enrollment != "all":
        raise ValueError("Invalid enrollment")

    def observe(arr):
        if not (s.lai_error or s.mismatch):
            return arr
        # Asymmetric loss of A calls in the mismatch experiment.
        return arr ^ (rng.random(arr.shape) < (s.lai_error + s.mismatch*arr))

    switch = np.zeros((len(fam), length), bool)
    if s.phase_rate:
        switch = homologs(rng, (len(fam),), length, span, chrom, s.phase_rate, False)
    if s.label_error:
        switch ^= (rng.random((len(fam), 1)) < s.label_error)

    # Conditional information weights before recruitment. Sib demeaning
    # leaves m-1 transmissions in expectation. Duos only use parent 1.
    k = (sibsize - (f == 2))[:, None] * np.stack([np.ones(n), f != 1], axis=1)
    weights = {"pooled": k, "trios": k*(f == 0)[:, None], "duos": k*(f == 1)[:, None],
               "sibs_only": k*(f == 2)[:, None], "observed_parents": k*(f != 2)[:, None],
               "sibling_differences": (sibsize-1)[:, None]}
    rows = []
    for name, founders, measured, parental in [
            ("LAI", a, observe(gam), observe(a)),
            ("PC", pc, transmit(pc), pc)]:
        dvar = variance if name == "LAI" else segregation(founders, founders, span, chrom)
        dcov = segregation(founders, direct, span, chrom)
        t1 = np.where(switch, measured[:, 1], measured[:, 0]).mean(axis=1)/2
        parents = parental.mean(axis=(2, 3))[fam]
        parents[f[fam] == 2, 0] = np.nan
        parents[f[fam] != 0, 1] = np.nan
        t1[f[fam] == 2] = np.nan
        truth_x = transmit(founders).mean(axis=(1, 2))
        pop = np.cov(truth_x, y, ddof=0)[0, 1]/np.var(truth_x)
        arrays = [measured.mean(axis=(1, 2)), parents[:, 0], parents[:, 1], t1]
        models = designs(y[keep], fam[keep], *(arr[keep, None] for arr in arrays))
        for method, parts in models.items():
            fit = solve(parts)
            if fit["status"] != "ok":
                continue
            w = weights[method]
            rows.append(dict(method=method, score=name, beta=fit["beta"][0], se=fit["se"][0],
                             halfwidth=fit["upper"][0]-fit["beta"][0], families=fit["families"],
                             numerator=(w*dcov).sum(), denominator=(w*dvar).sum(),
                             population_slope=pop))
    diagnostics = dict(sampled_tag_contrast=_mean_contrast(a, direct),
                       recruited_tag_contrast=_mean_contrast(gam[keep], transmit(direct)[keep]),
                       enrollment=keep.mean(), mean_shift_pp=100*(x[keep].mean()-x.mean()),
                       variance=variance.sum(1).mean(), mean_direct=b.mean(),
                       switched=switch.mean())
    if mate_trait is not None:
        def spouse_r(values):
            return float(np.corrcoef(values.T)[0, 1])
        diagnostics.update(spouse_q=spouse_r(q), spouse_ancestry=spouse_r(a.mean(axis=(2,3))),
                           spouse_phenotype=spouse_r(mate_trait),
                           cross_half=float(np.mean((q[:,0]>.5) != (q[:,1]>.5))))
    return rows, diagnostics


def _write(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with open(path, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=keys, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: format(v, ".8g") if isinstance(v, (float, np.floating)) else v
                        for k, v in r.items()})


def run(out, families=500, reps=100, seed=7431, scenarios=None):
    import zlib
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    chosen = SCENARIOS if scenarios is None else [s for s in SCENARIOS+EXTRA+ASSORTMENT if s.name in scenarios]
    if not chosen or (scenarios and set(scenarios) != {s.name for s in chosen}) or reps < 2:
        raise ValueError("Use named scenarios and at least two replications")
    settings = dict(families=families, reps=reps, seed=seed, scenarios=list(map(asdict, chosen)))
    (out/"settings.json").write_text(json.dumps(settings, indent=2)+"\n")
    summary, checks = [], []
    for s in chosen:
        series, diagnostics = {}, []
        for i in range(reps):
            rng = np.random.default_rng([seed, zlib.crc32(s.name.encode()), i])
            rows, diag = replicate(s, families, rng)
            for r in rows:
                series.setdefault((r["method"], r["score"]), []).append(r)
            diagnostics.append(diag)
        checks.append(dict(scenario=s.name, source_contrast=s.beta if s.heterogeneous == 0 else "NA",
                           **{key: np.mean([d[key] for d in diagnostics]) for key in diag}))
        for (method, score), fit in series.items():
            def col(key):
                return np.array([r[key] for r in fit])
            target = col("numerator").sum()/col("denominator").sum()
            estimates = col("beta")
            sd = estimates.std(ddof=1) if len(fit) > 1 else np.nan
            summary.append(dict(scenario=s.name, score=score, method=method, fits=len(fit),
                                mean_families=col("families").mean(), direct_target=target,
                                population_slope=col("population_slope").mean(),
                                mean=estimates.mean(), bias=estimates.mean()-target,
                                empirical_sd=sd, mean_se=col("se").mean(),
                                mcse_mean=sd/len(fit)**.5,
                                coverage=np.mean(abs(estimates-target) <= col("halfwidth")),
                                reject_zero=np.mean(abs(estimates) > col("halfwidth"))))
        print(s.name, flush=True)
    _write(out/"summary.tsv", summary)
    _write(out/"diagnostics.tsv", checks)
