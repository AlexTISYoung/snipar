"""Forward joint assortment on ancestry and phenotype in a closed finite population."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np
from numba import njit
from scipy.special import expit
from scipy.stats import t

from snipar.wfadmix.estimate import designs, solve
from .simulate import _write

CHROMOSOMES, PER_CHROM = 4, 32
L = CHROMOSOMES * PER_CHROM
DISTANCE = 1. / PER_CHROM
SCALE = np.sqrt(L / 2.)
SWEEPS = 6
# Weight on ancestry and phenotype in mate swaps, full source contrast, trait allele effect.
MODES = {"random": (0., 0., 2., 1.), "ancestry": (.9, 0., 2., 1.),
         "phenotype": (0., .8, 2., 1.), "both": (.9, .8, 2., 1.),
         "source_null": (.9, .8, 0., 1.), "null": (.9, .8, 0., 0.)}
FIELDS = ("mean_x", "var_x", "var_background", "var_genetic", "var_y", "corr_x_background",
          "spouse_x", "spouse_y", "heterozygosity_x", "heterozygosity_background",
          "adjacent_ancestry_ld", "segregation_variance", "segregation_covariance",
          "transmission_target", "mean_tract_cm", "marker_tract_cm")
# Equivalence margins for the late-window difference. Relative tests are on log ratios.
RELATIVE = {"var_x": .03, "var_background": .03, "var_genetic": .03, "var_y": .03,
            "segregation_variance": .025, "mean_tract_cm": .03}
ABSOLUTE = {"mean_x": .01, "corr_x_background": .02, "spouse_x": .015, "spouse_y": .015,
            "adjacent_ancestry_ld": .002, "transmission_target": .12}


@njit(nogil=True)
def _genomes(g):
    n = len(g)
    x, u = np.empty(n), np.empty(n)
    for i in range(n):
        a, b = 0., 0.
        for h in range(2):
            for j in range(L):
                a += g[i, h, j] & 1
                b += g[i, h, j] >> 1
        x[i] = a / (2 * L)
        u[i] = (b - L) / SCALE
    return x, u


@njit(nogil=True)
def _spouses(x, y, wx, wy):
    """Split intact sibling pairs between pools. Gibbs updates preserve one use per adult."""
    n = len(x)
    m = n // 2
    groups = np.random.permutation(m)
    order = np.empty(n, np.int64)
    for k in range(m):
        order[2*k] = 2 * groups[k]
        order[2*k+1] = 2 * groups[k] + 1
    left, right = order[:m], order[m:]
    np.random.shuffle(right)
    if wx + wy > 0:
        ax = wx / max(x.var(), 1.e-14)
        ay = wy / max(y.var(), 1.e-14)
        for _ in range(SWEEPS):
            idx = np.random.permutation(m)
            for k in range(0, m, 2):
                i, j = idx[k], idx[k+1]
                a, b, c, d = left[i], left[j], right[i], right[j]
                delta = ax*(x[a]-x[b])*(x[c]-x[d]) + ay*(y[a]-y[b])*(y[c]-y[d])
                if np.random.random() < 1. / (1. + np.exp(delta)):
                    right[i], right[j] = d, c
    return left, right


@njit(nogil=True)
def _meiosis(g, left, right, starts, offsets, breaks):
    """Continuous Haldane meioses with sparse exact local ancestry breakpoints."""
    offspring = np.empty_like(g)
    t1 = np.empty(len(g))
    # One record per individual/copy/chromosome. Runs alternate from starts[k].
    next_starts = np.empty_like(starts)
    next_offsets = np.empty_like(offsets)
    next_breaks = np.empty(2 * len(breaks) + len(starts))
    size = 0
    for i in range(len(g)):
        for h in range(2):
            parent = left[i//2] if h == 0 else right[i//2]
            total = 0.
            for chrom in range(CHROMOSOMES):
                dest = (2*i+h)*CHROMOSOMES + chrom
                next_offsets[dest] = size
                source = int(np.random.random() < .5)
                lo, previous, j = 0., 0, 0
                while lo < 1.:
                    hi = min(1., lo + np.random.exponential(1.))
                    k = (2*parent+source)*CHROMOSOMES + chrom
                    first, end = offsets[k], offsets[k+1]
                    start = first
                    while start < end and breaks[start] <= lo:
                        start += 1
                    state = int(starts[k]) ^ ((start-first) % 2)
                    # Reserve space for all inherited changes and the crossover itself.
                    if size + (end-start) + 1 > len(next_breaks):
                        larger = np.empty(2*len(next_breaks) + end-start + 1)
                        larger[:size] = next_breaks[:size]
                        next_breaks = larger
                    if lo == 0:
                        next_starts[dest] = state
                    elif previous != state:
                        next_breaks[size] = lo
                        size += 1
                    while start < end and breaks[start] < hi:
                        next_breaks[size] = breaks[start]
                        size += 1
                        start += 1
                        state = 1 - state
                    # The same recombination events transmit the assayed midpoint loci.
                    while j < PER_CHROM and (j + .5) * DISTANCE < hi:
                        site = chrom * PER_CHROM + j
                        code = g[parent, source, site]
                        offspring[i, h, site] = code
                        total += code & 1
                        j += 1
                    previous, lo, source = state, hi, 1-source
            if h == 0:
                t1[i] = total / (2 * L)
    next_offsets[-1] = size
    return offspring, t1, next_starts, next_offsets, next_breaks[:size]


@njit(nogil=True)
def _segregation(g):
    """Conditional gamete moments for each parent in diploid units, plus drift checks."""
    counts = np.zeros((2, L))
    variance = np.empty(len(g))
    covariance = np.empty(len(g))
    rho = np.exp(-2 * DISTANCE)
    adjacent = switches = 0.
    for i in range(len(g)):
        va = cu = 0.
        for j in range(L):
            a0, a1 = g[i, 0, j] & 1, g[i, 1, j] & 1
            b0, b1 = g[i, 0, j] >> 1, g[i, 1, j] >> 1
            counts[0, j] += a0 + a1
            counts[1, j] += b0 + b1
            da, db = float(a0) - float(a1), float(b0) - float(b1)
            if j % PER_CHROM == 0:
                pa = pb = 0.
            else:
                switches += (a0 ^ (g[i, 0, j-1] & 1)) + (a1 ^ (g[i, 1, j-1] & 1))
                adjacent += a0 * (g[i, 0, j-1] & 1) + a1 * (g[i, 1, j-1] & 1)
            # pa and pb carry the exponentially weighted preceding homolog differences.
            va += da * (da + 2 * pa)
            cu += da * (db + pb) + db * pa
            pa, pb = rho * (pa + da), rho * (pb + db)
        variance[i] = va / (16 * L**2)
        covariance[i] = cu / (8 * L * SCALE)
    freq = counts / (2 * len(g))
    h = 2 * freq * (1 - freq)
    ld = adjacent / (2 * len(g))
    for j in range(1, L):
        if j % PER_CHROM != 0:
            ld -= freq[0, j] * freq[0, j-1]
    return variance, covariance, h[0].mean(), h[1].mean(), ld / (L - CHROMOSOMES), switches


@njit(nogil=True)
def _corr(a, b):
    return ((a-a.mean()) * (b-b.mean())).mean() / max(a.std() * b.std(), 1.e-14)


@njit(nogil=True)
def _forward(families, generations, seed, wx, wy, beta, background):
    if not 1 <= generations <= 20:
        raise ValueError("Require 1 to 20 transitions including the study children")
    np.random.seed(seed)
    n = 2 * families
    g = np.empty((n, 2, L), np.uint8)
    for i in range(n):
        q = np.random.beta(1.2, 1.2)
        for h in range(2):
            for j in range(L):
                if j % PER_CHROM == 0:
                    a = int(np.random.random() < q)
                g[i, h, j] = a + 2 * int(np.random.random() < .5)
    x, u = _genomes(g)
    # No observed parents in the founding generation. Use own X as their environmental proxy.
    y = (beta + 2) * (x - .5) + background * u + np.random.normal(0., np.sqrt(.85), n)
    starts = (g[:, :, ::PER_CHROM] & 1).flatten()
    offsets = np.zeros(len(starts)+1, np.int64)
    breaks = np.empty(0)
    trajectory = np.empty((generations + 1, len(FIELDS)))
    sx = sy = svar = scov = target = np.nan
    for generation in range(generations + 1):
        v, c, ha, hu, ld, switches = _segregation(g)
        genetic = beta * (x - .5) + background * u
        # Mating and segregation are indexed by the cohort they produced.
        tract = 100. * len(starts) / (len(starts) + len(breaks))
        proxy = 100. * len(starts) / (len(starts) + switches)
        trajectory[generation, :7] = np.array([x.mean(), x.var(), u.var(), genetic.var(), y.var(),
                                               _corr(x, u), sx])
        trajectory[generation, 7:] = np.array([sy, ha, hu, ld, svar, scov, target, tract, proxy])
        if generation == generations:
            break
        left, right = _spouses(x, y, wx, wy)
        va = v
        cg = beta * va + background * c
        sx, sy = _corr(x[left], x[right]), _corr(y[left], y[right])
        svar, scov = va.mean(), cg.mean()
        target = scov / max(1.e-16, svar)
        children, t1, starts, offsets, breaks = _meiosis(g, left, right, starts, offsets, breaks)
        pa, pb = x[left], x[right]
        fam_env = (pa + pb - 1.) + np.random.normal(0., .6, families)
        x, u = _genomes(children)
        y = beta * (x - .5) + background * u + np.repeat(fam_env, 2) + np.random.normal(0., .7, n)
        g = children
    return trajectory, x, y, t1, pa, pb, va[left], va[right], cg[left], cg[right]


def _analyse(data, rng, enrolled):
    _, x, y, t1, pa, pb, va, vb, ca, cb = data
    n = len(pa)
    fam = np.arange(2*n) // 2
    kind = rng.choice(3, n, p=(.3, .3, .4))
    retained = np.ones(len(x), bool)
    if enrolled:
        retained = rng.random(len(x)) < expit(.5 + 2*(x-.5) + .65*(y-y.mean()))
    p1, p2, trans = pa[fam], pb[fam], t1.copy()
    p1[kind[fam] == 2] = np.nan
    p2[kind[fam] != 0] = np.nan
    trans[kind[fam] == 2] = np.nan
    models = designs(y[retained], fam[retained], *(v[retained, None] for v in (x, p1, p2, trans)))
    # Conditional variance and covariance sums for two offspring before enrollment.
    tri, duo, sib = kind == 0, kind == 1, kind == 2
    weights = {"trios": (2*tri, 2*tri), "duos": (2*duo, 0.), "sibs_only": (sib, sib),
               "observed_parents": (2*(~sib), 2*tri), "sibling_differences": (1., 1.),
               "pooled": (2*(~sib) + sib, 2*tri + sib)}
    result = []
    population = np.cov(x, y, ddof=0)[0, 1] / np.var(x)
    for method, blocks in models.items():
        fit = solve(blocks)
        if fit["status"] != "ok":
            continue
        a, b = weights[method]
        result.append((method, [fit["beta"][0], fit["se"][0], fit["upper"][0] - fit["beta"][0],
                                fit["families"], (a*ca + b*cb).sum(), (a*va + b*vb).sum(),
                                population, retained.mean(), x[retained].mean() - x.mean()]))
    return result


def _replicate(job):
    mode, replicate, seed, families, generations = job
    stream = np.random.SeedSequence([seed, list(MODES).index(mode), replicate])
    a, b = stream.generate_state(2)
    data = _forward(families, generations, int(a), *MODES[mode])
    fits = {mode: _analyse(data, np.random.default_rng(b), False)}
    if mode == "both":
        # Paired intervention. Same generations, family assignments, children and outcomes.
        fits["enrolled"] = _analyse(data, np.random.default_rng(b), True)
    return data[0], fits


def _mcse(x):
    return x.std(axis=0, ddof=1) / np.sqrt(len(x))


def _convergence(mode, paths, window, critical):
    """Paired equivalence checks use whole populations as independent replicates."""
    tests = []
    for name, margin in {**RELATIVE, **ABSOLUTE}.items():
        if mode == "null" and name == "var_genetic":
            continue
        values = paths[:, :, FIELDS.index(name)]
        late = values[:, -window:].mean(axis=1)
        for lag in (1, 2):
            earlier = values[:, -(lag+1)*window:-lag*window].mean(axis=1)
            if name in RELATIVE:
                change = np.log(late / earlier)
                limit = np.log1p(margin)
            else:
                change = late - earlier
                limit = margin
            tests.append((name, lag*window, "log_ratio" if name in RELATIVE else "difference", change, limit))
    for name in ("heterozygosity_x", "heterozygosity_background"):
        values = paths[:, :, FIELDS.index(name)]
        tests.append((name, paths.shape[1]-1, "fraction_lost", 1 - values[:, -1]/values[:, 0], .02))
    return [dict(scenario=mode, moment=name, lag=lag, scale=scale, mean=delta.mean(),
                 mcse=_mcse(delta), upper_abs=abs(delta.mean()) + critical*_mcse(delta),
                 tolerance=limit, passed=int(abs(delta.mean()) + critical*_mcse(delta) <= limit))
            for name, lag, scale, delta, limit in tests]


def _summary(mode, method, values):
    beta, se, width, families, num, den, marginal, enrollment, shift = np.asarray(values).T
    target = num.sum() / den.sum()
    diff = beta - target
    influence = (num-target*den) / den.mean()
    conditional = num / den
    return dict(scenario=mode, method=method, fits=len(beta), mean_families=families.mean(),
                source_contrast=MODES["both" if mode == "enrolled" else mode][2],
                transmission_target=target, target_mcse=_mcse(influence), marginal=marginal.mean(),
                mean=beta.mean(), mcse=_mcse(beta), bias=diff.mean(), bias_mcse=_mcse(beta-influence),
                empirical_sd=beta.std(ddof=1), mean_se=se.mean(),
                coverage=np.mean(np.abs(diff) <= width), reject_zero=np.mean(np.abs(beta) > width),
                enrollment=enrollment.mean(), ancestry_shift=shift.mean(),
                target_sd=conditional.std(ddof=1), conditional_error_sd=(beta-conditional).std(ddof=1),
                conditional_coverage=np.mean(np.abs(beta-conditional) <= width))


def run(out, families=2048, generations=20, reps=384, seed=98147, workers=1, window=4, scenarios=None):
    modes = list(MODES) if scenarios is None else list(scenarios)
    if not modes or len(set(modes)) != len(modes) or not set(modes) <= MODES.keys():
        raise ValueError("Choose distinct documented mating scenarios")
    if families < 30 or families % 2 or window < 2 or not 3*window <= generations <= 20 or reps < 2 or workers < 1:
        raise ValueError("Require even families >=30, window >=2, 3 windows <= generations <=20, reps >=2 and workers >=1")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    settings = dict(families=families, generations=generations, reps=reps, seed=seed, workers=workers,
                    window=window, scenarios={m: MODES[m] for m in modes}, sweeps=SWEEPS,
                    chromosomes=CHROMOSOMES, markers_per_chromosome=PER_CHROM, interval_morgans=DISTANCE, study_parent_generation=generations-1,
                    tract_method="continuous ancestry runs, counting chromosome ends")
    count = sum(2*(len(RELATIVE) + len(ABSOLUTE) - int(m == "null")) + 2 for m in modes)
    critical = t.ppf(1-.025/count, reps-1)
    settings.update(checks=count, critical=critical)
    summary, series, checks = [], [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for mode in modes:
            jobs = [(mode, i, seed, families, generations) for i in range(reps)]
            paths, estimates = [], {}
            for path, fits in pool.map(_replicate, jobs):
                paths.append(path)
                for arm, results in fits.items():
                    for method, values in results:
                        estimates.setdefault((arm, method), []).append(values)
            paths = np.array(paths)
            for i, (avg, se) in enumerate(zip(paths.mean(0), _mcse(paths))):
                series.append(dict(scenario=mode, generation=i, **dict(zip(FIELDS, avg)),
                                   **{"mcse_"+name: v for name, v in zip(FIELDS, se)}))
            current = _convergence(mode, paths, window, critical)
            checks.extend(current)
            for (arm, method), values in estimates.items():
                summary.append(_summary(arm, method, values))
            print(mode, "checks passed", sum(x["passed"] for x in current), "of", len(current), flush=True)
    settings["all_passed"] = all(c["passed"] for c in checks)
    _write(out/"trajectories.tsv", series)
    _write(out/"summary.tsv", summary)
    _write(out/"convergence.tsv", checks)
    (out/"settings.json").write_text(json.dumps(settings, indent=2, allow_nan=False)+"\n")
    return settings


def main(argv=None, *, prog=None):
    parser = argparse.ArgumentParser(prog=prog, description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    for name, default in (("families", 2048), ("generations", 20), ("reps", 384), ("workers", 1),
                          ("seed", 98147), ("window", 4)):
        parser.add_argument("--"+name, default=default, type=int)
    parser.add_argument("--scenarios", nargs="+", choices=tuple(MODES))
    settings = run(**vars(parser.parse_args(argv)))
    print("Late-window and drift checks:", "passed" if settings["all_passed"] else "stability not demonstrated")


if __name__ == "__main__":
    main()
