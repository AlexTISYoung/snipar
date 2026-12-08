"""Compare end-to-end mixed-sibship and full imputation GWAS on chromosome 9.

Prepare a seeded cohort from the phased 1000 Genomes founder NPZ, fit both
production pipelines, then score true-dosage power. See --help for stages.
"""
import argparse
from contextlib import ExitStack
from itertools import combinations
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import h5py
import numpy as np
import pandas as pd
from scipy.stats import norm

from prepare_storage_chromosome import switching_paths
from snipar.vcf import _PhasedWriter


SEED = 20261208
THREADS = 2
SCENARIOS = ("full", "hybrid")


def save(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def prepare(work, founders):
    """Sample independent within-population parental meioses with donor reuse across families."""
    with np.load(founders) as f:
        hap, pop = f["haps"], f["population"]
        pos, cm, sid, ref, alt = [f[k] for k in ("pos", "cm", "rsid", "ref", "alt")]
    rng = np.random.default_rng(SEED)
    size = np.tile([2, 2, 2, 2, 2, 2, 3, 4], 128)
    n = len(size)
    # Within each size, balance typed mother/father/neither and phenotype completeness.
    fam = np.arange(n)
    parent = np.choose((fam // 8) % 4, [0, 1, -1, -1])
    sparse = (fam // 32) % 2 == 1
    population = rng.choice(pop, n)
    donors = np.stack([rng.choice(np.flatnonzero(pop == p), 4, replace=False) for p in population])
    rows, roles, ids, all_ids = [], [], [], []
    ped = []
    for i, k in enumerate(size):
        fid = f"F{i:04}"
        people = [fid + "_" + role for role in "pmabcd"[: 2 + k]]
        for j, name in enumerate(people):
            ped.append((fid, name, *(("0", "0") if j < 2 else people[:2])))
            if j >= 2 or j == parent[i]:
                rows.append(i)
                roles.append(j)
                ids.append(name)
                if j >= 2 and (j == 2 or not sparse[i]):
                    all_ids.append(name)
    rows, roles = np.array(rows), np.array(roles)
    pedigree = pd.DataFrame(ped, columns=["FID", "IID", "FATHER_ID", "MOTHER_ID"])
    pedigree.to_csv(work / "pedigree.txt", sep="\t", index=False)
    phen = pedigree.set_index("IID").loc[all_ids].reset_index()[["FID", "IID"]]
    fi = np.asarray([int(fid[1:]) for fid in phen.FID])
    which_child = np.array(["abcd".index(name[-1]) for name in phen.IID])
    y_rng = np.random.default_rng(SEED + 1)
    phen["Y"] = np.sqrt(0.3) * y_rng.normal(size=n)[fi] + np.sqrt(0.7) * y_rng.normal(size=len(phen))
    phen.to_csv(work / "phenotype.txt", index=False, sep="\t")
    np.savetxt(
        work / "map.txt",
        np.column_stack([pos, cm]),
        fmt=["%d", "%.10f"],
        header="pposition gposition",
        comments="",
    )
    paths = (
        switching_paths(cm, 0.01, (n, 4), rng),
        switching_paths(cm, 0.01, (n, 4, 2), rng),
        switching_paths(cm, 0.01, (len(ids),), rng),
    )
    bounds = [np.searchsorted(path[1], np.arange(len(cm) + 1)) for path in paths]
    parental, transmissions, swapped = [path[0] for path in paths]
    picks = np.unique(np.searchsorted(cm, np.linspace(cm[0], cm[-1], 48)))
    selected = set(picks)
    child_dose, parent_dose = [], []
    flipped = 0
    child_roles = 2 * np.arange(2)[None, None, :]
    names = [iid.encode() for iid in ids]
    with ExitStack() as stack:
        writer = _PhasedWriter(stack, work / "observed_9", names)
        for j in range(len(cm)):
            for (state, _, event), span in zip(paths, bounds):
                if span[j] != span[j + 1]:
                    np.bitwise_xor.at(state.ravel(), event[span[j] : span[j + 1]], 1)
            parents = hap[2 * donors + parental, j]
            offspring = parents[fam[:, None, None], child_roles + transmissions]
            if j in selected:
                child_dose.append(2 - offspring[fi, which_child].sum(axis=1))
                parent_dose.append(4 - parents[fi].sum(axis=1))
            calls = np.concatenate([parents.reshape(n, 2, 2), offspring], axis=1)[rows, roles]
            errors = rng.binomial(calls.size, 0.0005)
            if errors:
                flipped += errors
                calls.ravel()[rng.choice(calls.size, errors, replace=False)] ^= 1
            writer.write(
                b"9",
                int(pos[j]),
                sid[j].encode(),
                ref[j].encode(),
                alt[j].encode(),
                calls[np.arange(len(ids)), swapped],
                calls[np.arange(len(ids)), 1 - swapped],
            )
        writer.finish()
    np.savez_compressed(
        work / "truth.npz",
        snp=sid[picks],
        ref=ref[picks],
        child=child_dose,
        parents=parent_dose,
        fid=fi,
        iid=np.array(all_ids),
    )
    save(
        work / "cohort.json",
        dict(
            seed=SEED,
            founder_sha256=hashlib.sha256(founders.read_bytes()).hexdigest(),
            families=n,
            sizes={k: int(np.sum(size == k)) for k in (2, 3, 4)},
            typed_parents=int((parent >= 0).sum()),
            one_phenotype=int(sparse.sum()),
            phenotyped=len(phen),
            genotyped=len(ids),
            large_sibships=int((size >= 3).sum()),
            sibling_pairs=int(np.sum(size * (size - 1) // 2)),
            large_sib_pairs=int(np.sum((size * (size - 1) // 2)[size >= 3])),
            founders=len(pop),
            sites=len(cm),
            truth_sites=len(picks),
            chromosome=9,
            bp=[int(pos[0]), int(pos[-1])],
            cm=[float(cm[0]), float(cm[-1])],
            switches_per_cm=0.01,
            error_rate=0.0005,
            realized_switches=len(paths[2][2]),
            flipped_alleles=int(flipped),
        ),
    )
    print((work / "cohort.json").read_text(), flush=True)


def family_args(work, mode):
    args = [
        "--bgen",
        str(work / "observed_9"),
        "--pedigree",
        str(work / "pedigree.txt"),
        "--map",
        str(work / "map.txt"),
        "--impute",
        "--chrom",
        "9",
        "--threads",
        str(THREADS),
        "--p_error",
        ".001",
        "--min_length",
        "0",
        "--out",
        str(work / (mode + "_@")),
    ]
    if mode == "hybrid":
        args += ["--min-sibship-size", "3"]
    return args


def gwas_args(work, mode):
    args = [
        str(work / "phenotype.txt"),
        "--bgen",
        str(work / "observed_9"),
        "--imp",
        str(work / (mode + "_@")),
        "--map",
        str(work / "map.txt"),
        "--chr_range",
        "9",
        "--threads",
        str(THREADS),
        "--cpus",
        "1",
        "--vc_list",
        ".3",
        ".7",
        "--out",
        str(work / (mode + "_gwas_@")),
    ]
    if mode == "hybrid":
        args += ["--hybrid", "--pedigree", str(work / "pedigree.txt")]
    else:
        args.append("--robust")
    return args


def verify_routing(work, mode):
    ped = pd.read_csv(work / "pedigree.txt", sep="\t", dtype=str)
    groups = ped[ped.FATHER_ID != "0"].groupby("FID").IID.apply(list)
    if mode == "hybrid":
        groups = groups[groups.str.len() >= 3]
    expected_pairs = {tuple(sorted(pair)) for group in groups for pair in combinations(group, 2)}
    with h5py.File(work / f"{mode}_9.hdf5") as imp:
        assert set(imp["families"].asstr()[:]) == set(groups.index)
    with h5py.File(work / f"{mode}_9.ibd.posterior.hdf5") as ibd:
        actual = {tuple(sorted(pair)) for pair in ibd["pairs"].asstr()[:]}
        assert actual == expected_pairs and len(ibd["pairs"]) == len(expected_pairs)


def run(work, mode, repeat, stages):
    env = os.environ | dict(
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS=str(THREADS),
        VECLIB_MAXIMUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMBA_NUM_THREADS=str(THREADS),
    )
    for stage in stages:
        args = family_args(work, mode) if stage == "family" else gwas_args(work, mode)
        # Hold the random seed fixed for any stochastic preprocessing.
        entry = (
            "import runpy,numpy as np;np.random.seed(20261208);"
            f"runpy.run_module('snipar.scripts.{stage}',run_name='__main__')"
        )
        cmd = [sys.executable, "-c", entry, *args]
        path = work / f"{mode}_{stage}_{repeat}.log"
        start = time.perf_counter()
        with path.open("w") as log:
            ret = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
        if ret.returncode:
            raise RuntimeError(path.read_text()[-4500:])
        elapsed = time.perf_counter() - start
        if stage == "family":
            verify_routing(work, mode)
        save(
            path.with_suffix(".json"),
            dict(stage=stage, mode=mode, repeat=repeat, seconds=elapsed, command=cmd),
        )
        print(mode, stage, repeat, round(elapsed, 2), flush=True)


def stats(work, mode):
    with h5py.File(work / f"{mode}_gwas_9.sumstats.hdf5") as h:
        variants = h["bim"].asstr()[:]
        return pd.DataFrame(
            dict(
                snp=variants[:, 1],
                a1=variants[:, 3],
                a2=variants[:, 4],
                beta=h["estimate"][:, 0],
                se=h["estimate_ses"][:, 0],
            )
        ).set_index("snp")


def fit_influence(frame, slmm):
    """Expose the exact weights computed at a single-SNP GLS call (for validation only)."""
    state = frame.f_locals
    if frame.f_code is slmm.LinearMixedModel.robust_est.__code__:
        columns, covariance = state["weights"], state["covariance"]
        combine = slmm._combine_direct_effects
    else:
        fit, active = state["self"], state["active"]
        columns = np.zeros((fit.model.n, len(active)))
        for i, g in enumerate(active):
            columns[fit.groups[g].rows, i] = state["weights"][g][:, 0]
        covariance = state["covariance"][0][np.ix_(active, active)]
        combine = (
            slmm._combine_overlapping_effects
            if active[-1] >= fit.n_baseline
            else slmm._combine_direct_effects
        )
    mixture = np.array([combine(row, covariance)[0] for row in np.eye(len(covariance))])
    return columns @ mixture


def power(work, mode):
    """Recover actual phenotype weights after running the normal chromosome-wide HMM."""
    from unittest.mock import patch
    from snipar import gwas, slmm
    from snipar.scripts import gwas as cli

    phenotype = pd.read_csv(work / "phenotype.txt", sep="\t")
    truth = np.load(work / "truth.npz")
    ids = pd.Index(phenotype.IID)
    np.testing.assert_array_equal(ids, truth["iid"])
    full_scan = stats(work, mode)
    targets = {s: j for j, s in enumerate(truth["snp"])}
    weights = np.full((len(targets), len(ids)), np.nan)
    original_batch = gwas.process_batch
    prepare_groups = slmm.ObservedRobustGLS._prepare
    codes = {slmm.LinearMixedModel.robust_est.__code__, slmm.ObservedRobustGLS.fit.__code__}

    def enable_weights(fit, joint):
        prepare_groups(fit, joint)
        fit.use_weights = [True] * len(fit.groups)

    def selected_fit(matched, *args, worker_state, **kwargs):
        results = []
        for j, name in enumerate(matched.sid):
            if name not in targets:
                continue
            index = targets[name]
            recorded = []

            def collect(frame, event, answer):
                if event == "return" and frame.f_code in codes and answer is not None:
                    recorded.append(fit_influence(frame, slmm))

            prev = sys.getprofile()
            try:
                sys.setprofile(collect)
                fit = original_batch(matched.subset([j]), *args, worker_state=worker_state, **kwargs)
            finally:
                sys.setprofile(prev)
            if len(recorded) != 1 or len(fit[1]) != 1:
                raise RuntimeError(f"Cannot recover a unique effect at {name}")
            ordered_rows = ids.get_indexer(worker_state["model_ids"])
            assert np.all(ordered_rows >= 0) and len(np.unique(ordered_rows)) == len(ordered_rows)
            w = np.zeros(len(ids))
            w[ordered_rows] = recorded[0]
            se = np.sqrt(0.7 * (w @ w) + 0.3 * np.sum(np.bincount(truth["fid"], w) ** 2))
            row = full_scan.loc[name]
            np.testing.assert_allclose(w @ phenotype.Y, row.beta, rtol=1e-5, atol=5e-8)
            np.testing.assert_allclose(se, row.se, rtol=2e-6)
            assert row.a1 == truth["ref"][index] or row.a2 == truth["ref"][index]
            weights[index] = w if row.a1 == truth["ref"][index] else -w
            results.append(fit)
        if not results:
            return [], [], None, None, None
        return tuple(np.concatenate(cols, axis=0) for cols in zip(*results))

    args = gwas_args(work, mode)
    args[args.index("--out") + 1] = str(work / (mode + "_validation_@"))
    with patch.object(gwas, "process_batch", selected_fit), patch.object(
        slmm.ObservedRobustGLS, "_prepare", enable_weights
    ):
        cli.main(cli.parser.parse_args(args))
    assert np.all(np.isfinite(weights))
    np.savez_compressed(work / f"{mode}_weights.npz", weights=weights)


def large_family_concordance(work):
    """Compare the robust imputation fields after matching shared families and ordered markers."""
    with h5py.File(work / "full_9.hdf5") as full, h5py.File(work / "hybrid_9.hdf5") as hybrid:
        np.testing.assert_array_equal(full["bim_values"][:], hybrid["bim_values"][:])
        shared = hybrid["families"].asstr()[:]
        index = pd.Index(full["families"].asstr()[:]).get_indexer(shared)
        assert min(index) >= 0 and len(np.unique(index)) == len(shared)
        count_name = "num_observed_parental_alleles"
        dose_name = "robust_imputed_par_gts"
        nsnp = full[count_name].shape[1]
        records = dict(
            shared_families=len(shared),
            markers=nsnp,
            cells=len(shared) * nsnp,
            both_counts_finite=0,
            exact_counts=0,
            full_only_count4=0,
            hybrid_only_count4=0,
            both_count4=0,
            both_count4_dosages_finite=0,
            exact_dosages_when_both_count4=0,
        )
        for first in range(0, nsnp, 512):
            block = slice(first, min(first + 512, nsnp))
            full_count = full[count_name][:, block][index]
            selective_count = hybrid[count_name][:, block]
            both = np.isfinite(full_count) & np.isfinite(selective_count)
            records["both_counts_finite"] += int(both.sum())
            records["exact_counts"] += int(((full_count == selective_count) & both).sum())
            full4, selective4 = full_count == 4, selective_count == 4
            records["full_only_count4"] += int((full4 & ~selective4).sum())
            records["hybrid_only_count4"] += int((selective4 & ~full4).sum())
            records["both_count4"] += int((full4 & selective4).sum())
            full_dose = full[dose_name][:, block][index]
            selective_dose = hybrid[dose_name][:, block]
            complete = full4 & selective4 & np.isfinite(full_dose) & np.isfinite(selective_dose)
            records["both_count4_dosages_finite"] += int(complete.sum())
            records["exact_dosages_when_both_count4"] += int(((full_dose == selective_dose) & complete).sum())
    return records


def report(work, output):
    output.mkdir(parents=True, exist_ok=True)
    cohort = json.loads((work / "cohort.json").read_text())
    timings = pd.DataFrame([json.loads(path.read_text()) for path in work.glob("*_*_[0-9]*.json")])
    timings.to_json(output / "commands.json", orient="records", indent=2)
    times = timings.query("repeat > 0").pivot(index=["repeat", "mode"], columns="stage", values="seconds")
    times = times.reindex(columns=["family", "gwas"])
    if times.isna().any().any():
        raise ValueError("Finish every timed pipeline first")
    times["total"] = times.family + times.gwas
    times.to_csv(output / "timings.tsv", sep="\t")
    summary_time = times.groupby("mode").median()
    a, b = [stats(work, m) for m in SCENARIOS]
    variants = a.join(b, how="outer", lsuffix="_full", rsuffix="_hybrid")
    common = variants.loc[(variants.se_full > 0) & (variants.se_hybrid > 0)].copy()
    identical = (common.a1_full == common.a1_hybrid) & (common.a2_full == common.a2_hybrid)
    reverse = (common.a1_full == common.a2_hybrid) & (common.a2_full == common.a1_hybrid)
    assert (identical | reverse).all()
    aligned = common.beta_hybrid.where(identical, -common.beta_hybrid)
    relative = (common.se_full / common.se_hybrid) ** 2
    variants.to_csv(output / "chromosome.tsv.gz", sep="\t")
    truth = np.load(work / "truth.npz")
    W = np.stack([np.load(work / f"{m}_weights.npz")["weights"] for m in SCENARIOS])
    se = np.stack([x.loc[truth["snp"], "se"].to_numpy() for x in (a, b)])
    signal = np.einsum("msi,si->ms", W, truth["child"])
    parent = np.einsum("msi,si->ms", W, truth["parents"])
    crit = norm.isf(2.5e-8)
    # Choose the same underlying effect at each locus for both methods.
    # Calibrated with the measured response to TRUE dosage under full imputation.
    beta80 = (crit + norm.ppf(0.80)) * se[0] / signal[0]
    cases = {
        "null_5pct": (np.zeros_like(se), norm.isf(0.025)),
        "both_parental_0.25_no_DGE_5pct": (0.25 * parent, norm.isf(0.025)),
        "DGE_0.20": (0.2 * signal, crit),
        "DGE_full80": (beta80 * signal, crit),
        "DGE_full80_parental_0.25": (beta80 * signal + 0.25 * parent, crit),
    }
    reps = 30000
    rng = np.random.default_rng(SEED + 2)
    totals = {k: np.zeros_like(se) for k in cases}
    sampling = {k: [] for k in cases}
    sumz = np.zeros_like(se)
    sumz2 = np.zeros_like(se)
    for start in range(0, reps, 256):
        n = min(reps - start, 256)
        residual = np.sqrt(0.7) * rng.normal(size=(W.shape[-1], n))
        residual += np.sqrt(0.3) * rng.normal(size=(cohort["families"], n))[truth["fid"]]
        z = (W.reshape(-1, W.shape[-1]) @ residual).reshape((*se.shape, n)) / se[..., None]
        sumz += z.sum(axis=-1)
        sumz2 += (z * z).sum(axis=-1)
        for k, (mu, threshold) in cases.items():
            flags = np.abs(z + (mu / se)[..., None]) > threshold
            sampling[k].append(flags.mean(axis=1))
            totals[k] += flags.sum(axis=-1)
    sites = pd.DataFrame(dict(snp=truth["snp"], full80_true_beta=beta80))
    estimates = []
    for k, (mu, threshold) in cases.items():
        exact = norm.sf(threshold - mu / se) + norm.cdf(-threshold - mu / se)
        repeats = np.concatenate(sampling[k], axis=-1)
        delta = repeats[1] - repeats[0]
        for j, m in enumerate(SCENARIOS):
            sites[k + "_exact_" + m] = exact[j]
            sites[k + "_mc_" + m] = totals[k][j] / reps
        estimates.append(
            dict(
                scenario=k,
                loci=len(sites),
                draws=reps,
                exact_full=exact[0].mean(),
                exact_hybrid=exact[1].mean(),
                empirical_full=repeats[0].mean(),
                empirical_hybrid=repeats[1].mean(),
                exact_difference=(exact[1] - exact[0]).mean(),
                empirical_difference=delta.mean(),
                paired_difference_mcse=delta.std(ddof=1) / np.sqrt(reps),
            )
        )
    sd = np.sqrt((sumz2 - sumz**2 / reps) / (reps - 1))
    for j, m in enumerate(SCENARIOS):
        sites["se_" + m] = se[j]
        sites["true_dosage_slope_" + m] = signal[j]
        sites["parental_slope_" + m] = parent[j]
        sites["sd_over_se_" + m] = sd[j]
    sites.to_csv(output / "power_by_snp.tsv", sep="\t", index=False)
    pd.DataFrame(estimates).to_csv(output / "power.tsv", sep="\t", index=False)
    n_families = {}
    for m in SCENARIOS:
        verify_routing(work, m)
        with h5py.File(work / f"{m}_9.hdf5") as h:
            n_families[m] = len(h["families"])
    details = dict(
        cohort=cohort,
        imputed_families=n_families,
        large_family_concordance=large_family_concordance(work),
        matched=len(common),
        estimable=dict(full=int((a.se > 0).sum()), hybrid=int((b.se > 0).sum())),
        relative_information=float(
            (1 / common.se_hybrid.astype(float) ** 2).sum() / (1 / common.se_full.astype(float) ** 2).sum()
        ),
        relative_information_quantiles={str(q): float(relative.quantile(q)) for q in (0, 0.1, 0.5, 0.9, 1)},
        effect_correlation=float(common.beta_full.corr(aligned)),
        mean_sd_over_se=dict(zip(SCENARIOS, map(float, sd.mean(axis=1)))),
        means_true_direct_response=dict(zip(SCENARIOS, map(float, signal.mean(axis=1)))),
        imputation_bytes={m: (work / f"{m}_9.hdf5").stat().st_size for m in SCENARIOS},
        preprocessing_bytes={
            m: sum(
                (work / (m + suffix)).stat().st_size
                for suffix in (
                    "_9.hdf5",
                    "_9.ibd.segments.gz",
                    "_9.ibd.origin.hdf5",
                    "_9.ibd.posterior.hdf5",
                    "_genome.ibd.relatedness.tsv.gz",
                )
            )
            for m in SCENARIOS
        },
        median_seconds=summary_time.to_dict(orient="index"),
        minimum_seconds=times.groupby("mode").min().to_dict(orient="index"),
        maximum_seconds=times.groupby("mode").max().to_dict(orient="index"),
        repeats=int(len(times) / 2),
        kernel=platform.platform(),
        python=platform.python_version(),
        numpy=np.__version__,
        threads=THREADS,
        gwas_workers=1,
        genotype_seed=SEED,
        phenotype_seed=SEED + 1,
        mc_seed=SEED + 2,
        critical_z=float(crit),
        variance_family=0.3,
        variance_individual=0.7,
    )
    save(output / "summary.json", details)
    print(json.dumps(details, indent=2))
    print(pd.DataFrame(estimates).to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--founders", type=Path)
    ap.add_argument(
        "--stage", choices=["prepare", "family", "gwas", "pipeline", "power", "report"], required=True
    )
    ap.add_argument("--mode", choices=SCENARIOS, default="full")
    ap.add_argument("--repeat", type=int, default=0, help="Use 0 for warm-up and 1+ for timed repeats.")
    ap.add_argument("--output", type=Path)
    a = ap.parse_args()
    if a.stage == "prepare" and a.founders is None:
        ap.error("--stage prepare requires --founders")
    if a.stage == "report" and a.output is None:
        ap.error("--stage report requires --output")
    work = a.work.resolve()
    work.mkdir(exist_ok=True, parents=True)
    if a.stage == "prepare":
        prepare(work, a.founders)
    elif a.stage in ("family", "gwas", "pipeline"):
        run(work, a.mode, a.repeat, ("family", "gwas") if a.stage == "pipeline" else [a.stage])
    elif a.stage == "power":
        power(work, a.mode)
    else:
        report(work, a.output)


if __name__ == "__main__":
    main()
