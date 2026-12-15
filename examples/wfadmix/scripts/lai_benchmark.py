"""Synthetic benchmarks for FLARE, FLARE donor clustering and STRUCTURE linkage."""

import argparse
import csv
import gzip
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from snipar.wfadmix.lai import convert

SEED = 2418
N, M, K, ALIGN = 72, 200, 3, 12
CM = .2  # distance between consecutive SNPs on each of two chromosomes


def simulate(seed, fst):
    """Independent SNPs given local source, with personal mixing proportions."""
    rng = np.random.default_rng(seed)
    p = rng.uniform(.2, .8, size=2 * M)
    scale = 1 / fst - 1
    freq = rng.beta(p * scale, (1 - p) * scale, size=(K, 2 * M))
    q = np.repeat(rng.dirichlet(np.full(K, .7), size=N), 2, axis=0)
    paths = np.empty((N * 2, M * 2), dtype=int)
    for j in range(M * 2):
        redraw = (j % M == 0) | (rng.random(2 * N) < 1 - np.exp(-10 * CM / 100))
        src = (rng.random((2 * N, 1)) > q.cumsum(axis=1)).sum(axis=1)
        paths[:, j] = np.where(redraw, src, paths[:, j - 1]) if j else src
    alleles = rng.binomial(1, freq[paths, np.arange(M * 2)])
    draws = rng.random((K, 60, M * 2))
    return paths, alleles, draws, freq


def write_vcf(path, ids, haps):
    with path.open("w") as stream:
        print("##fileformat=VCFv4.2", file=stream)
        for chrom in (1, 2):
            print(f'##contig=<ID={chrom}>', file=stream)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=stream)
        print(*"#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split(), *ids,
              file=stream, sep="\t")
        for j, values in enumerate(haps.astype(int).T):
            chrom, pos = j // M + 1, (j % M + 1) * 200000
            print(chrom, pos, f"m{j}", "A", "G", ".", "PASS", ".", "GT",
                  *(f"{a}|{b}" for a, b in values.reshape(-1, 2)), file=stream, sep="\t")


def prepare(tmp, haps, uniform, freq, scenario):
    write_vcf(tmp / "query.vcf", [f"q{i}" for i in range(N)], haps)
    n = 4 if scenario == "small" else 30
    panel = freq.copy()
    if scenario == "proxy":
        # No matched panel for C. Its proxy has shifted towards B in frequency.
        panel[2] = .3 * panel[2] + .7 * panel[1]
    ref = uniform[:, :n * 2] < panel[:, None, :]
    ids = [f"r{i}" for i in range(n * K)]
    write_vcf(tmp / "ref.vcf", ids, ref.reshape(-1, 2 * M))
    with (tmp / "panel").open("w") as f:
        for i, s in enumerate(ids):
            print(s, "ABC"[i // n], file=f)
    with (tmp / "plink.map").open("w") as f:
        for j in range(M * 2):
            print(j // M + 1, f"m{j}", (j % M) * CM, (j % M + 1) * 200000, file=f)


def run(cmd, tmp):
    start = time.perf_counter()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1")
    proc = subprocess.run(cmd, cwd=tmp, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env, timeout=600)
    if proc.returncode:
        raise RuntimeError(proc.stdout[-2000:])
    return time.perf_counter() - start


def structure(tmp, exe, haps, seed):
    def params(filename, **kw):
        (tmp / filename).write_text("".join(f"#define {k} {v}\n" for k, v in kw.items()))

    params("mainparams", MAXPOPS=K, BURNIN=250, NUMREPS=300, INFILE="input", OUTFILE="fit",
           NUMINDS=N, NUMLOCI=2 * M, PLOIDY=2, LABEL=0, POPDATA=0, POPFLAG=0,
           PHENOTYPE=0, EXTRACOLS=0, MAPDISTANCES=1, PHASED=1, ONEROWPERIND=0)
    params("extraparams", LINKAGE=1, USEPOPINFO=0, FREQSCORR=1, ADMBURNIN=50, SITEBYSITE=1,
           LOG10RSTART=-1, LOG10RMIN=-4, LOG10RMAX=1, RANDOMIZE=0, SEED=seed)
    with (tmp / "input").open("w") as f:
        print(*([-1] + [CM] * (M - 1)) * 2, file=f)
        np.savetxt(f, haps, fmt="%d")
    seconds = run([str(exe.resolve())], tmp)
    data = np.loadtxt(tmp / "fit_ss")
    if (not np.array_equal(data[:, 0], np.repeat(np.arange(1, N + 1), M * 2))
            or not np.array_equal(data[:, 1], np.tile(np.arange(1, M * 2 + 1), N))):
        raise ValueError("Unexpected STRUCTURE sample/marker order")
    p = data[:, 2:].reshape(N, M * 2, 2, K).transpose(0, 2, 1, 3).reshape(N * 2, M * 2, K)
    if not np.allclose(p.sum(axis=-1), 1, atol=.002):
        raise ValueError("Invalid STRUCTURE probabilities")
    return p.argmax(axis=-1), p.max(axis=-1), seconds


def flare(tmp, java, jar, query, ref, panel, seed, cluster_script=None):
    args = [java, "-Xmx1g", "-jar", str(jar.resolve()), f"gt={query}", f"ref={ref}",
            f"ref-panel={panel}", "map=plink.map", "min-mac=0", "min-maf=0",
            "nthreads=1", f"seed={seed}"]
    seconds = 0.
    if cluster_script:
        seconds += run([*args, "out=copy", "panel-probs=true", "panel-cm=2"], tmp)
        # The upstream script uses the global NumPy RNG for GMM initialization.
        seed_script = ("import numpy as np, runpy, sys; np.random.seed(int(sys.argv.pop(1))); "
                       "sys.argv.pop(0); runpy.run_path(sys.argv[0], run_name='__main__')")
        seconds += run([sys.executable, "-c", seed_script, str(seed), str(cluster_script.resolve()),
                        str(K), "copy.panels", "init"], tmp)
        args += ["model=init.model", "update-p=true"]
    seconds += run([*args, "out=fit", "probs=true"], tmp)
    convert(tmp / "fit.anc.vcf.gz", tmp / "calls.tsv.gz", phased=query)
    model = [line for line in (tmp / "fit.model").read_text().splitlines()
             if line and not line.startswith("#")]
    return seconds, float(model[2])


def calls(path, labels):
    with gzip.open(path, "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    n = len({r["sample"] for r in rows})
    pred = np.array([[labels.index(r["hap1"]), labels.index(r["hap2"])] for r in rows])
    conf = np.array([[r["conf1"], r["conf2"]] for r in rows], dtype=float)
    return pred.reshape(-1, n * 2).T, conf.reshape(-1, n * 2).T


def align(pred, truth, anchors, k):
    # One permutation across both chromosomes. Never select using the scored subjects.
    counts = np.zeros((k, k))
    np.add.at(counts, (pred[:anchors], truth[:anchors]), 1)
    return linear_sum_assignment(-counts)[1]


def chromosome_audit(pred, truth, anchors, learned):
    """Can one component key be trusted on both chromosomes?"""
    codes, acc = [], []
    for sites in (slice(None, M), slice(M, None)):
        p, t = pred[:, sites], truth[:, sites]
        perm = align(p, t, anchors, K) if learned else np.arange(K)
        codes.append("".join("ABC"[i] for i in perm))
        acc.append(np.mean(perm[p[anchors:]] == t[anchors:]))
    return dict(chr_permutations="/".join(codes), chr_aligned_accuracy=np.mean(acc))


def boundary_f1(true, pred):
    """One-to-one boundary matching within one marker, with chromosome resets."""
    def breaks(x):
        return np.flatnonzero(x[1:] != x[:-1])

    hits = total = 0
    for a, b in zip(true.reshape(-1, true.shape[1] // 2),
                    pred.reshape(-1, pred.shape[1] // 2)):
        x, y = breaks(a), breaks(b)
        i = j = 0
        total += len(x) + len(y)
        while i < len(x) and j < len(y):
            if x[i] < y[j] - 1:
                i += 1
            elif y[j] < x[i] - 1:
                j += 1
            else:
                hits += 1
                i += 1
                j += 1
    return 2 * hits / total if total else float("nan")


def metrics(truth, pred, conf, k):
    def count_changes(x):
        return np.count_nonzero(np.diff(x.reshape(-1, x.shape[1] // 2), axis=1))

    correct = pred == truth
    high = conf >= .9
    diff = np.eye(k)[pred] - np.eye(k)[truth]
    dose = diff.reshape(-1, 2, truth.shape[1], k).sum(axis=1)
    return dict(hap_accuracy=correct.mean(),
                worst_source_recall=min(correct[truth == i].mean() for i in range(k)),
                dose_rmse=np.sqrt(np.mean(dose ** 2)),
                global_rmse=np.sqrt(np.mean((dose.mean(axis=1) / 2) ** 2)),
                true_changes=count_changes(truth), called_changes=count_changes(pred),
                boundary_f1=boundary_f1(truth, pred), mean_conf=conf.mean(),
                high_fraction=high.mean(), high_accuracy=correct[high].mean() if high.any() else None)


def trial(args, seed, scenario):
    truth, haps, uniform, freq = simulate(seed, .04 if scenario == "weak" else .2)
    methods = ["flare"]
    if args.cluster_script:
        methods.append("cluster")
    if args.structure and scenario in ("matched", "weak"):
        methods.append("structure")
    for method in methods:
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            if method == "structure":
                gen = None
                pred, conf, secs = structure(tmp, args.structure, haps, seed)
            else:
                prepare(tmp, haps, uniform, freq, scenario)
                script = args.cluster_script if method == "cluster" else None
                secs, gen = flare(tmp, args.java, args.jar, tmp / "query.vcf", tmp / "ref.vcf",
                                  tmp / "panel", seed, script)
                labels = [f"anc_{i}" for i in range(K)] if script else list("ABC")
                pred, conf = calls(tmp / "calls.tsv.gz", labels)
            n = 2 * ALIGN
            perm = align(pred, truth, n, K) if method != "flare" else np.arange(K)
            scores = metrics(truth[n:], perm[pred[n:]], conf[n:], K)
            audit = chromosome_audit(pred, truth, n, method != "flare")
            yield dict(scenario=scenario, seed=seed, method=method, seconds=round(secs, 3), flare_gen=gen,
                       permutation="".join("ABC"[i] for i in perm), **scores, **audit)


def workbench(args):
    fixture = args.workbench.resolve()
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        with (fixture / "prepared/map.tsv").open() as f, (tmp / "plink.map").open("w") as out:
            for row in csv.DictReader(f, delimiter="\t"):
                print(row["chrom"], ".", row["cm"], row["pos"], file=out)
        secs, gen = flare(tmp, args.java, args.jar, fixture / "prepared/phased.vcf",
                          fixture / "reference.vcf", fixture / "reference.tsv", SEED)
        path = args.out / "workbench_calls.tsv.gz"
        path.write_bytes((tmp / "calls.tsv.gz").read_bytes())
    with (fixture / "truth.tsv").open() as f:
        truth = {(r["chrom"], r["pos"], r["sample"]): [r["hap1"], r["hap2"]]
                 for r in csv.DictReader(f, delimiter="\t")}
    with gzip.open(path, "rt") as f:
        target = [truth[r["chrom"], r["pos"], r["sample"]] for r in csv.DictReader(f, delimiter="\t")]
    pred, conf = calls(path, list("AB"))
    actual = (np.array(target).reshape(-1, pred.shape[0]).T == "B").astype(int)
    scores = metrics(actual, pred, conf, 2)
    return dict(scenario="workbench", seed=SEED, method="flare", seconds=round(secs, 3), flare_gen=gen,
                permutation="AB", **scores, chr_permutations="AB/AB", chr_aligned_accuracy=scores["hap_accuracy"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java", help="Name on PATH or absolute path")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--structure", type=Path, help="Patched 2.3.4 executable")
    parser.add_argument("--cluster-script", type=Path, help="FLARE create_model_file.py")
    parser.add_argument("--workbench", type=Path,
                        default=Path(__file__).resolve().parents[1] / "examples/workbench")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--replicates", type=int, default=3)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    row = workbench(args)
    with (args.out / "benchmark.tsv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(row), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
        for seed in range(SEED, SEED + args.replicates):
            for scenario in ["matched", "small", "proxy", "weak"]:
                for row in trial(args, seed, scenario):
                    writer.writerow(row)
                    f.flush()
                    print(seed, scenario, row["method"], round(float(row["hap_accuracy"]), 3), flush=True)


if __name__ == "__main__":
    main()
