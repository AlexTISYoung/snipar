"""Train one external Gnomix model and predict paired chr22 pedigrees."""
import argparse
import collections
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

import yaml


REVISION = "558f9407c51b37ae5d2f6caf09eb74e2fcf52e8b"
GENERATIONS = [0, 2, 4, 6, 8, 12, 16, 20]
CONDITIONS = ["clean", "switch"]


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def save(path, report):
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def read_grid(path):
    """Validate phased GT and the exact ordered SNP key before model fitting."""
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                samples = line.rstrip().split("\t")[9:]
                break
        else:
            raise ValueError("Missing VCF header")
        if not samples or len(samples) != len(set(samples)):
            raise ValueError("Empty or duplicate VCF sample list")
        grid = []
        for line in stream:
            chrom, pos, _, ref, alt, _, status, _, fmt, *calls = line.rstrip().split("\t")
            if (chrom != "22" or status != "PASS" or fmt != "GT"
                    or ref == alt or ref not in set("ACGT") or alt not in set("ACGT")
                    or len(calls) != len(samples) or set(calls) - {"0|0", "0|1", "1|0", "1|1"}
                    or (grid and int(pos) <= grid[-1][0])):
                raise ValueError("Require ordered, complete phased biallelic PASS SNPs on 22")
            grid.append((int(pos), ref, alt))
    if not grid:
        raise ValueError("Empty VCF")
    return samples, grid


def prepare(root, panel, out):
    ref, labels = panel / "reference.vcf.gz", panel / "reference.tsv"
    donors, grid = read_grid(ref)
    pairs = [line.split("\t") for line in labels.read_text().splitlines()]
    ids, groups = zip(*pairs)
    if (len(ids) != len(donors) or set(ids) != set(donors)
            or len(set(groups)) != 3 or min(collections.Counter(groups).values()) < 10):
        raise ValueError("Expected all donors exactly once and at least ten in each of three groups")
    queries = {key: root / key / "phase" / "phased.vcf" for key in CONDITIONS}
    target_ids = None
    for query in queries.values():
        people, other = read_grid(query)
        if grid != other or set(people).intersection(donors):
            raise ValueError("Need disjoint reference and query samples on identical SNPs and alleles")
        if target_ids is not None and people != target_ids:
            raise ValueError("Query sample order differs across phase conditions")
        target_ids = people

    rows = (root / "map.tsv").read_text().splitlines()
    if not rows or rows[0] != "chrom\tpos\tcm" or len(rows) != len(grid) + 1:
        raise ValueError("Expected the exact simulation map")
    previous = -math.inf
    for row, marker in zip(rows[1:], grid):
        chrom, pos, cm = row.split("\t")
        if (chrom != "22" or int(pos) != marker[0] or not math.isfinite(float(cm))
                or float(cm) < previous):
            raise ValueError("Map and VCF disagree or cM not monotonic")
        previous = float(cm)
    genetic_map = out / "genetic_map.tsv"
    genetic_map.write_text("\n".join(rows[1:]) + "\n")
    inputs = dict(reference_sha256=digest(ref), labels_sha256=digest(labels),
                  genetic_map_sha256=digest(genetic_map), donors=len(donors),
                  markers=len(grid), targets=len(target_ids))
    return queries, (genetic_map, ref, labels), inputs


def run(source, out, stage, args):
    """Time the authors' CLI, including process startup, in a fresh child process."""
    log = out / (stage + ".log")
    cmd = [sys.executable, "-u", str(source / "gnomix.py"), *map(str, args)]
    env = os.environ.copy()
    env.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(out / "mpl"), PYTHONHASHSEED="0",
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    print("Starting", stage, flush=True)
    start = time.perf_counter()
    with log.open("w") as stream:
        with subprocess.Popen(cmd, cwd=out, stdout=stream, stderr=subprocess.STDOUT, env=env) as child:
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
    elapsed = time.perf_counter() - start
    if child.returncode != 0:
        raise RuntimeError(f"Gnomix failed during {stage}, see {log}")
    return dict(wall_seconds=round(elapsed, 3), cpu_seconds=round(usage.ru_utime + usage.ru_stime, 3),
                peak_rss_bytes=usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024))


def benchmark(gnomix, root, out, panel=None):
    source, root, out = gnomix.resolve(), root.resolve(), out.resolve()
    panel = root if panel is None else panel.resolve()
    rev = subprocess.check_output(["git", "-C", source, "rev-parse", "HEAD"], text=True).strip()
    if rev != REVISION:
        raise ValueError("Use the Gnomix revision specified in docs/gnomix.md")
    subprocess.run(["git", "-C", source, "diff", "--exit-code", "--quiet", "HEAD"], check=True)
    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    queries, training, inputs = prepare(root, panel, out)
    config = yaml.safe_load((source / "config.yaml").read_text())
    config["simulation"]["gens"] = GENERATIONS
    config["simulation"]["splits"] = {"ratios": {"train1": .8, "train2": .2, "val": 0.}}
    config["model"]["n_cores"] = 1
    (out / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    report = dict(upstream=REVISION, phase=False, generations=GENERATIONS, workers=1,
                  seed=config["seed"], config_sha256=digest(out / "config.yaml"), **inputs)
    save(out / "training.json", report)
    # Both training and pretrained jobs use the isolated config.yaml via cwd.
    train = out / "train"
    resources = {"training": run(source, out, "training", ["None", train, 22, "False", *training])}
    model = train / "models/model_chm_22/model_chm_22.pkl"
    report["model_sha256"] = digest(model)
    save(out / "training.json", report)
    save(out / "resources.json", resources)
    for condition, query in queries.items():
        folder = out / condition
        folder.mkdir()
        record = dict(report, phased_sha256=digest(query))
        save(folder / "run.json", record)
        if digest(model) != report["model_sha256"]:
            raise ValueError("Trained model changed")
        resources[condition] = run(source, out, condition, [query, folder, 22, "False", model])
        if digest(query) != record["phased_sha256"] or list(folder.glob("query_file_phased*")):
            raise ValueError("Unexpected phase change")
        record.update(fb_sha256=digest(folder / "query_results.fb"),
                      msp_sha256=digest(folder / "query_results.msp"))
        save(folder / "run.json", record)
        save(out / "resources.json", resources)
        print(condition, "ready", flush=True)


if __name__ == "__main__":
    os.umask(0o077)
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gnomix", required=True, type=Path, help="Pinned Gnomix Git checkout")
    ap.add_argument("--root", required=True, type=Path, help="Private chromosome experiment directory")
    ap.add_argument("--panel", type=Path, help="Optional donor directory with reference.vcf.gz and reference.tsv")
    ap.add_argument("--out", required=True, type=Path, help="New private directory")
    benchmark(**vars(ap.parse_args()))
