"""Time two SNIPar builds and compare their family-pipeline output payloads."""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import sys

import h5py
import numpy as np

from profile_1000g_eur import timed_command


_CASES = ("k2-vcf", "k2-bed", "k5-bgen")
_ENTRY = ("import numpy as np, runpy; np.random.seed(20261128); "
          "runpy.run_module('snipar.scripts.family', run_name='__main__')")
_SUFFIXES = (".ibd.segments.gz", ".ibdmatrix.gz", ".ibd.posterior.hdf5", ".hdf5", ".l2.ldscore.gz")


def _array_digest(value):
    return hashlib.sha256(np.ascontiguousarray(value).view(np.uint8)).hexdigest()


def _payload(path):
    if path.suffix != ".hdf5":
        digest = hashlib.sha256()
        with gzip.open(path, "rb") as stream:
            for block in iter(lambda: stream.read(2**20), b""):
                digest.update(block)
        return digest.hexdigest()
    with h5py.File(path, "r") as source:
        datasets = {}
        for key, dataset in source.items():
            digest = hashlib.sha256()
            if dataset.ndim == 0:
                digest.update(np.ascontiguousarray(dataset[()]).view(np.uint8))
            else:
                row_bytes = max(1, dataset.dtype.itemsize * int(np.prod(dataset.shape[1:])))
                width = max(1, 2**20 // row_bytes)
                for start in range(0, len(dataset), width):
                    digest.update(np.ascontiguousarray(dataset[start:start + width]).view(np.uint8))
            datasets[key] = dataset.dtype.str, dataset.shape, digest.hexdigest()
        attrs = {key: (np.asarray(value).dtype.str, np.shape(value), _array_digest(value))
                 for key, value in source.attrs.items()}
    return datasets, attrs


def _command(fixture, case, destination, threads):
    size, kind = case.split("-")
    data = fixture / "data" / size
    sources = {
        "vcf": data / "beagle" / "beagle.vcf.gz",
        "bed": data / "chr_22",
        "bgen": fixture / "imputation" / "genotypes" / size / "statistical" / "genotypes",
    }
    command = [sys.executable, "-P", "-c", _ENTRY, "--" + kind, str(sources[kind]),
               "--pedigree", str(data / "pedigree.txt"), "--map", str(data / "map.txt"),
               "--p_error", ".001", "--min_length", "0", "--no-quality-filter", "--threads", str(threads),
               "--impute", "--ld_out", "--ibdmatrix", "--out", str(destination / "chr_@")]
    if kind == "vcf":
        command.extend(("--parent-origin-out", str(destination / "offspring.vcf.gz")))
    return command


def _trial(args, case, label, stage, reference=None):
    destination = args.output / case / f"{label}-{stage}"
    destination.mkdir(parents=True)
    environment = os.environ | {
        "PYTHONPATH": str(getattr(args, label)), "NUMBA_CACHE_DIR": str(args.output / "cache" / label),
        "NUMBA_NUM_THREADS": str(args.threads), "OMP_NUM_THREADS": str(args.threads), "OPENBLAS_NUM_THREADS": "1",
    }
    command = _command(args.fixture, case, destination, args.threads)
    timing = timed_command(command, destination / "run.log", environment)
    outputs = {f"chr_22{suffix}" for suffix in _SUFFIXES}
    outputs.add("chr_genome.ibd.relatedness.tsv.gz")
    if not case.endswith("-bed"):
        outputs.add("chr_22.ibd.origin.hdf5")
    if case.endswith("-vcf"):
        outputs.add("offspring.vcf.gz")
    produced = {path.name for path in destination.iterdir() if path.suffix in {".gz", ".hdf5"}}
    if produced != outputs:
        raise ValueError(f"Unexpected output file set in {destination}: {sorted(produced ^ outputs)}")
    payloads = {name: _payload(destination / name) for name in sorted(outputs)}
    result = dict(command=command, timing=timing, payloads=payloads)
    (destination / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    if reference is not None:
        changed = [name for name in payloads if payloads[name] != reference[name]]
        if changed:
            raise ValueError(f"Output payloads differ in {destination}: {', '.join(changed)}")
    if stage != "warm":
        for name in outputs:
            (destination / name).unlink()
    print(f"{case} {label} {stage}: {timing['seconds']:.3f} s", flush=True)
    return timing, payloads


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for path in ("fixture", "baseline", "candidate", "output"):
        parser.add_argument(path, type=lambda value: Path(value).resolve())
    parser.add_argument("--cases", nargs="+", choices=_CASES, default=_CASES)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    if args.threads < 1 or args.rounds < 1:
        parser.error("Threads and rounds must be positive")
    for label in ("baseline", "candidate"):
        (args.output / "cache" / label).mkdir(parents=True)
    results = {}
    for case in args.cases:
        _, reference = _trial(args, case, "baseline", "warm")
        _trial(args, case, "candidate", "warm", reference)
        trials = {"baseline": [], "candidate": []}
        for index in range(args.rounds):
            labels = tuple(trials) if index % 2 == 0 else tuple(reversed(trials))
            for label in labels:
                timing, _ = _trial(args, case, label, index + 1, reference)
                trials[label].append(timing)
        results[case] = {"compared_files": len(reference), "trials": trials,
                         "medians": {label: {key: median(row[key] for row in measures)
                                            for key in ("seconds", "peak_rss_mib")}
                                     for label, measures in trials.items()}}
        (args.output / "summary.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
