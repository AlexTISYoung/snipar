"""Time the installed family_ld.py score command with synthetic Mendelian families.

Default job uses native phased BGEN (lossless single-bit hard calls) and PLINK
BED for the same diploid samples. For a source-file sensitivity use
--extra-people or --bits 8. For repeat runs, keep the generated files in the
working directory. Timed subprocesses run the real installed console script
and instrument selected function boundaries without altering their arithmetic.

Run in the Python environment containing the installed score command. The
benchmark README gives commands to reproduce the published timing series.
Input generation is outside the timer. Each invocation appends rows to the
same TSV and preserves the working inputs/caches for subsequent comparisons.
"""
import argparse
from contextlib import contextmanager, ExitStack
import csv
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import resource
import runpy
import struct
import subprocess
import sys
import tempfile
import time
import zlib


FIELDS = (
    "runner format source_bits source_samples extra_people source_sites n_rows n_causal "
    "trio sibling phased_duo n_half_a n_half_b probes probe_block threads repeat "
    "kernel_s dosage_read_s duo_hmm_s command_s other_command_s peak_rss_mib numpy "
    "peak_temp_mib_sampled input_mib identical_cache_arrays default_batch_compared "
    "max_abs_diff_ld max_abs_diff_ld_even max_abs_diff_ld_odd ru_utime ru_stime "
    "ru_minflt ru_majflt ru_inblock ru_oublock available_bytes_before available_bytes_after wall_s"
).split()
THREAD_LIMITS = (
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMBA_NUM_THREADS",
    "BLIS_NUM_THREADS",
)


def planned_rows(n):
    if n < 400 or n % 40:
        raise ValueError("Use a multiple of 40 probands")
    # A generic illustrative mixture. All count fractions are per proband row.
    return n * 9 // 20, n // 2, n // 20


def prepare(prefix, n, m, bits, extra):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if prefix.with_suffix(".ready").exists():
        return
    # Publish a complete fixture before marking it ready so interrupted input
    # generation can be retried in the same working directory.
    with tempfile.TemporaryDirectory(dir=prefix.parent) as tmp:
        staged = Path(tmp) / prefix.name
        make_fixture(staged, n, m, bits, extra)
        for suffix in (".fam", ".bim", ".bed", ".bgen", ".ped", ".ready"):
            staged.with_suffix(suffix).replace(prefix.with_suffix(suffix))


def make_fixture(prefix, n, m, bits, extra):
    import numpy as np
    from snipar.vcf import _BedWriter, _PhasedWriter, _string16

    ready = prefix.with_suffix(".ready")
    sib, duo, trio = planned_rows(n)
    siblings = sib // 2
    families = siblings + duo + trio
    fam_of_child = np.repeat(
        np.arange(families), np.r_[np.full(siblings, 2), np.ones(duo + trio, dtype=int)]
    )
    child_names = [f"C{i:07d}" for i in range(n)]
    fathers = [f"P{i:07d}" for i in range(families)]
    mothers = [f"M{i:07d}" for i in range(families)]
    names = (
        child_names + fathers[siblings:] + mothers[siblings + duo :] + [f"X{i:07d}" for i in range(extra)]
    )
    samples = [s.encode() for s in names]
    with prefix.with_suffix(".ped").open("w") as f:
        f.write("FID IID FATHER_ID MOTHER_ID\n")
        for i, family in enumerate(fam_of_child):
            f.write(f"F{family} {child_names[i]} {fathers[family]} {mothers[family]}\n")

    # A chromosome-length segment of 10 kb-spaced markers. Sample ancestry-independent
    # alleles and gene-drop using a fixed parental phase frame in each family.
    rng = np.random.default_rng(944 + n)
    extra_rng = np.random.default_rng(337 + n)
    origin = rng.integers(0, 2, size=(2, n))
    with ExitStack() as stack:
        bed = _BedWriter(stack, prefix, samples)
        phased = _PhasedWriter(stack, prefix, samples)
        if bits == 8:
            raw = np.empty(10 + 3 * len(samples), dtype=np.uint8)
            raw[:8] = np.frombuffer(struct.pack("<IHBB", len(samples), 2, 2, 2), dtype=np.uint8)
            raw[8 : 8 + len(samples)] = 2
            raw[8 + len(samples) : 10 + len(samples)] = (1, 8)
            probabilities = raw[10 + len(samples) :].reshape(-1, 2)
        for j in range(m):
            frequency = rng.uniform(0.10, 0.45)
            f0, f1, m0, m1 = rng.random((4, families)) < frequency
            origin ^= rng.random((2, n)) < 1.0e-4
            ga = np.where(origin[0], f1[fam_of_child], f0[fam_of_child])
            gb = np.where(origin[1], m1[fam_of_child], m0[fam_of_child])
            a = np.concatenate(
                (
                    ga,
                    f0[siblings:],
                    m0[siblings + duo :],
                    extra_rng.random(extra) < frequency,
                )
            ).astype("i1")
            b = np.concatenate(
                (
                    gb,
                    f1[siblings:],
                    m1[siblings + duo :],
                    extra_rng.random(extra) < frequency,
                )
            ).astype("i1")
            pos = (j + 1) * 10000
            name = f"marker{j+1}".encode()
            bed.write(b"1", pos, name, b"A", b"C", a, b)
            if bits == 1:
                phased.write(b"1", pos, name, b"A", b"C", a, b)
            else:
                probabilities[:, 0] = np.where(a == 0, np.uint8(255), np.uint8(0))
                probabilities[:, 1] = np.where(b == 0, np.uint8(255), np.uint8(0))
                compressed = zlib.compress(raw, level=1)
                phased.file.write(
                    b"".join(
                        (
                            _string16(name),
                            _string16(name),
                            _string16(b"1"),
                            struct.pack("<IHI", pos, 2, 1),
                            b"A",
                            struct.pack("<I", 1),
                            b"C",
                            struct.pack("<II", len(compressed) + 4, len(raw)),
                            compressed,
                        )
                    )
                )
                phased.count += 1
        phased.finish()
    ready.write_text(
        json.dumps(
            {
                "source_samples": len(names),
                "proband_rows_bgen": n,
                "proband_rows_bed": sib + trio,
                "sib_rows": sib,
                "duo_rows": duo,
                "trio_rows": trio,
                "extra_people": extra,
                "source_sites": m,
                "bits": bits,
            }
        )
    )


def check_source_files(prefix):
    """Read dimensions and phased probability precision from the physical inputs."""
    expected = json.loads(prefix.with_suffix(".ready").read_text())
    n, m, bits = expected["source_samples"], expected["source_sites"], expected["bits"]
    with prefix.with_suffix(".bgen").open("rb") as f:
        offset, header_size, file_m, file_n, magic = struct.unpack("<4I4s", f.read(20))
        f.seek(header_size)
        flags = struct.unpack("<I", f.read(4))[0]
        if (file_n, file_m, magic, flags) != (n, m, b"bgen", (1 << 31) | 9):
            raise ValueError("Unexpected BGEN dimensions, layout, or compression")
        f.seek(offset + 4)

        def skip_string(length_format):
            length = struct.unpack(length_format, f.read(struct.calcsize(length_format)))[0]
            f.seek(length, 1)

        for _ in range(3):
            skip_string("<H")
        f.seek(6, 1)  # position and allele count
        skip_string("<I")
        skip_string("<I")
        compressed, uncompressed = struct.unpack("<II", f.read(8))
        raw = zlib.decompress(f.read(compressed - 4))
        if len(raw) != uncompressed or raw[8 + n : 10 + n] != bytes([1, bits]):
            raise ValueError("Unexpected BGEN phase or probability bit depth")
    with prefix.with_suffix(".fam").open("rb") as f:
        bed_n = sum(1 for _ in f)
    with prefix.with_suffix(".bim").open("rb") as f:
        bed_m = sum(1 for _ in f)
    with prefix.with_suffix(".bed").open("rb") as f:
        magic = f.read(3)
        size = f.seek(0, 2)
    if (bed_n, bed_m, magic, size) != (n, m, b"\x6c\x1b\x01", 3 + (n + 3) // 4 * m):
        raise ValueError("Unexpected BED metadata or packed file length")


def profile(cli, args, record):
    import numpy as np
    from snipar import family_ld_reference as ref
    from snipar.imputation import duo_transmit

    stages = {"kernel_s": 0.0, "dosage_read_s": 0.0, "duo_hmm_s": 0.0}
    batches = []
    batch_plan = duo_transmit.plan_batches
    kernel_usage = {}

    def record_batches(marker_count, *args, **kwargs):
        workers, width = batch_plan(marker_count, *args, **kwargs)
        batches.append(
            dict(
                source_sites=marker_count,
                batch_width=width,
                memory_budget_bytes=kwargs.get("memory_limit"),
            )
        )
        return workers, width

    duo_transmit.plan_batches = record_batches
    core = ref.score_contrasts

    def score(*args, **kwargs):
        import psutil

        start_vm = psutil.virtual_memory().available
        before = resource.getrusage(resource.RUSAGE_SELF)
        start = time.perf_counter()
        result = core(*args, **kwargs)
        stages["kernel_s"] += time.perf_counter() - start
        after = resource.getrusage(resource.RUSAGE_SELF)
        kernel_usage.update(
            {
                k: getattr(after, k) - getattr(before, k)
                for k in (
                    "ru_utime",
                    "ru_stime",
                    "ru_minflt",
                    "ru_majflt",
                    "ru_inblock",
                    "ru_oublock",
                )
            }
        )
        kernel_usage.update(
            available_bytes_before=start_vm,
            available_bytes_after=psutil.virtual_memory().available,
        )
        return result

    ref.score_contrasts = score
    source = ref._source

    def open_source(*args, **kwargs):
        f, ids, metadata, phased, read = source(*args, **kwargs)

        def block(*args, **kwargs):
            start = time.perf_counter()
            arr = read(*args, **kwargs)
            stages["dosage_read_s"] += time.perf_counter() - start
            return arr

        return f, ids, metadata, phased, block

    ref._source = open_source
    hmm = duo_transmit.prepare_duo_transmissions

    @contextmanager
    def timed_hmm(*args, **kwargs):
        start = time.perf_counter()
        with hmm(*args, **kwargs) as table:
            stages["duo_hmm_s"] += time.perf_counter() - start
            yield table

    duo_transmit.prepare_duo_transmissions = timed_hmm
    sys.argv = [str(cli), *args]
    started = time.perf_counter()
    try:
        runpy.run_path(str(cli), run_name="__main__")
    except SystemExit as err:
        if err.code not in (0, None):
            raise
    stages["command_s"] = time.perf_counter() - started
    stages["other_command_s"] = stages["command_s"] - sum(
        stages[k] for k in ["duo_hmm_s", "dosage_read_s", "kernel_s"]
    )
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    stages["peak_rss_mib"] = rss / (1024**2 if sys.platform == "darwin" else 1024)
    stages["numpy"] = np.__version__
    record.write_text(json.dumps(stages))
    if batches:
        record.with_name("hmm_batches.json").write_text(json.dumps(batches))
    record.with_name("kernel_resources.json").write_text(json.dumps(kernel_usage))


def run_one(
    cli,
    prefix,
    fmt,
    probes,
    threads,
    output,
    scratch,
    repeat,
    direct_only,
    score_sites,
    probe_block,
):
    import numpy as np

    meta = json.loads(prefix.with_suffix(".ready").read_text())
    cache = scratch / "scores.npz"
    profile_file = scratch / "profile.json"
    argv = [
        "score",
        "--" + fmt,
        str(prefix),
        "--pedigree",
        str(prefix.with_suffix(".ped")),
        "--probes",
        str(probes),
        "--threads",
        str(threads),
        "--probe-block",
        str(probe_block),
        "--out",
        str(cache),
        "--tmpdir",
        str(scratch),
    ]
    expected_sites = meta["source_sites"]
    if score_sites is not None:
        if not 0 < score_sites <= expected_sites:
            raise ValueError("--score-sites must be positive and <= each source size")
        subset = np.linspace(0, expected_sites - 1, score_sites, dtype=int)
        expected_sites = score_sites
        # Unit effect scales suffice for timing this manifest restriction. The
        # HMM still sees every source variant, while the sketch sees the subset.
        manifest = scratch / "manifest.tsv"
        with manifest.open("w") as f:
            f.write("CHR SNP A1 A2 SCALE\n")
            for i in subset:
                f.write(f"1 marker{i+1} A C 1\n")
        argv.extend(["--scale-file", str(manifest)])
    env = os.environ.copy()
    env.update(
        TMPDIR=str(scratch),
        NUMBA_CACHE_DIR=str(scratch.parent / "numba-cache"),
        PYTHONDONTWRITEBYTECODE="1",
    )
    for key in THREAD_LIMITS:
        env[key] = str(threads)
    if direct_only:
        if not cache.is_file():
            raise ValueError(f"Run the matching profiled case first to produce {cache}")
        direct = scratch / "scores-direct.npz"
        argv[argv.index("--out") + 1] = str(direct)
        start = time.perf_counter()
        with (scratch / "cli-direct.log").open("w") as log:
            subprocess.run(
                [str(cli), *argv],
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        wall = time.perf_counter() - start
        with np.load(cache) as profiled, np.load(direct) as native:
            if set(native.files) != set(profiled.files) or any(
                not np.array_equal(native[k], profiled[k]) for k in native
            ):
                raise ValueError("Plain installed CLI returned different scores than profiled command")
        row = dict(
            runner="direct",
            probe_block=probe_block,
            format=fmt,
            source_bits=meta["bits"] if fmt == "bgen" else 2,
            source_samples=meta["source_samples"],
            extra_people=meta["extra_people"],
            source_sites=meta["source_sites"],
            n_causal=expected_sites,
            n_rows=meta["proband_rows_" + fmt],
            threads=threads,
            probes=probes,
            repeat=repeat,
            wall_s=wall,
            identical_cache_arrays=True,
        )
        write_row(output, row)
        print(
            f'Uninstrumented {fmt}, {row["n_rows"]:,} × {row["source_sites"]:,}: {wall:.2f} s',
            flush=True,
        )
        return
    command = [
        sys.executable,
        str(Path(__file__).resolve()),
        "_profile",
        str(cli),
        str(profile_file),
        *argv,
    ]
    start = time.perf_counter()
    with (scratch / "cli.log").open("w") as log:
        child = subprocess.Popen(command, env=env, stdout=log, stderr=subprocess.STDOUT)
        peak_temp = 0
        while child.poll() is None:
            size = 0
            for dirpath, _, names in os.walk(scratch):
                for name in names:
                    if name not in {
                        "scores.npz",
                        "cli.log",
                        "profile.json",
                        "manifest.tsv",
                        "scores-direct.npz",
                        "cli-direct.log",
                        "hmm_batches.json",
                        "kernel_resources.json",
                    }:
                        try:
                            size += (Path(dirpath) / name).stat().st_size
                        except FileNotFoundError:
                            pass
            peak_temp = max(peak_temp, size)
            time.sleep(0.15)
    wall = time.perf_counter() - start
    if child.returncode:
        raise RuntimeError((scratch / "cli.log").read_text()[-3000:])
    result = json.loads(profile_file.read_text())
    with np.load(cache) as c:
        counts = {
            k: int(c[k])
            for k in [
                "n_rows",
                "n_causal",
                "trio",
                "sibling",
                "phased_duo",
                "n_half_a",
                "n_half_b",
            ]
        }
        if not np.isfinite(c["ld"]).all():
            raise ValueError("Unexpected nonfinite LD in the timing run")
    if counts["n_rows"] != meta["proband_rows_" + fmt] or counts["n_causal"] != expected_sites:
        raise ValueError((counts, meta))
    row = dict(
        runner="profiled",
        probe_block=probe_block,
        format=fmt,
        source_bits=(meta["bits"] if fmt == "bgen" else 2),
        source_samples=meta["source_samples"],
        extra_people=meta["extra_people"],
        source_sites=meta["source_sites"],
        **counts,
        probes=probes,
        threads=threads,
        repeat=repeat,
        wall_s=wall,
        **result,
        peak_temp_mib_sampled=peak_temp / 1024**2,
        input_mib=prefix.with_suffix("." + fmt).stat().st_size / 1024**2,
    )
    if probe_block != 32:
        row.update(batch_checks(scratch, probe_block))
    row.update(json.loads((scratch / "kernel_resources.json").read_text()))
    write_row(output, row)
    print(
        f"{fmt} {counts['n_rows']:,} probands × {counts['n_causal']:,} sites, {wall:.1f}s. "
        f"HMM {result['duo_hmm_s']:.1f}, kernel {result['kernel_s']:.1f}",
        flush=True,
    )


def batch_checks(scratch, probe_block):
    """Verify numerical invariance when a default-batch cache is available."""
    import numpy as np

    standard = scratch.with_name(scratch.name.removesuffix(f"_pb{probe_block}")) / "scores.npz"
    checks = {"probe_block": probe_block, "default_batch_compared": standard.exists()}
    for key in ["ld", "ld_even", "ld_odd"]:
        checks["max_abs_diff_" + key] = None
    if standard.exists():
        with np.load(standard) as baseline, np.load(scratch / "scores.npz") as test:
            for key in ["ld", "ld_even", "ld_odd"]:
                checks["max_abs_diff_" + key] = np.max(np.abs(baseline[key] - test[key])).item()
                np.testing.assert_allclose(baseline[key], test[key], rtol=1e-10, atol=1e-12)
            for key in baseline:
                if key not in ["ld", "ld_even", "ld_odd"]:
                    np.testing.assert_array_equal(baseline[key], test[key])
    return checks


def write_row(output, row):
    with output.open("a+", newline="") as f:
        f.seek(0)
        existing = next(csv.reader(f, delimiter="\t"), None)
        if existing and existing != FIELDS:
            raise ValueError(f"Incompatible TSV header in {output}")
        writer = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        if not existing:
            writer.writeheader()
        writer.writerow(row)


def main():
    import psutil

    if len(sys.argv) > 1 and sys.argv[1] == "_profile":
        profile(Path(sys.argv[2]), sys.argv[4:], Path(sys.argv[3]))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", nargs="+", type=int, default=[4000, 16000, 36000])
    parser.add_argument("--sites", nargs="+", type=int, default=[512, 2048])
    parser.add_argument("--formats", nargs="+", choices=["bgen", "bed"], default=["bgen", "bed"])
    parser.add_argument("--extra-people", type=int, default=0)
    parser.add_argument(
        "--score-sites",
        type=int,
        help="Use an external scale file to score this many evenly spaced sites in each source.",
    )
    parser.add_argument("--bits", type=int, choices=[1, 8], default=1)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument(
        "--direct-only",
        action="store_true",
        help="Re-run matching profiled cases with the uninstrumented installed CLI and compare all output arrays.",
    )
    parser.add_argument("--probes", type=int, default=256)
    parser.add_argument(
        "--probe-block",
        type=int,
        default=32,
        help="Probe columns processed in one streamed batch.",
    )
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="Append one TSV row per timed CLI run")
    parser.add_argument("--cli", type=Path, default=Path(sys.executable).parent / "family_ld.py")
    args = parser.parse_args()
    if (
        min(args.sites + [args.probes, args.probe_block, args.threads, args.repeats]) < 1
        or args.extra_people < 0
    ):
        parser.error(
            "Sites, probes, block size, threads and repeats must be positive; extra people must be nonnegative."
        )
    if any(n < 400 or n % 40 for n in args.rows):
        parser.error("--rows must be multiples of 40 and at least 400")
    if args.score_sites is not None and not 0 < args.score_sites <= min(args.sites):
        parser.error("--score-sites must be positive and at most the smallest source panel size")
    args.work = args.work.resolve()
    args.work.mkdir(exist_ok=True, parents=True)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    for k in THREAD_LIMITS:
        os.environ[k] = str(args.threads)
    os.environ["NUMBA_CACHE_DIR"] = str(args.work / "numba-cache")
    metadata = dict(
        platform=platform.platform(),
        machine=platform.machine(),
        logical_cpus=os.cpu_count(),
        memory_gib=psutil.virtual_memory().total / 1024**3,
        cli_sha256=hashlib.sha256(args.cli.read_bytes()).hexdigest(),
        python=platform.python_version(),
        experimental_sample_mix="45% sibship probands, 50% isolated duo probands, 5% full-trio probands",
        input="zlib layout-2 phased BGEN hard calls and/or SNP-major BED with matching people and sites",
        scratch="Peak logical bytes of named temporary files sampled every 150 ms; excludes inputs, metadata index, named results, JIT cache and unlinked temp files",
        command_time="Starting after importing timing hooks. Parent wall_s includes Python startup, imports and polling.",
        numba="Initial benchmark command can include JIT compilation. Repeats use disk cache.",
    )
    import numpy as np

    versions = {}
    for package in ("snipar", "numpy", "numba", "scipy", "bed-reader", "bgen-reader", "bgen"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            if package not in ("bgen-reader", "bgen"):
                raise
    metadata["package_versions"] = versions

    if sys.platform == "darwin":
        info = subprocess.run(
            ["system_profiler", "SPHardwareDataType", "-detailLevel", "mini"],
            capture_output=True,
            text=True,
        )
        chip = [
            s.split(":", 1)[1].strip() for s in info.stdout.splitlines() if s.strip().startswith("Chip:")
        ]
        if chip:
            metadata["cpu_model"] = chip[0]
    try:
        metadata["numpy_blas"] = np.show_config(mode="dicts")["Build Dependencies"]["blas"]
    except (TypeError, KeyError):
        pass
    settings = args.out.with_suffix(".json")
    if settings.exists() and json.loads(settings.read_text()) != metadata:
        raise ValueError(f"Run environment differs from {settings}; supply a new timing table path.")
    if not settings.exists():
        settings.write_text(json.dumps(metadata, indent=2) + "\n")
    for n in args.rows:
        for m in args.sites:
            stem = f"n{n}_m{m}_extra{args.extra_people}_b{args.bits}"
            prefix = args.work / "inputs" / stem
            prepare(prefix, n, m, args.bits, args.extra_people)
            check_source_files(prefix)
            for repeat in range(1, args.repeats + 1):
                for fmt in args.formats:
                    subset = "" if args.score_sites is None else f"_score{args.score_sites}"
                    if args.probe_block != 32:
                        subset += f"_pb{args.probe_block}"
                    scratch = args.work / f"{stem}_{fmt}_b{args.probes}_t{args.threads}_r{repeat}{subset}"
                    scratch.mkdir(exist_ok=True)
                    run_one(
                        args.cli.resolve(),
                        prefix,
                        fmt,
                        args.probes,
                        args.threads,
                        args.out,
                        scratch,
                        repeat,
                        args.direct_only,
                        args.score_sites,
                        args.probe_block,
                    )


if __name__ == "__main__":
    main()
