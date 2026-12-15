"""Compare external LD-aware callers on the chromosome example. No panel values enter the logs."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from experiments.chromosome import _match
from snipar.wfadmix.panel import build
from snipar.wfadmix.phase import digest


def inferred_panel(root, dst, minimum=.60):
    """Use the shared frozen-model panel builder. Keep the timing report schema."""
    info = build(root/"model/model.npz", root/"discovery.vcf.gz", root/"map.tsv", dst,
                 min_membership=minimum, min_donors=10, unrelated=root/"unrelated.txt")
    return dict(minimum=info["min_membership"], retained=info["retained"], excluded=info["excluded"])


def measure(cmd, log):
    """One fresh child and one resource record, including process startup."""
    start = time.monotonic()
    with log.open("w") as stream:
        proc = subprocess.Popen(list(map(str, cmd)), stdout=stream, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
        if proc.returncode:
            raise RuntimeError(f"Caller exited with {proc.returncode}. Inspect {log}")
    return dict(wall_seconds=round(time.monotonic()-start, 3),
                cpu_seconds=round(usage.ru_utime+usage.ru_stime, 3),
                peak_rss_bytes=usage.ru_maxrss * (1 if sys.platform=="darwin" else 1024))


def call(root, condition, method, out, threads=1):
    """The benchmark keeps the complete target set together in each condition."""
    out.mkdir(parents=True, exist_ok=False, mode=0o700)
    vcf = root/condition/"phase/phased.vcf"
    stats = dict(condition=condition, method=method, threads=threads, phased_sha256=digest(vcf))
    if method == "rfmix":
        with (root/"map.tsv").open() as inp, (out/"rf.map").open("w") as dest:
            next(inp)
            for row in inp:
                dest.write(row)
        cmd = [os.getenv("RFMIX", "rfmix"), "-f", vcf, "-r", root/"reference.vcf.gz",
               "-g", out/"rf.map", "-m", root/"reference.tsv", "-o", out/"chr22",
               "--chromosome=22", "--n-threads="+str(threads), "--random-seed=2418",
               "-G", "8", "-c", "5", "-s", "50", "-t", "100"]
    else:
        ref = root
        if method == "inferred-flare":
            ref = out/"panel"
            start = time.monotonic()
            stats["panel"] = inferred_panel(root, ref)
            stats["panel"]["wall_seconds"] = round(time.monotonic()-start, 3)
        jar = os.environ["FLARE_JAR"]
        stats["jar_sha256"] = digest(jar)
        cmd = [os.getenv("JAVA", "java"), "-Xmx2g", "-jar", jar, f"gt={vcf}",
               f'ref={ref/"reference.vcf.gz"}', f'ref-panel={ref/"reference.tsv"}',
               f'map={root/"plink.map"}', f'out={out/"chr22"}', "gen=8", "em=true",
               "probs=true", "seed=2418", "min-maf=0", "min-mac=0", f"nthreads={threads}"]
    stats["caller"] = measure(cmd, out/"caller.log")
    if method == "inferred-flare":
        # Unblind only after calling. An earlier learn audit may refer to another model.
        info = json.loads((ref/"diagnostics.json").read_text())
        labels, _ = _match(root, info["sha256"]["model"])
        (out/"sources_for_audit.txt").write_text(" ".join(labels) + "\n")
    (out/"timing.json").write_text(json.dumps(stats, indent=2)+"\n")
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--condition", choices=["clean","switch"], required=True)
    parser.add_argument("--method", choices=["flare","inferred-flare","rfmix"], required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True)
    call(**vars(parser.parse_args()))
