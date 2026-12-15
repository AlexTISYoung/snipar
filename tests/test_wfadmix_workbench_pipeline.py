"""Exercise the actual shell driver with synthetic phased inputs and no network."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

import snipar
from experiments.workbench_demo import demo
from snipar.wfadmix.workbench_pipeline import join, plan, prepare_batch

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "examples" / "wfadmix" if (ROOT / "examples" / "wfadmix").exists() else ROOT


def _run(tmp_path, *args, **overrides):
    wrapper = tmp_path / "pgs.py"
    # Test the same argument parser without requiring a globally installed wheel.
    wrapper.write_text('#!/bin/sh\nexec "$PYTHON" -m snipar.scripts.pgs "$@"\n')
    wrapper.chmod(0o700)
    env = dict(PATH=os.environ["PATH"], PYTHON=sys.executable,
               PYTHONPATH=str(Path(snipar.__file__).resolve().parents[1]),
               SNIPAR_PGS=str(wrapper), OPENBLAS_NUM_THREADS="1")
    return subprocess.run(["bash", BASE / "scripts/workbench_pipeline.sh", *args], cwd=BASE,
                          env={**env, **overrides}, capture_output=True, text=True, timeout=120)


def _json(path):
    return json.loads(path.read_text())


def test_shell_end_to_end_and_no_overwrite(tmp_path):
    output = tmp_path / "run with spaces"
    result = _run(tmp_path, "demo", output)
    assert result.returncode == 0, result.stderr
    assert (output / "COMPLETE").is_file()
    assert _json(output / "model" / "diagnostics.json")["k"] == 2
    assert _json(output / "plan.json")["batches"] == 3
    diag = _json(output / "diagnostics.json")
    assert diag["phase_counts"]["dosage_checks"] == 27200
    assert diag["phase_counts"]["child_sites"] == 8000
    assert _json(output / "validation.json")["accuracy"] > .99
    model = _json(output / "estimates.json")["models"]["pooled"]
    assert model["status"] == "ok" and model["children"] >= 80
    # Component sign is arbitrary on unlabeled panels.
    assert abs(model["beta"][0]) == pytest.approx(9.31, abs=.15)
    original = (output / "scores.tsv").read_bytes()
    assert _run(tmp_path, "demo", output).returncode != 0
    assert (output / "scores.tsv").read_bytes() == original
    path = output / "batches" / "00002" / "score" / "diagnostics.json"
    for key, value in (("model_sha256", "0" * 64), ("single_prior", .66), ("shrink", .01),
                       ("generations", 88.), ("sources", ["C2", "C1"]), (None, None)):
        report = _json(path)
        report["learned_projection"] = diag["settings"]["learned_projection"].copy()
        if key is None:
            del report["learned_projection"]
        else:
            report["learned_projection"][key] = value
        path.write_text(json.dumps(report))
        with pytest.raises(ValueError, match="learned projection"):
            join(output, ["C1", "C2"])


def test_no_forced_contrast_when_only_one_source_supported(tmp_path):
    output = tmp_path / "one"
    result = _run(tmp_path, "demo", output, K_GRID="1")
    assert result.returncode == 0, result.stderr
    assert (output / "NO_CONTRAST").exists()
    assert not (output / "estimates.json").exists()


def test_missing_site_only_dropped_in_affected_batch(tmp_path):
    data, out = tmp_path / "data", tmp_path / "run"
    demo(data)
    vcf = data / "raw.vcf"
    lines = vcf.read_text().splitlines()
    i = next(j for j, line in enumerate(lines) if line.startswith("1\t50000000\t"))
    record = lines[i].split("\t")
    record[9] = ".|."
    lines[i] = "\t".join(record)
    vcf.write_text("\n".join(lines) + "\n")
    plan(data, out, "learn", 64, False)
    kept = []
    ownership = {}
    for batch in (out / "batches").iterdir():
        with (batch / "families.tsv").open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                assert ownership.setdefault(row["family"], batch) == batch
        prepare_batch(out, batch, False, .9, .005)
        kept.append(_json(batch / "qc" / "qc.json")["kept"])
    assert sorted(kept) == [199, 200, 200]
    assert len(ownership) == 48


def test_disallow_training_overlap(tmp_path):
    data, out = tmp_path / "data", tmp_path / "run"
    demo(data)
    ids = data / "unrelated.txt"
    ids.write_text(ids.read_text().replace("U000", "F001_C1"))
    with pytest.raises(ValueError, match="overlap"):
        plan(data, out, "learn", 64, False)
