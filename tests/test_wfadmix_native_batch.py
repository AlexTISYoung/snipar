"""Check phenotype-independent Workbench rosters and external SNIPar outcomes."""
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

import snipar.wfadmix
from snipar.wfadmix.__main__ import main
from snipar.wfadmix.workbench_pipeline import demo


DRIVER = Path(__file__).resolve().parents[1] / "examples/wfadmix/scripts/workbench_pipeline.sh"


def _run(*args):
    main(["workbench", *map(str, args)])


def _records(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _source(kind, raw):
    if kind == "pedigree":
        return ["--pedigree", raw/"pedigree.txt"]
    return ["--king", raw/"king.kin0", "--agesex", raw/"agesex.txt"]


@pytest.mark.parametrize("kind", ["pedigree", "king"])
def test_prepare_and_plan_native_roster(tmp_path, kind):
    raw, prep, planned = tmp_path/"input", tmp_path/"qc", tmp_path/"plan"
    demo(raw)
    for old in ("pairs.tsv", "samples.tsv", "phenotype.txt"):
        (raw / old).unlink()
    with gzip.open(raw/"raw.vcf.gz", "wb") as out:
        out.write((raw/"raw.vcf").read_bytes())
    (raw/"raw.vcf").unlink()
    source = _source(kind, raw)
    _run("prepare", "--input", raw, "--out", prep, *source)
    _run("pipeline", "plan", "--input", raw, "--out", planned, "--people", 64,
         "--method", "learn", *source)
    assert (planned/"roster/families.tsv").read_bytes() == (prep/"families.tsv").read_bytes()
    report = json.loads((prep/"pedigree.json").read_text())
    assert report["source"] == kind
    assert (report["kept_families"], report["kept_people"]) == (48, 136)
    assert report["offspring_by_observed_parents"] == {"0": 48, "1": 20, "2": 20}
    assert json.loads((prep/"qc.json").read_text())["kept"] == 200
    rows = {r["child"]: r for r in _records(prep/"families.tsv")}
    assert len(rows) == 88 and all(r["y"] == "" for r in rows.values())
    trio, duo, sib = (rows[f"F00{i}_C1"] for i in (1, 2, 3))
    assert [trio[x] for x in ("parent1", "role1", "parent2", "role2")] == [
        "F001_P2", "father", "F001_P1", "mother"]
    assert duo["parent1"] == "F002_P1" and duo["role1"] == "mother"
    assert not (sib["parent1"] or sib["parent2"])
    assert sib["family"] == rows["F003_C2"]["family"]

    keep = tmp_path/"proband list"
    keep.write_text("F001_C1\nF002_C1\nF003_C1\n")
    _run("pipeline", "plan", "--input", raw, "--out", tmp_path/"small", "--people", 4,
         "--method", "flare", *source, "--keep", keep)
    assert (tmp_path/"small/roster/ids.txt").read_text().splitlines() == [
        "F001_C1", "F001_P1", "F001_P2", "F002_C1", "F002_P1"]
    # The distinct coverage constraint drops an entire family with an unavailable parent.
    available = tmp_path/"coverage"
    available.write_text("F001_C1\nF001_P1\nF002_C1\nF002_P1\n")
    _run("prepare", "--input", raw, "--out", prep, *source, "--keep", keep,
         "--available", available)
    assert (prep/"ids.txt").read_text().splitlines() == ["F002_C1", "F002_P1"]


def test_native_source_errors_do_not_fall_back_to_screened_graph(tmp_path):
    raw = tmp_path/"input"
    demo(raw)
    args = ["prepare", "--input", raw, "--out", tmp_path/"qc"]
    with pytest.raises(ValueError, match="both --king and --agesex"):
        _run(*args, "--king", raw/"king.kin0")
    with pytest.raises(ValueError, match="--pedigree"):
        _run(*args, "--keep", raw/"unrelated.txt")
    with pytest.raises(SystemExit):
        _run(*args, *_source("pedigree", raw), *_source("king", raw))


def _shell(tmp_path, *args, **extra):
    exe = tmp_path/"admix.py"
    exe.write_text('#!/bin/sh\nexec "$PYTHON" -m snipar.wfadmix "$@"\n')
    exe.chmod(0o700)
    env = dict(PATH=str(tmp_path) + os.pathsep + os.environ["PATH"], PYTHON=sys.executable,
               PYTHONPATH=str(Path(snipar.wfadmix.__file__).resolve().parents[2]),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
               BATCH_PEOPLE="80", K_GRID="2", **extra)
    return subprocess.run(["bash", DRIVER, *args], env=env, cwd=tmp_path, capture_output=True,
                          text=True, timeout=150)


def test_shell_routes_pedigree_and_outcome_to_fit_and_grm(tmp_path):
    raw, out = tmp_path/"batch input", tmp_path/"batch output"
    demo(raw)
    # Preserve only native phenotype and family files.
    (raw/"samples.tsv").unlink()
    (raw/"pairs.tsv").unlink()
    keep, cov, grm = tmp_path/"selected", tmp_path/"covariates.txt", tmp_path/"pairs.seg"
    rows = _records(raw/"phenotype.txt")
    keep.write_text("".join(r["IID"]+"\n" for r in rows if "_C" in r["IID"]))
    cov.write_text("FID IID z\n" + "".join(f'{r["FID"]} {r["IID"]} {j % 13}\n'
                                           for j, r in enumerate(rows)))
    grm.write_text("ID1 ID2 PropIBD\nF001_C1 F002_C1 0.125\n" +
                   "".join(f'{r["ID1"]} {r["ID2"]} 0.5\n'
                           for r in _records(raw/"king.kin0") if r["InfType"] == "FS"))
    command = ["run", raw, out, *_source("king", raw), "--keep", keep]
    missing = _shell(tmp_path, *command)
    assert missing.returncode != 0 and "--phenofile" in missing.stderr and not out.exists()
    result = _shell(tmp_path, *command, "--phenofile", raw/"phenotype.txt", "--phen", "height",
                    "--missing_char", "-9", "--scale_phen", "--covar", cov, GRM=str(grm))
    assert result.returncode == 0, result.stdout + result.stderr
    assert (out/"COMPLETE").exists()
    scores = _records(out/"scores.tsv")
    assert len(scores) == 88 and all(r["y"] == "" for r in scores)
    for filename in ("estimates.json", "grm.json"):
        stats = json.loads((out/filename).read_text())
        assert stats["models"]["pooled"]["status"] == "ok"
        assert stats["phenotype"]["matched_phenotypes"] == 88
        assert stats["phenotype"]["scale_phen"]
        assert stats["covariates"] == ["z"]
    assert stats["graph"]["between_family_pairs"] == 1
