"""Chromosome caller adapters. Inputs here are synthetic and need no external binary."""
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


def _script(name):
    for root in Path(__file__).resolve().parents:
        for scripts in (root / "scripts", root / "examples/wfadmix/scripts"):
            path = scripts / f"{name}.py"
            if path.is_file():
                spec = importlib.util.spec_from_file_location(name, path)
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                return module
    raise FileNotFoundError(name)


def _windows(root):
    positions = [100, 170, 200, 201, 300, 330]
    phase = root / "switch/phase"
    caller = root / "switch/rfmix/caller"
    phase.mkdir(parents=True)
    caller.mkdir(parents=True)
    vcf = phase / "phased.vcf"
    with vcf.open("w") as gt, (root / "map.tsv").open("w") as grid:
        gt.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts2\ts1\n")
        grid.write("chrom\tpos\tcm\n")
        for i, p in enumerate(positions):
            gt.write(f"22\t{p}\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\t1|0\n")
            grid.write(f"22\t{p}\t{i}\n")
    info = dict(condition="switch", method="rfmix", phased_sha256=hashlib.sha256(vcf.read_bytes()).hexdigest())
    (caller / "timing.json").write_text(json.dumps(info))
    with (caller / "chr22.fb.tsv").open("w") as fb:
        fb.write("#reference_panel_population:\tC\tA\tB\n")
        columns = [f"{s}:::hap{h}:::{a}" for s in ("s2", "s1") for h in (1, 2) for a in "CAB"]
        print("chromosome", "physical_position", "genetic_position", "genetic_marker_index",
              *columns, sep="\t", file=fb)
        print(22, 100, 0, 0, .2, .7, .1, .2, .1, .7, .9, .1, 0, 0, 1, 0, sep="\t", file=fb)
        print(22, 300, 4, 4, .8, .1, .1, .1, .6, .3, 0, 0, 1, 1, 0, 0, sep="\t", file=fb)
    return caller, vcf


def test_rfmix_nearest_crf_with_population_order_and_midpoint(tmp_path):
    caller, _ = _windows(tmp_path)
    info = _script("convert_windows").convert(tmp_path, caller)
    assert info == dict(crf_points=2, targets=2, markers=6, max_assignment_distance_bp=100)
    with gzip.open(caller / "calls.tsv.gz", "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [r["sample"] for r in rows] == ["s2", "s1"] * 6
    # Equidistant 200 takes the left posterior. Position 201 takes the right.
    assert [int(r["pos"]) for r in rows[::2]] == [100, 170, 200, 201, 300, 330]
    assert [r["hap1"] + r["hap2"] for r in rows] == ["AB", "CA"] * 3 + ["CA", "BC"] * 3
    assert [(float(r["conf1"]), float(r["conf2"])) for r in rows[::2]] == [(.7,.7)]*3 + [(.8,.6)]*3


@pytest.mark.parametrize("problem, error", [
    ("phase", "Mismatched RFMix"), ("map", "Incorrect grid"), ("labels", "reference labels"),
    ("order", "haplotype"), ("marker", "different marker grid"), ("prob", "probabilities"),
    ("duplicate", "unordered CRF")])
def test_rfmix_rejects_stale_or_incompatible_inputs(tmp_path, problem, error):
    caller, vcf = _windows(tmp_path)
    fb = caller / "chr22.fb.tsv"
    changes = {"phase": (vcf, "0|1", "1|0"),
               "map": (tmp_path / "map.tsv", "170", "171"),
               "labels": (fb, "C\tA\tB", "C\tA\tA"),
               "order": (fb, "s2:::hap1", "s2:::hap2"),
               "marker": (fb, "22\t300\t4\t4", "22\t300\t4\t3"),
               "prob": (fb, "0.7", "0.8"),
               "duplicate": (fb, "22\t300\t4\t4", "22\t100\t0\t0")}
    path, old, new = changes[problem]
    path.write_text(path.read_text().replace(old, new, 1))
    with pytest.raises(ValueError, match=error):
        _script("convert_windows").convert(tmp_path, caller)
    assert not (caller / "calls.tsv.gz").exists()


@pytest.mark.parametrize("stale", [False, True])
def test_inferred_flare_uses_frozen_panel_and_preserves_previous_run(tmp_path, monkeypatch, stale):
    runner = _script("compare_callers")
    out = tmp_path / "switch/inferred-flare/caller"
    vcf = tmp_path / "switch/phase/phased.vcf"
    vcf.parent.mkdir(parents=True)
    vcf.write_text("#synthetic marker\n")
    jar = tmp_path / "dummy.jar"
    jar.write_text("fixture")
    monkeypatch.setenv("FLARE_JAR", str(jar))
    (tmp_path / "truth").mkdir()
    (tmp_path / "model").mkdir()
    np.savez(tmp_path / "truth/donors.npz", freq=np.eye(3))
    np.savez(tmp_path / "model/model.npz", freq=np.eye(3)[:, [1, 2, 0]])

    def build(model, discovery, grid, dest, **kw):
        assert model == tmp_path / "model/model.npz"
        assert discovery == tmp_path / "discovery.vcf.gz"
        assert grid == tmp_path / "map.tsv" and dest == out / "panel"
        assert kw == dict(min_membership=.6, min_donors=10, unrelated=tmp_path / "unrelated.txt")
        dest.mkdir()
        (dest / "diagnostics.json").write_text(json.dumps({"sha256": {"model": runner.digest(model)}}))
        return dict(min_membership=.6, retained=[10, 11, 12], excluded=2)

    def measure(command, log):
        assert f"ref={out}/panel/reference.vcf.gz" in command
        assert f"ref-panel={out}/panel/reference.tsv" in command
        assert f"gt={vcf}" in command
        if stale:
            np.savez(tmp_path / "model/model.npz", freq=np.eye(3))
        return dict(wall_seconds=.01)

    monkeypatch.setattr(runner, "build", build)
    monkeypatch.setattr(runner, "measure", measure)
    if stale:
        with pytest.raises(ValueError, match="Model changed"):
            runner.call(tmp_path, "switch", "inferred-flare", out)
        assert not (out / "sources_for_audit.txt").exists()
        return
    stats = runner.call(tmp_path, "switch", "inferred-flare", out)
    assert (out / "sources_for_audit.txt").read_text().split() == ["C3", "C1", "C2"]
    assert stats["panel"]["retained"] == [10, 11, 12] and stats["panel"]["excluded"] == 2
    with pytest.raises(FileExistsError):
        runner.call(tmp_path, "switch", "inferred-flare", out)


def test_matched_contrast_comparison(tmp_path):
    caller = _script("contrast_error")
    fields = "family child parent1 parent2 y x_A x_B x_C p1_A p1_B p1_C p2_A p2_B p2_C t1_A t1_B t1_C".split()
    rows = [["a","ac","ap","aq",1,.6,.2,.2,.6,.2,.2,.4,.3,.3,"","",""],
            ["b","bc","bp","",2,.5,.2,.3,.6,.2,.2,"","","",.35,.1,.05],
            ["c","cc1","","",1,.3,.2,.5]+[""]*9,
            ["c","cc2","","",2,.2,.3,.5]+[""]*9]

    def write(folder):
        folder.mkdir(parents=True,exist_ok=True)
        with (folder/"scores.tsv").open("w") as f:
            csv.writer(f,delimiter="\t").writerows([fields]+rows)

    write(tmp_path/"truth")
    names=["flare","gnomix"]
    for name in names:
        folder = tmp_path/"switch"/name
        write(folder)
        (folder/"audit.json").write_text(json.dumps(dict(condition="switch",label=name,
                                                          labels_for_ABC=["A","B","C"])))
    args = tmp_path, "switch", names
    result = caller.analyze(*args, reps=10)
    assert result["differences"]["gnomix_minus_flare"]["paired_interval"] == [0.,0.]
    rows[1][-3:] = [.30,.15,.05]
    write(folder)
    changed = caller.analyze(*args, reps=10)
    assert changed["rmse"]["gnomix"]["pooled"] == pytest.approx(np.sqrt(.005/12))
    assert changed["rmse"]["gnomix"]["duos"] == pytest.approx(np.sqrt(.005/3))
    rows.reverse()
    write(folder)
    with pytest.raises(ValueError,match="membership"):
        caller.analyze(*args, reps=10)
