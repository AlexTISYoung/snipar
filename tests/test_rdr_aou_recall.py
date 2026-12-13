"""Reusing the filtered chromosome input requires the original support and roster."""
import gzip
import json
from pathlib import Path
import shutil
import sys

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples/rdr_aou"))
import recall_sibling_hbd as recall


def original(root, monkeypatch):
    for name in ("IBD_REFERENCE", "PATERNAL_MAP", "MATERNAL_MAP", "SIBLING_SEX_AVERAGED", "THREADS"):
        monkeypatch.delenv(name, raising=False)
    folder = root / "previous"
    src = folder / "shards" / "chr2"
    raw = src / "native_siblings"
    raw.mkdir(parents=True)
    joined = folder / "joined"
    joined.mkdir()
    (folder / "families.tsv").write_text("original")
    (src / "ids").write_text("a\nb\n")
    (src / "chr2.vcf.gz").touch()
    (raw / "pedigree.tsv").write_text("pedigree")
    (raw / "genetic_map.tsv").write_text("pposition\tgposition\n100\t0\n900\t10\n")
    with gzip.open(raw / "chr2.l2.ldscore.gz", "wt") as f:
        f.write("CHR SNP BP L2\n2 X 100 1\n2 Y 900 1\n")
    for path in (src/"chr2.mask.tsv", src/"chr2.sibling_support.tsv", joined/"mask.tsv"):
        path.write_text("chrom\tstart_cm\tend_cm\nchr2\t0\t10\n")
    meta = dict(chromosome="chr2", caller="snipar_phased", sibling_pairs=1,
                retained_markers=2, genotype_error=.001, min_maf=.01, max_marker_gap_cm=.5,
                ld_sampling_seed=20261128, input_phase="filtered_release", state_intervals=1,
                internal_parent_phasing=True, native_marker_support_cm=10.)
    report = dict(chromosome="chr2", markers=2, samples=2)
    for prior, single, combined in [
            (meta, "chr2.sibling_ibd.json", "sibling_qc.json"),
            (report, "chr2.qc.json", "chromosome_qc.json")]:
        (src/single).write_text(json.dumps(prior))
        (joined/combined).write_text(json.dumps([prior]))
    args = recall.parser().parse_args(["--run", str(folder), "--allow-subset", "--out", str(root/"new")])
    return args, src, meta


def fake_caller(args, src, meta, monkeypatch, bad=None):
    def names(command, **kw):
        assert command[1:3] == ["query", "-l"] and command[-1] == src/"chr2.vcf.gz"
        return "b\na\n" if bad=="ids" else "a\nb\n"

    def execute(command, **kw):
        assert Path(command[1]).name=="sibling_ibd.py"
        assert ("--auto-hbd" in command) == args.auto_hbd
        assert ("--hbd" in command) != args.auto_hbd
        assert command[command.index("--pedigree")+1] == args.run / "families.tsv"
        assert command[command.index("--vcf")+1] == src / "chr2.vcf.gz"
        assert command[command.index("--map")+1].read_text()=="chr2\t.\t0\t100\nchr2\t.\t10\t900\n"
        tmp = command[command.index("--out")+1].parent
        shutil.copytree(src/"native_siblings", tmp/"native_siblings")
        shutil.copyfile(src/"chr2.sibling_support.tsv", tmp/"chr2.sibling_support.tsv")
        if bad=="support":
            (tmp/"chr2.sibling_support.tsv").write_text("other")
        if bad=="ld":
            with gzip.open(tmp/"native_siblings/chr2.l2.ldscore.gz", "wt") as f:
                f.write("other")
        with h5py.File(tmp/"native_siblings/chr2.ibd.posterior.hdf5", "w") as h:
            h.attrs["chromosome"]="2"
            h["pairs"]=np.asarray([["a","b"]],dtype="S")
            h["genetic_map_cm"]=[0.,10.]
            g=h.create_group("hbd")
            g.attrs["version"]=1
            g["sharing"]=np.array([[[0.,0.,.5],[1.,0.,0.]]])
            g["sharing"].attrs["columns"]="F1 F2 R"
        new = dict(meta, caller="snipar_hbd", state_intervals=None)
        assert ("--sex-averaged" in command) == args.sex_averaged
        new.update(recall.crossover_settings(args, "2"))
        if args.replace_reference:
            assert command[command.index("--ibd-reference")+1] == args.replace_reference
            panel = str(args.replace_reference).replace("@", "2")
            new.update(ibd_reference=True, calibration_sha256={
                "ibd_reference": "wrong" if bad == "digest" else recall.digest(panel)
            })
            with gzip.open(tmp/"native_siblings/chr2.l2.ldscore.gz", "wt") as f:
                f.write("CHR SNP BP L2\n2 X 100 4\n")
                if bad != "short":
                    f.write("2 Q 900 2\n" if bad == "swap" else "2 Y 900 2\n")
        if bad == "maps":
            new["crossover_sha256"] = {}
        new.pop("model_selection", None)
        if args.auto_hbd and bad != "no_selection":
            from snipar.ibd_screen import counts
            new["model_selection"] = counts([1] if bad != "counts" else [1, 0])
        (tmp/"chr2.sibling_ibd.json").write_text(json.dumps(new))

    monkeypatch.setattr(recall.subprocess,"check_output",names)
    monkeypatch.setattr(recall.subprocess,"run",execute)


@pytest.mark.parametrize("auto", [False, True])
def test_sibling_recall_only(tmp_path, monkeypatch, auto):
    args, src, meta=original(tmp_path,monkeypatch)
    args.auto_hbd=auto
    before={p:p.read_bytes() for p in args.run.rglob("*") if p.is_file()}
    fake_caller(args,src,meta,monkeypatch)
    recall.run(args)
    assert {p.name for p in args.out.iterdir()}=={"sibling_states.tsv.gz","sibling_qc.json"}
    assert {p:p.read_bytes() for p in args.run.rglob("*") if p.is_file()}==before
    assert not list(tmp_path.rglob("*posterior*"))
    with gzip.open(args.out/"sibling_states.tsv.gz","rt") as f:
        header,row=f.read().splitlines()
        assert header.endswith("F1\tF2\tR")
        assert list(map(float,row.split()[-3:]))==[.5,0.,.25]
    record=json.loads((args.out/"sibling_qc.json").read_text())[0]
    assert record["caller"]=="snipar_hbd"
    assert ("model_selection" in record)==auto
    if auto:
        assert record["model_selection"]["homozygosity"]==1
    with pytest.raises(ValueError, match="new output"):
        recall.run(args)


@pytest.mark.parametrize("key,expected",[
    ("subset","autosomes"),("mask","masks disagree"),("reference","ibd-reference"),
    ("precalled","ordinary phased"),("missing","cannot reuse"),("ids","sample list"),
    ("ld","LD calibration"),("support","sibling_support")])
def test_mismatched_cache_is_not_published(tmp_path, monkeypatch, key, expected):
    args,src,meta=original(tmp_path,monkeypatch)
    fake_caller(args,src,meta,monkeypatch,bad=key)
    if key=="subset":
        args.allow_subset=False
    if key=="mask":
        (args.run/"joined/mask.tsv").write_text("chrom\tstart_cm\tend_cm\nchr2\t0\t9\n")
    if key=="reference":
        args.ibd_reference=tmp_path/"panel"
    if key=="precalled":
        m=dict(meta,caller="snipar_hbd",**recall.crossover_settings(args, "2"))
        (args.run/"joined/sibling_qc.json").write_text(json.dumps([m]))
        (src/"chr2.sibling_ibd.json").write_text(json.dumps(m))
    if key=="missing":
        (src/"chr2.vcf.gz").unlink()
    with pytest.raises(ValueError, match=expected):
        recall.run(args)
    assert not args.out.exists() and not list(tmp_path.rglob("*posterior*"))


def test_change_in_reference_frequency_is_detected(tmp_path, monkeypatch):
    from sibling_ibd import calibration_digests

    args, src, meta = original(tmp_path, monkeypatch)
    args.ibd_reference = tmp_path / "panel_@.tsv.gz"
    ref = tmp_path / "panel_2.tsv.gz"
    with gzip.open(ref, "wt") as f:
        f.write("CHR POS AF L2\n2 1234 0.1 3\n")
    old = calibration_digests(args, "2")
    assert set(old) == {"ibd_reference"} and len(old["ibd_reference"]) == 64
    meta.update(ibd_reference=True, calibration_sha256=old)
    (args.run / "joined/sibling_qc.json").write_text(json.dumps([meta]))
    (src / "chr2.sibling_ibd.json").write_text(json.dumps(meta))
    with gzip.open(ref, "wt") as f:
        f.write("CHR POS AF L2\n2 1234 0.2 3\n")
    fake_caller(args, src, dict(meta, calibration_sha256=calibration_digests(args,"2")), monkeypatch)
    with pytest.raises(ValueError, match="calibration"):
        recall.run(args)
    assert not args.out.exists()


def test_recall_existing_hbd_run_with_new_default_maps(tmp_path, monkeypatch):
    args, src, meta = original(tmp_path, monkeypatch)
    meta["caller"] = "snipar_hbd"  # legacy common map run
    (args.run/"joined/sibling_qc.json").write_text(json.dumps([meta]))
    (src/"chr2.sibling_ibd.json").write_text(json.dumps(meta))
    fake_caller(args, src, meta, monkeypatch)
    recall.run(args)
    result = json.loads((args.out/"sibling_qc.json").read_text())[0]
    assert result["crossover_maps"] == "decode_grch38"
    assert set(result["crossover_sha256"]) == {"paternal", "maternal"}


def test_recall_common_map(tmp_path, monkeypatch):
    args, src, meta = original(tmp_path, monkeypatch)
    args.sex_averaged = True
    fake_caller(args, src, meta, monkeypatch)
    recall.run(args)
    result = json.loads((args.out/"sibling_qc.json").read_text())[0]
    assert result["crossover_maps"] == "common"


@pytest.mark.parametrize("issue,match",[("no_selection","model"), ("counts","counts")])
def test_incomplete_automatic_calls(tmp_path, monkeypatch, issue, match):
    args, src, meta = original(tmp_path, monkeypatch)
    args.auto_hbd = True
    fake_caller(args, src, meta, monkeypatch, bad=issue)
    with pytest.raises(ValueError, match=match):
        recall.run(args)
    assert not args.out.exists()


def test_custom_map_change_is_recorded(tmp_path, monkeypatch):
    args, src, meta = original(tmp_path, monkeypatch)
    for role in ("paternal", "maternal"):
        setattr(args, role + "_map", tmp_path / f"chr@.{role}.map")
        path = tmp_path / f"chr2.{role}.map"
        path.write_text("pposition gposition\n100 0\n900 1\n")
    early = recall.crossover_settings(args, "2")["crossover_sha256"]
    path.write_text("pposition gposition\n100 0\n900 2\n")
    later = recall.crossover_settings(args, "2")["crossover_sha256"]
    assert early["paternal"] == later["paternal"]
    assert early["maternal"] != later["maternal"]
    fake_caller(args, src, meta, monkeypatch, bad="maps")
    with pytest.raises(ValueError, match="map settings"):
        recall.run(args)
    assert not args.out.exists()


@pytest.mark.parametrize("external", [False, True])
@pytest.mark.parametrize("issue", [None, "digest", "swap", "short"])
def test_fixed_marker_reference_comparison(tmp_path, monkeypatch, external, issue):
    args, src, meta = original(tmp_path, monkeypatch)
    # The model and maps can be identical. Only the calibration is changed.
    meta.update(caller="snipar_hbd", ibd_reference=external, **recall.crossover_settings(args, "2"))
    if external:
        meta["calibration_sha256"] = {"ibd_reference": "a"*64}
    (args.run/"joined/sibling_qc.json").write_text(json.dumps([meta]))
    (src/"chr2.sibling_ibd.json").write_text(json.dumps(meta))
    path = tmp_path/"reference2"
    path.write_text("new frequencies and weights")
    monkeypatch.setenv("IBD_REFERENCE", str(tmp_path/"old@"))
    command = ["--run", str(args.run), "--out", str(args.out), "--allow-subset",
               "--replace-reference", str(tmp_path/"reference@")]
    args = recall.parser().parse_args(command)
    before = {p: p.read_bytes() for p in args.run.rglob("*") if p.is_file()}
    fake_caller(args, src, meta, monkeypatch, bad=issue)
    if issue:
        with pytest.raises(ValueError, match="calibration"):
            recall.run(args)
        assert not args.out.exists()
    else:
        recall.run(args)
        qc, = json.loads((args.out/"sibling_qc.json").read_text())
        assert qc["reference_comparison"] == dict(previous_external=external,
                  previous_sha256="a"*64 if external else None, same_markers=True)
        assert qc["calibration_sha256"]["ibd_reference"] == recall.digest(path)
    assert not list(tmp_path.rglob("*posterior*"))
    assert before == {p: p.read_bytes() for p in args.run.rglob("*") if p.is_file()}
    with pytest.raises(SystemExit):
        recall.parser().parse_args(command + ["--ibd-reference", "other"])
