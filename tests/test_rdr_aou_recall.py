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
    for name in ("IBD_REFERENCE", "ANCESTRY", "ANCESTRY_MAPS", "THREADS"):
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
        assert Path(command[1]).name=="sibling_ibd.py" and "--hbd" in command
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
        (tmp/"chr2.sibling_ibd.json").write_text(json.dumps(dict(meta,caller="snipar_hbd",state_intervals=None)))

    monkeypatch.setattr(recall.subprocess,"check_output",names)
    monkeypatch.setattr(recall.subprocess,"run",execute)


def test_sibling_recall_only(tmp_path, monkeypatch):
    args, src, meta=original(tmp_path,monkeypatch)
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
    assert json.loads((args.out/"sibling_qc.json").read_text())[0]["caller"]=="snipar_hbd"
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
        m=dict(meta,caller="snipar_hbd")
        (args.run/"joined/sibling_qc.json").write_text(json.dumps([m]))
        (src/"chr2.sibling_ibd.json").write_text(json.dumps(m))
    if key=="missing":
        (src/"chr2.vcf.gz").unlink()
    with pytest.raises(ValueError, match=expected):
        recall.run(args)
    assert not args.out.exists() and not list(tmp_path.rglob("*posterior*"))
