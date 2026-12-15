"""Tiny mixed pedigree with a known copy swap and a partly uninformative duo."""
import csv
import hashlib
import json
import math

import pytest

from snipar.scripts.pgs import cli
from snipar.wfadmix.phase import phase


def _rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _fixture(root):
    ped, vcf, grid = root / "families.tsv", root / "raw.vcf", root / "map.tsv"
    ped.write_text("family\tchild\tparent1\tparent2\trole1\trole2\ty\n"
                   "trio\tx\tm\tf\tmother\tfather\t10\n"
                   "duo\ty\tu\t\tunknown\t\t20\n"
                   "siblings\ts\t\t\t\t\t30\n"
                   "siblings\tt\t\t\t\t\t40\n")
    with grid.open("w") as gm, vcf.open("w") as out:
        print("chrom\tpos\tcm", file=gm)
        print("##fileformat=VCFv4.2", file=out)
        print("##contig=<ID=chr1>", file=out)
        print("##contig=<ID=chr2>", file=out)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=out)
        print('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">', file=out)
        print('##INFO=<ID=OLD,Number=1,Type=Integer,Description="Obsolete">', file=out)
        # Deliberately differ from pedigree order and alphabetical order.
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tt\ty\tf\ts\tx\tu\tm", file=out)
        for chrom in ("chr1", "chr2"):
            for i in range(3):
                print(chrom, (i+1)*100, i*20, sep="\t", file=gm)
                # Parent u supplies just one anchor on chromosome 1 and none on 2.
                parent = "0|0" if chrom == "chr1" and i == 0 else "0|1"
                ordered = "1|0" if chrom == "chr1" else "0|1"
                gt = ["1|0", ordered, "1|1", "0|1", ordered, parent, "0|0"]
                print(chrom, (i+1)*100, f"{chrom}_{i}", "A", "G", ".", "PASS", "OLD=1", "GT:DP",
                      *(g+":21" for g in gt), sep="\t", file=out)
    return ped, vcf, grid, root / "phase"


def _genotypes(path):
    lines = [line.split("\t") for line in path.read_text().splitlines() if not line.startswith("##")]
    for fields in lines[1:]:
        yield fields, dict(zip(lines[0][9:], [s.split(":")[0] for s in fields[9:]]))


def _prepare(root):
    ped, vcf, grid, out = _fixture(root)
    cli(["--transmission", "phase", "--families", str(ped), "--vcf", str(vcf), "--map", str(grid),
          "--switch-rate", ".5", "--min-posterior", ".95", "--out", str(out)])
    calls = root / "calls.tsv"
    with calls.open("w") as f:
        print("chrom\tpos\tsample\thap1\thap2\tconf1\tconf2", file=f)
        # A/B directly encode the two alleles, on the NEW phase.
        for fields, genotypes in _genotypes(out / "phased.vcf"):
            for person, gt in genotypes.items():
                print(*fields[:2], person, "AB"[int(gt[0])], "AB"[int(gt[2])], 1, 1, sep="\t", file=f)
    return ped, vcf, grid, out


def _replay(root, cutoff=.95, destination="score"):
    out = root / destination
    cli(["--transmission", "score", "--families", str(root/"families.tsv"), "--vcf", str(root/"phase/phased.vcf"),
          "--map", str(root/"map.tsv"), "--calls", str(root/"calls.tsv"), "--sources", "A", "B",
          "--phase-dir", str(root/"phase"), "--min-posterior", str(cutoff),
          "--min-coverage", ".1", "--out", str(out)])
    return json.loads((out/"diagnostics.json").read_text()), {r["child"]: r for r in _rows(out/"scores.tsv")}


def test_phase_changes_only_child_order_and_preserves_roles(tmp_path):
    _, vcf, grid, out = _prepare(tmp_path)
    report = json.loads((out/"phase.json").read_text())
    assert report["counts"]["unknown_role"] == 1
    assert report["counts"]["changed_het"] == 6
    assert report["counts"]["dosage_checks"] == 42
    for key, path in [("vcf", out/"phased.vcf"), ("orientation", out/"orientation.tsv"), ("map", grid)]:
        assert report["sha256"][key] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert "OLD" not in (out/"phased.vcf").read_text()
    assert "ID=DP" not in (out/"phased.vcf").read_text()
    records = list(_genotypes(out/"phased.vcf"))
    assert len(records) == 6
    for (before, original), (after, fixed) in zip(_genotypes(vcf), records):
        assert before[:7] == after[:7]
        assert after[7:9] == [".", "GT"]
        assert list(fixed) == list(original)
        for person, gt in fixed.items():
            assert sorted(gt) == sorted(original[person])
            assert gt == ("0|1" if person in ("x","y") else original[person])
    _, scores = _replay(tmp_path)
    assert scores["x"]["role1"] == "mother" and scores["x"]["role2"] == "father"
    assert scores["y"]["role1"] == "unknown" and scores["y"]["parent1"] == "u"
    assert scores["s"]["t1_A"] == scores["t"]["t1_A"] == ""
    assert float(scores["x"]["t1_A"]) == .5


def test_replay_uses_original_uncertainty_on_corrected_phase(tmp_path):
    _, _, _, out = _prepare(tmp_path)
    before = _rows(out/"orientation.tsv")
    assert {r["child"] for r in before} == {"x", "y"}
    d = [r for r in before if r["child"] == "y"]
    assert [r["hap"] for r in d] == ["2","0","0","0","0","0"]
    assert [r["swap"] for r in d] == ["1","1","1","0","0","0"]
    expected = [.5 + .499*math.exp(-.2*i) for i in range(3)] + [.5]*3
    assert [float(r["posterior"]) for r in d] == pytest.approx(expected, abs=1e-12)
    diag, scores = _replay(tmp_path)
    assert diag["phase_reused"] and diag["switch_rate"] == .5
    assert diag["counts"]["unresolved"] == 5
    assert float(scores["y"]["t1_coverage"]) == .125
    assert float(scores["y"]["p1_coverage"]) == .125
    assert float(scores["y"]["t1_A"]) == .5
    assert float(scores["y"]["x_coverage"]) == 1.
    # Lowering the threshold resolves two chr1 sites but none on chr2.
    _, relaxed = _replay(tmp_path, .8, "relaxed")
    assert float(relaxed["y"]["t1_coverage"]) == .5
    calls = [r for r in _rows(tmp_path/"relaxed/orientation.tsv") if r["child"] == "y"]
    assert [r["hap"] for r in calls] == ["1","1","1","0","0","0"]
    assert [float(r["posterior"]) for r in calls] == pytest.approx(expected, abs=1e-7)
    assert before == _rows(out/"orientation.tsv")


def test_anchor_conflict_is_masked_before_copy_reordering(tmp_path):
    ped, vcf, grid, out = _fixture(tmp_path)
    lines = vcf.read_text().splitlines()
    at = next(i for i, line in enumerate(lines) if line.startswith("chr1\t200\t"))
    fields = lines[at].split("\t")
    fields[13] = "0|1:21"  # x has a middle anchor opposite to both flanks
    lines[at] = "\t".join(fields)
    vcf.write_text("\n".join(lines) + "\n")
    meta = phase(ped, vcf, grid, out, switch_rate=0)
    assert meta["counts"]["anchor_conflicts_masked"] == 1
    row = _rows(out/"orientation.tsv")[2]
    assert row["child"] == "x" and row["hap"] == "0" and row["swap"] == "0"
    assert float(row["posterior"]) == .5


@pytest.mark.parametrize("file", ["phase/phased.vcf", "phase/orientation.tsv", "map.tsv"])
def test_refuse_changed_artifacts_even_if_values_parse(tmp_path, file):
    _prepare(tmp_path)
    path = tmp_path/file
    # A line ending edit preserves values but invalidates the exact file identity.
    path.write_bytes(path.read_bytes().replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="phase does not match"):
        _replay(tmp_path)


@pytest.mark.parametrize("before,after", [
    ("trio\tx\tm\tf\tmother\tfather", "trio\tx\tm\t\tmother\t"),
    ("mother\tfather", "father\tmother"),
    ("unknown", "father"),
    ("trio\tx", "different\tx"),
])
def test_refuse_changed_pedigree(tmp_path, before, after):
    ped, _, _, _ = _prepare(tmp_path)
    ped.write_text(ped.read_text().replace(before, after))
    with pytest.raises(ValueError):
        _replay(tmp_path)


def test_phenotype_change_is_independent_of_phase(tmp_path):
    ped, _, _, _ = _prepare(tmp_path)
    ped.write_text(ped.read_text().replace("\t10\n", "\t17\n"))
    _, scores = _replay(tmp_path)
    assert scores["x"]["y"] == "17"


@pytest.mark.parametrize("before,after", [
    ("GT:DP", "GT:PS"), ("1|0:21", "1/0:21"), ("1|0:21", ".|.:21"),
    ("\ty\tf\t", "\tx\tf\t"), ("\tPASS\t", "\tLowQual\t"),
])
def test_failed_phase_does_not_replace_previous_results(tmp_path, before, after):
    ped, vcf, grid, out = _prepare(tmp_path)
    prior = {p.name:p.read_bytes() for p in out.iterdir()}
    vcf.write_text(vcf.read_text().replace(before, after))
    with pytest.raises(ValueError):
        phase(ped, vcf, grid, out)
    assert prior == {p.name:p.read_bytes() for p in out.iterdir()}


def test_reject_map_misalignment_and_overwriting_inputs(tmp_path):
    ped, vcf, grid, out = _prepare(tmp_path)
    with pytest.raises(ValueError, match="separate"):
        phase(ped, out/"phased.vcf", grid, out)
    with pytest.raises(ValueError, match="separate"):
        _replay(tmp_path, destination="phase")
    grid.write_text(grid.read_text().replace("chr1\t200", "chr1\t201"))
    with pytest.raises(ValueError, match="align"):
        phase(ped, vcf, grid, out)
