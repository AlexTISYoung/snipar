"""Release-shaped inputs, pedigree graph failure modes and a local toy run."""
import csv
import json

import pytest

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

spec = spec_from_file_location("workbench_extract", Path(__file__).resolve().parents[1] /
                               "examples/wfadmix/scripts/workbench_extract.py")
extract = module_from_spec(spec)
spec.loader.exec_module(extract)
from snipar.wfadmix.lai import convert
from snipar.wfadmix.workbench import pedigree, prepare
from snipar.wfadmix.workbench_demo import generate


def _pedigree(root, statuses=None):
    statuses = statuses or {}
    with (root / "samples.tsv").open("w") as f:
        print("id\tbirth_year\trole\tpass_qc\ty\tage", file=f)
        for x, year in [("a", 1950), ("b", 1951), ("c", 1980), ("d", 1981), ("e", 1982),
                        ("f", 1983), ("g", 1984)]:
            print(x, year, "unknown", statuses.get(x, 1), "" if x in "ab" else 170, 40,
                  sep="\t", file=f)
    (root / "pairs.tsv").write_text("i.s\tj.s\tkin\tibd0\na\tc\t0.24\t0.01\n")


def _run(root):
    return pedigree(root / "samples.tsv", root / "pairs.tsv", root / "out")


@pytest.mark.parametrize("extra,reason", [
    ("c d .25 .08", "ambiguous_ibd"),
    ("c d .25 .00", "uncertain_direction"),
    ("c d .25 .25", "non_nuclear_or_incomplete"),
    ("c d .49 .00", "duplicate_or_mz"),
    ("c d .13 .50", "additional_relative"),
    ("d e .25 .25\ne f .25 .25", "non_nuclear_or_incomplete"),
])
def test_quarantine_whole_components(tmp_path, extra, reason):
    _pedigree(tmp_path)
    with (tmp_path / "pairs.tsv").open("a") as f:
        print(extra.replace(" ", "\t"), file=f)
        print("b\tg\t.26\t.002", file=f)
    rows, ids = _run(tmp_path)
    report = json.loads((tmp_path / "out" / "pedigree.json").read_text())
    assert report["excluded"] == {"component_" + reason: 1}
    assert "g" in ids and "d" not in ids
    assert all(row[4] == "unknown" and row[-1] == "40" for row in rows)


def test_keep_parent_missing_phenotype_and_drop_failed_sample(tmp_path):
    _pedigree(tmp_path, {"b": 0})
    with (tmp_path / "pairs.tsv").open("a") as f:
        print("b\tc\t.26\t.002", file=f)
    rows, ids = _run(tmp_path)
    assert ids == ["a", "c"] and rows[0][2:4] == ["a", ""]
    (tmp_path / "pairs.tsv").write_text("i.s\tj.s\tkin\na\tc\t.25\n")
    with pytest.raises(ValueError, match="ibd0"):
        _run(tmp_path)


def _vcf_fixture(root):
    _pedigree(root)
    (root / "map.tsv").write_text("chrom\tpos\tcm\nchr1\t10\t0\nchr1\t80\t7\n")
    (root / "markers.tsv").write_text("chrom\tpos\tref\talt\n" + "".join(
        f"1\t{pos}\tA\tG\n" for pos in range(10, 101, 10)))
    with (root / "raw.vcf").open("w") as f:
        print("##fileformat=VCFv4.2\n##ANCESTRY=<eas=0,amr=1,eur=2,afr=3,sas=4>", file=f)
        print(*"#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT c a".split(), sep="\t", file=f)
        for pos in range(10, 100, 10):
            alleles = ("G", "A") if pos == 30 else ("A", "G")
            filt = {20: ".", 40: "FAIL"}.get(pos, "PASS")
            gt = {50: "0/1", 60: "1|1"}.get(pos, "0|1")
            print("chr1", pos, ".", *alleles, -10, filt, ".", "GT:AN1:AN2",
                  gt + ":2:1", "0|0:2:2", sep="\t", file=f)


def test_harmonize_map_and_cdr_hard_calls(tmp_path):
    _vcf_fixture(tmp_path)
    out = tmp_path / "prep"
    prepare(tmp_path, out, source_lai=True, allow_dot=True, max_error=.21)
    qc = json.loads((out / "qc.json").read_text())
    assert qc["kept"] == 4 and qc["retained_dot_filter"] == 1
    assert qc["excluded"] == {k: 1 for k in (
        "allele_mismatch", "filtered", "no_map", "incompatible_site", "manifest_absent",
        "unphased_or_missing")}
    assert "1\t20\t1\n" in (out / "map.tsv").read_text()
    convert(out / "phased.vcf", out / "calls.tsv", allow_hard=True)
    assert "1\t20\tc\tEUR\tAMR\tNA\tNA\n" in (out / "calls.tsv").read_text()


def test_mendel_errors_reported_before_filter_and_no_partial_commit(tmp_path):
    _vcf_fixture(tmp_path)
    out = tmp_path / "failed"
    with pytest.raises(ValueError, match="Mendelian"):
        prepare(tmp_path, out)
    assert not (out / "phased.vcf").exists()
    assert (out / "failed_mendel.tsv").read_text().endswith("c\t1\t4\n")
    (tmp_path / "map.tsv").write_text("chrom\tpos\tcm\n1\t10\t7\n1\t80\t0\n")
    with pytest.raises(ValueError, match="map coordinates"):
        prepare(tmp_path, out)


def test_release_sample_qc_and_kinship_comparison(tmp_path, monkeypatch):
    kin, qc, rel = (tmp_path / f for f in ("kin.tsv", "qc.tsv", "rel.tsv"))
    kin.write_text("i.s\tj.s\tkin\n1\t2\t.25\n2\t3\t.25\n4\t5\t.25\n1\t6\t.25\n")
    issue8 = tmp_path / "known_issue_8_wgs.txt"
    issue8.write_text("research_id\n6\n")
    qc.write_text("s\tpca_features\tfail_x\n" + "".join(
        f"{i}\t{json.dumps([.1]*16)}\t{i == 3}\n" for i in range(1, 7)))
    monkeypatch.setattr(extract, "heights", lambda ids, *args:
                        {x: (1950, None, None) if x == "1" else (1980, 37, 166) for x in ids})
    extract.cohort(kin, qc, tmp_path, "test", issue8)
    assert (tmp_path / "candidates.txt").read_text().splitlines() == ["1", "2", "4", "5"]
    rel.write_text("i.s\tj.s\tkin\tibd0\n2\t1\t.24\t.01\n4\t5\t.14\t.21\n")
    extract.merge(kin, rel, tmp_path)
    rows, ids = _run(tmp_path)
    assert ids == ["1", "2"] and rows[0][1] == "2"


def test_generated_pedigrees_and_phase_truth(tmp_path):
    generate(tmp_path)
    out = tmp_path / "prepared"
    prepare(tmp_path, out)
    assert json.loads((out / "pedigree.json").read_text())["offspring_by_observed_parents"] == {
        "0": 48, "1": 20, "2": 20}
    assert json.loads((out / "qc.json").read_text())["incompatible_events"] == 0
    with (tmp_path / "truth_origins.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 8000 and {r["hap"] for r in rows} == {"1", "2"}


def test_release_eligibility_cannot_turn_trio_into_duo(tmp_path):
    _pedigree(tmp_path)
    with (tmp_path / "pairs.tsv").open("a") as f:
        print("b\tc\t.245\t.001\nd\te\t.24\t.21", file=f)
    (tmp_path / "available.txt").write_text("a\nc\nd\ne\n")
    rows, ids = pedigree(tmp_path / "samples.tsv", tmp_path / "pairs.tsv", tmp_path / "subset",
                         tmp_path / "available.txt")
    assert ids == ["d", "e"]
    assert len(rows) == 2 and all(row[2] == "" for row in rows)
    report = json.loads((tmp_path / "subset" / "pedigree.json").read_text())
    assert report["excluded"]["family_incomplete_coverage"] == 1
