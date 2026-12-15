"""Multiple robust scores must share the genetic data pass and retain distinct marker masks."""
import csv
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
from bed_reader import to_bed

from experiments.workbench_demo import generate
from snipar import observed, pgs_origin
from snipar.scripts.pgs import cli


def _read(prefix):
    with Path(str(prefix) + ".pgs.txt").open() as stream:
        return {r["IID"]: r for r in csv.DictReader(stream, delimiter=" ")}


def _compare(expected, actual):
    assert expected.keys() == actual.keys()
    for iid, row in expected.items():
        assert actual[iid].keys() == row.keys()
        for name, value in row.items():
            if name in {"IID", "FID", "FATHER_ID", "MOTHER_ID", "shared_metric",
                        "shared_total", "shared_n"} or value == "NA":
                assert actual[iid][name] == value, (iid, name)
            else:
                assert float(actual[iid][name]) == pytest.approx(float(value), abs=1e-10, rel=1e-10), (iid, name)


@pytest.fixture
def passes(monkeypatch):
    """Count visits to each dosage marker and the chromosome-wide origin iterator."""
    reads, origins = Counter(), Counter()
    read = observed._Observation.read
    infer = pgs_origin.iter_origin_blocks

    def count_reads(self, samples, variants, **kwargs):
        reads.update(self.sid[variants])
        return read(self, samples, variants, **kwargs)

    def count_origins(reader, *args, **kwargs):
        origins.update(np.unique(reader.chromosomes))
        yield from infer(reader, *args, **kwargs)

    monkeypatch.setattr(observed._Observation, "read", count_reads)
    monkeypatch.setattr(pgs_origin, "iter_origin_blocks", count_origins)
    return reads, origins


def test_two_pcs_share_reads_and_parental_origin(tmp_path, passes):
    generate(tmp_path)
    # Missing calls on a sibling, a mother in a trio and a child with a typed mother.
    missing = {"1:1000000:A:G": "F003_C2", "1:2000000:A:G": "F004_P1", "2:1000000:A:G": "F008_C1"}
    vcf = tmp_path / "masked.vcf"
    with (tmp_path / "raw.vcf").open() as src, vcf.open("w") as dst:
        for line in src:
            fields = line.rstrip().split("\t")
            if fields[0] == "#CHROM":
                header = fields
            elif not line.startswith("#") and fields[2] in missing:
                fields[header.index(missing[fields[2]])] = ".|."
            print(*fields, sep="\t", file=dst)

    panel = Path(__file__).resolve().parents[1] / "examples/wfadmix/examples/pc"
    first, second = (tmp_path / f"{pc}.weights.txt" for pc in ("PC1", "PC3"))
    wide = tmp_path / "loadings.txt"
    first.write_text((panel / first.name).read_text() + "absent 0.01 A G 0.3\n")
    pc3 = (panel / second.name).read_text().splitlines()[1:]
    with wide.open("w") as out, second.open("w") as other:
        print("SNP A1 A2 A1_FREQ PC1 PC3", file=out)
        print("SNP b A1 A2 A1_FREQ", file=other)
        for line, alternate in zip(first.read_text().splitlines()[1:], pc3):
            snp, b, a1, a2, freq = line.split()
            # The marker missing for F003 has zero loading on PC3.
            beta = 0. if snp == "1:1000000:A:G" else float(alternate.split()[1])
            print(snp, a1, a2, freq, b, beta, file=out)
            # Reverse the counted allele relative to PC1 in the second file.
            print(snp, -beta, a2, a1, 1 - float(freq), file=other)
        print("absent A G 0.3 0.01 0", file=out)

    args = ["--robust", "--vcf", str(vcf), "--vcf-pass-only", "--no-quality-filter",
            "--map", str(panel / "map_@.txt"), "--pedigree", str(tmp_path / "pedigree.txt"),
            "--batch_size", "17"]
    reads, origins = passes
    cli([str(tmp_path / "one"), *args, "--weights", str(first)])
    # PC1 includes all 200 genotyped variants, so the two-PC union is the same.
    once = reads.copy(), origins.copy()
    assert len(reads) == 200 and set(reads.values()) == {1}
    assert len(origins) == 2 and set(origins.values()) == {1}
    cli([str(tmp_path / "three"), *args, "--weights", str(second)])
    assert sum(reads.values()) == 399 and sum(origins.values()) == 4
    a, b = _read(tmp_path / "one"), _read(tmp_path / "three")
    assert len(a) == len(b) == 88
    assert (a["F003_C1"]["shared_n"], a["F003_C1"]["shared_total"]) == ("199", "201")
    assert (b["F003_C1"]["shared_n"], b["F003_C1"]["shared_total"]) == ("199", "199")
    for suffix, options in [
        ("wide", ["--weights", str(wide), "--beta_col", "PC1", "PC3"]),
        ("files", ["--weights", str(first), "--weights", str(second)]),
    ]:
        reads.clear()
        origins.clear()
        cli([str(tmp_path / suffix), *args, *options])
        assert (reads, origins) == once
        _compare(a, _read(tmp_path / f"{suffix}.PC1"))
        _compare(b, _read(tmp_path / f"{suffix}.PC3"))


def test_bed_union_preserves_per_score_chromosomes(tmp_path, passes):
    ped = tmp_path / "ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\nf 01 f1 m1\nf 02 f1 m1\ng 03 f2 m2\ng 04 f2 m2\n")
    g = np.array([[0, 2, 0, 1], [1, np.nan, 0, 1], [2, 0, 2, 0], [1, 0, 1, 2.]])
    for j, chrom in enumerate(["1", "2"]):
        to_bed(tmp_path / f"gen{chrom}.bed", g[:, 2*j:2*j+2].copy(),
               properties=dict(iid=["01", "02", "03", "04"], chromosome=[chrom]*2,
                               sid=list("abcd"[2*j:2*j+2]), allele_1=["A"]*2, allele_2=["G"]*2))
    # One score has no support on chromosome 2. The other uses both chromosomes,
    # with a mismatched allele at b and training frequencies for centering.
    first, second = tmp_path / "a.weights.txt", tmp_path / "b.weights.txt"
    first.write_text("SNP b A1 A2\na 1 A G\nb 2 G A\n")
    second.write_text("SNP b A1 A2 A1_FREQ\nd 3 G A .6\nc 0 A G .2\nb 4 C T .4\na 2 G A .5\n")
    args = ["--bed", str(tmp_path / "gen@"), "--pedigree", str(ped), "--batch_size", "1"]
    reads, origins = passes
    cli([str(tmp_path / "batch"), *args, "--weights", str(first), "--weights", str(second)])
    assert reads == Counter("abd") and not origins
    for axis, path, count, total, metric in [("a", first, 1, 2, "weight"), ("b", second, 2, 3, "loading")]:
        cli([str(tmp_path / axis), *args, "--weights", str(path)])
        actual = _read(tmp_path / f"batch.{axis}")
        _compare(_read(tmp_path / axis), actual)
        assert int(actual["01"]["shared_n"]) == count
        assert int(actual["01"]["shared_total"]) == total
        assert actual["01"]["shared_metric"] == metric


def test_labelled_parental_copies_read_once(tmp_path, monkeypatch, passes):
    ped = tmp_path / "ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\nf c1 dad 0\ng c2 0 mum\n")
    vcf, labels = tmp_path / "calls.vcf", tmp_path / "labels.vcf"
    header = ('##fileformat=VCFv4.2\n##SNIPar_haplotype_order=paternal|maternal\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tc1\tc2')
    a = "1\t100\ta\tA\tG\t.\tPASS\t.\tGT"
    b = "1\t200\tb\tA\tG\t.\tPASS\t.\tGT"
    vcf.write_text(f"{header}\tdad\tmum\n{a}\t0|1\t0|1\t0|1\t0|1\n{b}\t1|0\t1|0\t0|1\t0|1\n")
    labels.write_text(f"{header}\n{a}\t0|1\t0|1\n{b}\t.|.\t1|0\n")
    weights = tmp_path / "weights"
    weights.write_text("SNP A1 A2 A1_FREQ PC1 PC2\na G A .5 .1 -.2\nb G A .5 .5 0\n")
    decoded = []
    read = pgs_origin.read_phased_calls

    def count(source, rows, variants):
        decoded.extend(variants)
        return read(source, rows, variants)

    monkeypatch.setattr(pgs_origin, "read_phased_calls", count)
    cli([str(tmp_path / "batch"), "--robust", "--weights", str(weights), "--beta_col", "PC1", "PC2",
         "--pedigree", str(ped), "--vcf", str(vcf), "--parent-origin", str(labels), "--no-quality-filter"])
    assert sorted(decoded) == [0, 1] and not passes[1]
    pc1, pc2 = (_read(tmp_path / f"batch.PC{k}") for k in (1, 2))
    # The missing label at b costs c1 25/26 of PC1's mass and none of PC2's.
    assert float(pc1["c1"]["shared_mass"]) == pytest.approx(1/26)
    assert float(pc2["c1"]["shared_mass"]) == 1
    for scores, paternal, maternal in [(pc1, -.05, -.2), (pc2, .1, -.1)]:
        assert float(scores["c1"]["shared_paternal_haplotype"]) == pytest.approx(paternal)
        assert float(scores["c2"]["shared_maternal_haplotype"]) == pytest.approx(maternal)
