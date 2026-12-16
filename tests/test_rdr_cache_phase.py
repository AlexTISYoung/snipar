"""Physical VCF scans and parental-origin parity for cached GRDR marker matrices."""
from collections import Counter
import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from snipar.scripts.rdr import main
from snipar.vcf import _VCFReader
from test_rdr import check
from test_rdr_snp_pipeline import simulate_panel


@pytest.mark.parametrize("phase", ["duohmm", "unphased", "scaffold"])
def test_study_ld_one_decode_preserves_transmissions(tmp_path, monkeypatch, phase):
    check(tmp_path)
    simulate_panel(tmp_path)
    direct = tmp_path / "chip.vcf"
    genetic_map = tmp_path / "map1"
    genetic_map.write_text("pposition gposition\n1 0\n600 0.01\n")
    args = ["snp-grm", "--vcf", str(direct), "--pedigree", str(tmp_path / "ped"),
            "--study-ld", "--map", str(tmp_path / "map@"), "--transmission-qc",
            "--block-size", "7", "--ld-radius", "200", "--maf-breaks", ".01"]
    lines = direct.read_text().splitlines()
    if phase == "scaffold":
        # The family scaffold covers only the last 40 sites. Reverse its sample
        # order and allele coding. Unphased direct GTs still supply K everywhere.
        scaffold = tmp_path / "scaffold.vcf"
        with scaffold.open("w") as out:
            for line in lines:
                if line.startswith("##"):
                    print(line, file=out)
                    continue
                row = line.split("\t")
                row[9:] = row[9:][::-1]
                if not line.startswith("#"):
                    if int(row[1]) < 100:
                        continue
                    row[3], row[4] = row[4], row[3]
                    row[9:] = [gt.translate(str.maketrans("01", "10")) for gt in row[9:]]
                print("\t".join(row), file=out)
        args.extend(["--phase-vcf", str(scaffold), "--origins", str(tmp_path / "orig.bp")])
    if phase != "duohmm":
        lines = [line.replace("|", "/") for line in lines]
    # One missing genotype passes QC. Another site fails the call-rate filter.
    a, b = lines[-2].split("\t"), lines[-1].split("\t")
    a[-1] = "./."
    b[-5:] = ["./."] * 5
    lines[-2:] = ["\t".join(a), "\t".join(b)]
    direct.write_text("\n".join(lines) + "\n")

    decoded = Counter()
    records = _VCFReader.records

    def count_records(reader, *args, **kwargs):
        for record in records(reader, *args, **kwargs):
            decoded[Path(record[0]).name] += 1
            yield record

    monkeypatch.setattr(_VCFReader, "records", count_records)
    cached, reopened = tmp_path / "cached", tmp_path / "reopened"
    for folder, options, scans in [(cached, [], 1), (reopened, ["--no-ld-cache"], 2)]:
        decoded.clear()
        main([*args, *options, "--out", str(folder)])
        assert decoded["chip.vcf"] == 48 * scans
        if phase == "scaffold":
            assert decoded["scaffold.vcf"] == 40

    actual = json.loads((cached / "manifest.json").read_text())
    reference = json.loads((reopened / "manifest.json").read_text())
    assert actual["study_ld"].pop("cache")["used"]
    for key in ("study_ld", "parental_origin", "variants_read", "qc", "bins", "transmission_qc"):
        assert actual[key] == reference[key]
    assert actual["variants_read"] == 48
    assert actual["qc"]["failed_call_rate_or_maf"] == 1
    supported = sum(b["supported_duo_family_loci"] for b in actual["bins"])
    if phase == "unphased":
        assert actual["parental_origin"]["unphased_chromosomes"] == [1]
        assert supported == 0
    else:
        assert supported > 0
    for b in actual["bins"]:
        for name in ("K", "Q"):
            np.testing.assert_array_equal(np.load(cached / b[name]), np.load(reopened / b[name]))
    assert (cached / "transmission_qc.tsv").read_bytes() == (reopened / "transmission_qc.tsv").read_bytes()
    with gzip.open(cached / "study_ld.tsv.gz") as a, gzip.open(reopened / "study_ld.tsv.gz") as b:
        assert a.read() == b.read()
