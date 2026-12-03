"""Check the dosage-preserving contract at the pedigree phase to IBD boundary."""
from pathlib import Path
import sys

import pytest

EXAMPLES = Path(__file__).resolve().parents[1]/"examples/rdr_aou"
sys.path.insert(0,str(EXAMPLES))
from pedigree_phase import checked_vcf, sample_file


def test_preserves_genotypes_and_tracks_the_typed_side(tmp_path):
    pedigree=tmp_path/"families.tsv"
    pedigree.write_text("child_id\tfather_id\tmother_id\nc\tdummy\tm\n")
    got=sample_file(pedigree,["m","c","s"],tmp_path/"in.sample")
    assert got=={"c":["0","m"]}
    assert "c c 0 0 m 0 -9" in (tmp_path/"in.sample").read_text()
    raw,corrected,vcf=[tmp_path/name for name in ("a.haps","b.haps","c.vcf")]
    raw.write_text("chr1 id 45 C T 1 1 1 0 0 1\n")
    corrected.write_text("chr1 id 45 C T 1 1 0 1 0 1\n")
    assert checked_vcf(raw,corrected,vcf,"chr1",["m","c","s"])==(1,2)
    assert vcf.read_text().splitlines()[-1].endswith("1|1\t0|1\t0|1")
    corrected.write_text("chr1 id 45 C T 0 1 0 1 0 1\n")
    with pytest.raises(ValueError,match="dosage"):
        checked_vcf(raw,corrected,vcf,"chr1",["m","c","s"])
    corrected.write_text("chr1 id 54 C T 1 1 0 1 0 1\n")
    with pytest.raises(ValueError,match="marker identity"):
        checked_vcf(raw,corrected,vcf,"chr1",["m","c","s"])
