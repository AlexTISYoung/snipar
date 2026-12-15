"""Workbench hap-IBD conversion retains order, cM precision and input validation."""
import io
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples/rdr_aou"))
from workbench_inputs import genetic_map, write_segments


HEADER = "id1\thap1\tid2\thap2\tchrom\tstart_cm\tend_cm\n"
FULL = "B 2 A 1 chr1 10 70 0".split()
FULL_TSV = "B\t1\tA\t0\tchr1\t0.000000000\t2.000000000\n"


@pytest.fixture(params=["plink", "snipar"])
def coords(tmp_path, request):
    path = tmp_path / "map"
    if request.param == "plink":
        path.write_text("chr1 m0 0 10\nchr1 m1 0 40\nchr1 m2 2 70\n")
    else:
        path.write_text("pposition gposition\n10 0\n40 0\n70 2\n")
    return genetic_map(path, "chr1")


def test_segment_text_across_batch_boundary(coords):
    bp, cm = coords
    assert bp.flags.c_contiguous and cm.flags.c_contiguous
    rows = [FULL] * 8191 + [
        "A 1 B 2 chr1 12 39 0".split(),  # Positive bp span within a cM plateau.
        "A 1 B 2 chr1 41 41 0".split(),
        "A 1 B 2 chr1 41 69 0".split(),
        FULL,
    ]
    output = io.StringIO()
    count = write_segments(output, rows, "chr1", {"A", "B"}, bp, cm)
    assert count == 8193
    assert output.getvalue() == HEADER + FULL_TSV * 8191 + "A\t0\tB\t1\tchr1\t0.066666667\t1.933333333\n" + FULL_TSV


def test_no_segments(coords):
    output = io.StringIO()
    assert write_segments(output, [], "chr1", {}, *coords) == 0
    assert output.getvalue() == HEADER


@pytest.mark.parametrize("bad,message", [
    ("a short row", "invalid raw hap-IBD row"),
    ("B 0 A 1 chr1 10 70 0", "invalid raw hap-IBD row"),
    ("B 2 A 3 chr1 10 70 0", "invalid raw hap-IBD row"),
    ("B 2 A 1 1 10 70 0", "invalid raw hap-IBD row"),
    ("C 2 A 1 chr1 10 70 0", "segment names outside input VCF"),
    ("B 2 C 1 chr1 10 70 0", "segment names outside input VCF"),
    ("B 2 A 1 chr1 9 70 0", "segment endpoints outside map"),
    ("B 2 A 1 chr1 10 71 0", "segment endpoints outside map"),
    ("B 2 A 1 chr1 41 40 0", "segment endpoints outside map"),
    ("B 2 A 1 chr1 X 70 0", "invalid literal for int"),
])
def test_invalid_row_preserves_valid_prefix(coords, bad, message):
    output = io.StringIO()
    with pytest.raises(ValueError, match=message):
        write_segments(output, [FULL, bad.split()], "chr1", {"A", "B"}, *coords)
    assert output.getvalue() == HEADER + FULL_TSV
