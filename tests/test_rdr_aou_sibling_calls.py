"""Regressions at the native caller/Workbench chromosome boundary."""
import csv
import gzip
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples/rdr_aou"))
from sibling_ibd import prepare_pedigree, support_ranges, write_states


def test_typed_parent_shared_between_half_sibships(tmp_path):
    source = tmp_path / "families.tsv"
    source.write_text("family_id\tchild_id\tfather_id\tmother_id\n"
                      "first\ta\td\t0\nfirst\tb\td\t0\nfirst\tc\td\t0\n"
                      "second\te\td\t0\nsecond\tf\td\t0\nthird\ty\td\t0\n")
    native = tmp_path / "pedigree.tsv"
    pairs = prepare_pedigree(source, set("abcdefy"), native)
    assert pairs == {("a","b"), ("b","c"), ("a","c"), ("e","f")}
    with native.open() as f:
        rows = {r["IID"]: r for r in csv.DictReader(f,delimiter="\t")}
    assert all(r["FATHER_ID"] == "d" for r in rows.values())
    assert rows["a"]["MOTHER_ID"] == rows["c"]["MOTHER_ID"] != rows["e"]["MOTHER_ID"]


def test_single_marker_run_and_uncovered_gap(tmp_path):
    native = tmp_path / "native.gz"
    calls = tmp_path / "converted.gz"
    positions = np.array([10, 20, 80, 90])
    cm = np.array([0., .1, .9, 1.])
    assert support_ranges(cm, .5) == [(0., .1), (.9, 1.)]
    boundaries = np.array([0., .05, .5, .95, 1.])
    text = ("ID1\tID2\tIBDType\tChr\tstart_coordinate\tstop_coordinate\n"
            "a\tb\t0\t22\t10\t10\na\tb\t2\t22\t20\t80\na\tb\t1\t22\t90\t90\n")
    with gzip.open(native, "wt") as f:
        f.write(text)
    assert write_states(native, calls, "chr22", {("a","b")}, positions, boundaries) == 3
    with gzip.open(calls, "rt") as f:
        states = [(float(r["start_cm"]),float(r["end_cm"]),int(r["state"]))
                  for r in csv.DictReader(f,delimiter="\t")]
    assert states == [(0.,.05,0),(.05,.95,2),(.95,1.,1)]
    with gzip.open(native, "wt") as f:
        f.write(text.replace("20\t80","80\t80"))
    with pytest.raises(ValueError, match="coverage"):
        write_states(native, calls, "chr22", {("a","b")}, positions, boundaries)
    assert write_states(None, calls, "chr22", set(), [], []) == 0
    with gzip.open(calls, "rt") as f:
        assert len(f.readlines()) == 1
