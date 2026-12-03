"""The genotype-only pilot keeps every QC-passed member of a selected component."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples/rdr_aou"))
from v9_height import select_pilot


def test_complete_components_survive_order_and_id_reversal(tmp_path):
    kin = tmp_path / "kin.tsv"
    edges = [("1","2",.24), ("2","3",.11), ("3","X",.25), ("4","5",.2),
             ("6","7",.2), ("3","4",.09)]
    ids = set("123456789")
    def cohort(links):
        kin.write_text("i.s\tj.s\tkin\n" + "".join(f"{a}\t{b}\t{k}\n" for a,b,k in links))
        return select_pilot(ids, kin, 5, 177)
    selected, counts = cohort(edges)
    assert (selected, counts) == cohort([(j,i,k) for i,j,k in reversed(edges)])
    assert 2 <= len(selected) <= 5
    for group in [set("123"), set("45"), set("67")]:
        assert not selected.intersection(group) or group.issubset(selected)
    assert counts["candidate_components"] == 3 and counts["isolated_candidates"] == 2
    all_supported, _ = select_pilot(ids, kin, 10, 177)
    assert all_supported == set("1234567")
    with pytest.raises(ValueError, match="component fits"):
        select_pilot(set("123"), kin, 2, 177)
