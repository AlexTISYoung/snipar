"""Masked-parent checks retain missing, impossible and phase-ambiguous cases."""
import csv

import numpy as np
import pytest

from snipar.rdr_snp_matrices import FamilyRoster, SNPBlock, build_snp_grms
from snipar.rdr_snp_qc import TransmissionQC


def design(tmp_path):
    path = tmp_path / "roster.tsv"
    path.write_text(
        "family_id\tchild_id\tmother_id\tfather_id\tblock_id\n"
        "a\ta1\tma\tpa\tx\nb\tb1\tmb\tpb\ty\nc\tc1\tmc\tpc\tz\n"
    )
    ids = ["a1", "ma", "pa", "b1", "mb", "pb", "c1", "mc", "pc"]
    calls = np.array(
        [[1, 1, 0, 2, 1, 2, -1, 1, 0], [1, 0, 0, 0, 0, 1, 1, 1, 1], [0, 1, 0, 1, 1, 0, 2, 1, 2]],
        dtype=np.int8,
    )
    return path, ids, calls


def read(path):
    with (path / "transmission_qc.tsv").open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_check_preserves_missing_and_counts_impossible_calls(tmp_path):
    path, ids, g = design(tmp_path)
    q = TransmissionQC(FamilyRoster(ids, path))
    q.add(g, ["1", "1", "2"], "all", (g >= 0).sum(axis=1), [0.25, 0.8, 0.4])
    meta = q.save(tmp_path)
    assert meta["status"] == "observed" and meta["two_parent_families"] == 3
    rows = {(r["chrom"], r["call_rate"], r["retained_parent"]): r for r in read(tmp_path)}
    d = rows["1", "below_0.999", "mother"]
    assert d["child_calls"] == "2" and d["parent_heterozygotes"] == "3"
    assert float(d["missing_fraction"]) == pytest.approx(1 / 3)
    assert float(d["heterozygote_delta"]) == 0.0
    assert float(d["lower"]) == pytest.approx(-1 / 6)
    assert float(d["upper"]) == pytest.approx(1 / 6)
    assert float(d["weighted_lower"]) == pytest.approx(-1 / 12)
    assert float(d["weighted_upper"]) == pytest.approx(1 / 12)
    for parent in ("mother", "father"):
        r = rows["1", "complete", parent]
        assert r["incompatible"] == "1" and r["called_trios"] == "3"
    assert float(rows["1", "complete", "mother"]["weighted_delta"]) == pytest.approx(-0.3)
    assert rows["2", "complete", "father"]["weighted_delta"] == ""


def test_qc_does_not_change_matrices_and_is_independent_of_chunks(tmp_path):
    path, ids, g = design(tmp_path)

    def block(ix):
        return SNPBlock([str(i) for i in ix], ["1"] * len(ix), ix, g[ix])

    for name, batches, do_qc in [
        ("plain", [[0, 1, 2]], False),
        ("three", [[0], [1], [2]], True),
        ("one", [[0, 1, 2]], True),
    ]:
        result = build_snp_grms(
            [block(ix) for ix in batches],
            ids,
            path,
            tmp_path / name,
            min_call_rate=0.8,
            transmission_qc=do_qc,
        )
        assert ("transmission_qc" in result) == do_qc
    for mat in ("K.npy", "Q.npy"):
        a = np.load(tmp_path / "plain" / "common" / mat)
        np.testing.assert_array_equal(a, np.load(tmp_path / "one" / "common" / mat))
    assert read(tmp_path / "one") == read(tmp_path / "three")
    assert all(r["weighted_delta"] == "" for r in read(tmp_path / "one"))


def test_no_trios_and_default_for_experimental_instrument(tmp_path):
    path, ids, g = design(tmp_path)
    ref = tmp_path / "ref.tsv"
    ref.write_text("variant_id\ta1\ta2\ta1_freq\nv\tG\tA\t.008\n")
    block = SNPBlock(["v"], ["1"], [1], g[1:2], ref=["A"], alt=["G"])
    manifest = build_snp_grms(
        [block],
        ids,
        path,
        tmp_path / "only_duos",
        genotyped=[i for i in ids if not i.startswith("p")],
        frequency_file=ref,
        duo_het_below=0.01,
    )
    assert manifest["transmission_qc"]["status"] == "no_complete_trios"
    assert read(tmp_path / "only_duos") == []
