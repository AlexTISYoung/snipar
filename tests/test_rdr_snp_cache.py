"""One VCF decoding pass and exact replay of the screened family calls."""
import errno
import gzip
import json
from types import SimpleNamespace

import numpy as np
import pytest

from snipar import rdr_snp_cache, vcf
from snipar.markers import SNPBlock
from snipar.rdr_snp_matrices import build_snp_grms
from snipar.scripts.rdr import main
from test_rdr import check
from test_rdr_snp_matrices import inputs, pedigree
from test_rdr_snp_pipeline import simulate_panel


def test_one_shot_screening_and_duplicate_check(tmp_path):
    ids, d, hp, side = inputs()
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    mask = tmp_path / "mask"
    mask.write_text("chrom\tstart_cm\tend_cm\n1\t1\t3\n")
    # One entire block and one row in the next block are rejected.
    rejected = SNPBlock(["discard"], ["1"], [1], d[[2]], hp[[2]], side[[2]], cm=[1.])
    block = SNPBlock(["a", "b", "c"], ["1"]*3, [2, 3, 4], d[[0, 1, 1]], hp[[0, 1, 1]],
                     side[[0, 1, 1]], cm=[1., 2., 3.])
    options = dict(study_ld=True, mask=mask, maf_breaks=[], transmission_qc=True)
    ped = pedigree(tmp_path)
    first = [rejected, block]
    old = build_snp_grms(first, ids, ped, tmp_path/"old", **options)
    new = build_snp_grms(iter(first), ids, ped, tmp_path/"new", ld_cache_dir=scratch, **options)
    meta = new["study_ld"].pop("cache")
    assert meta["used"] and meta["replays"] == 1 and meta["variants"] == 2
    assert new["variants_read"] == 4
    assert new["qc"]["outside_mask_after_qc"] == new["qc"]["failed_call_rate_or_maf"] == 1
    assert new == old
    rejected.variant_ids = ["c"]  # both copies are rejected by QC
    with pytest.raises(ValueError, match="duplicate input variant"):
        build_snp_grms(iter(first), ids, ped, tmp_path/"bad", ld_cache_dir=scratch, **options)
    assert not list(scratch.iterdir()) and not (tmp_path/"bad").exists()


@pytest.mark.parametrize("mode", ["study", "family"])
def test_vcf_fitted_se_replay(tmp_path, monkeypatch, mode):
    check(tmp_path)
    simulate_panel(tmp_path)
    # Include a missing genotype and a fully filtered variant.
    rows = (tmp_path/"chip.vcf").read_text().splitlines()
    row = rows[3].split("\t")
    row[10] = ".|1"
    rows[3] = "\t".join(row)
    row = rows[4].split("\t")
    row[9:] = ["."] * (len(row) - 9)
    rows[4] = "\t".join(row)
    source = tmp_path/"chip.vcf.gz"
    with gzip.open(source, "wt") as handle:
        handle.write("\n".join(rows) + "\n")
    starts = []
    records = vcf._VCFReader.records

    def count(*args, **kwargs):
        starts.append(1)
        yield from records(*args, **kwargs)
    monkeypatch.setattr(vcf._VCFReader, "records", count)
    args = ["snp-rhe", "--vcf", str(source), "--pedigree", str(tmp_path/"ped"),
            "--origins", str(tmp_path/"orig.bp"), "--" + mode + "-ld", "--maf-breaks", ".01",
            "--phenotypes", str(tmp_path/"ph"), "--trait", "y", "--block-size", "7",
            "--probes", "128", "--fitted-component-se", "--component-se-probes", "32",
            "--min-call-rate", ".9", "--transmission-qc"]
    a, b = tmp_path/"cached", tmp_path/"reread"
    main([*args, "--out", str(a)])
    assert len(starts) == 1
    starts.clear()
    main([*args, "--no-ld-cache", "--out", str(b)])
    assert len(starts) == 3
    new = json.loads((a/"manifest.json").read_text())
    meta = new[mode+"_ld"].pop("cache")
    assert meta["used"] and meta["replays"] == 2 and meta["bytes"] > 0
    assert meta["variants"] == 47 and new["variants_read"] == 48
    assert new == json.loads((b/"manifest.json").read_text())
    for name in ("estimates.tsv", "transmission_qc.tsv", "fitted_components.tsv",
                 "fitted_covariance.tsv", "fit.json"):
        assert (a/name).read_bytes() == (b/name).read_bytes()
    assert not any("cache" in p.name for p in a.iterdir())


@pytest.mark.parametrize("stage", ["open", "full", "final"])
def test_insufficient_scratch_reopens_input(tmp_path, monkeypatch, stage):
    ids, d, hp, side = inputs()
    blocks = [SNPBlock([str(i)], ["1"], [i+1], d[i:i+1], hp[i:i+1], side[i:i+1])
              for i in range(len(d))]
    path = pedigree(tmp_path)
    options = dict(study_ld=True, maf_breaks=[])
    expected = build_snp_grms(blocks, ids, path, tmp_path/"uncached", **options)
    free = iter([0] if stage == "open" else [2**40, 0])
    monkeypatch.setattr(rdr_snp_cache.shutil, "disk_usage",
                        lambda p: SimpleNamespace(free=next(free)))
    if stage == "full":
        original = rdr_snp_cache.LDCache.write
        def disk_full(self, *args):
            if self.stats["variants"] == 1:
                self._disk_error(OSError(errno.ENOSPC, "test"))
            else:
                original(self, *args)
        monkeypatch.setattr(rdr_snp_cache.LDCache, "write", disk_full)
    actual = build_snp_grms(iter(blocks), ids, path, tmp_path/"cached", reopen=lambda: iter(blocks),
                            ld_cache_dir=tmp_path, **options)
    meta = actual["study_ld"].pop("cache")
    assert not meta["used"] and meta["fallback"] == "insufficient_space"
    assert actual == expected
    for item in expected["bins"]:
        for key in ("K", "Q"):
            np.testing.assert_array_equal(np.load(tmp_path/"uncached"/item[key]),
                                          np.load(tmp_path/"cached"/item[key]))


def test_cache_rejects_truncation_and_closes(tmp_path):
    with rdr_snp_cache.LDCache(tmp_path, tmp_path, 0, False) as cache:
        calls = np.array([[-1, 0, 1, 2, 0]], np.int8)
        cache.write(calls, None, np.array(["x"]), np.array(["1"]), np.array([4]),
                    np.array([.375]), np.array([.375]), None, np.array([True]))
        assert cache.ready()
        (rec,) = cache.replay(5, 0)
        np.testing.assert_array_equal(rec[0], calls)
        assert rec[-1] is None
        cache.file.seek(0)
        first = cache.file.read(1)
        cache.file.seek(0)
        cache.file.write(bytes([first[0] ^ 1]))
        with pytest.raises(ValueError, match="Corrupt"):
            list(cache.replay(5, 0))
        cache.file.truncate(1)
        with pytest.raises(ValueError, match="Truncated"):
            list(cache.replay(5, 0))
    assert cache.file.closed and not list(tmp_path.iterdir())


def test_cache_cannot_silently_drop_one_shot_input(tmp_path, monkeypatch):
    ids, d, hp, side = inputs()
    block = SNPBlock(["v"], ["1"], [10], d[:1], hp[:1], side[:1])
    monkeypatch.setattr(rdr_snp_cache.shutil, "disk_usage", lambda p: SimpleNamespace(free=0))
    with pytest.raises(OSError, match="Insufficient scratch"):
        build_snp_grms(iter([block]), ids, pedigree(tmp_path), tmp_path/"out",
                       study_ld=True, ld_cache_dir=tmp_path)
    assert not (tmp_path/"out").exists()
