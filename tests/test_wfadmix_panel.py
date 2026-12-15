"""Aggregate-only donor selection and minimal GT-only reference exports."""
import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from snipar.wfadmix.learn import MODEL, _read
from snipar.wfadmix.panel import build, main
from snipar.wfadmix.phase import digest


def _inputs(root, k=2):
    vcf, mapping, model = (root / name for name in ("train.vcf", "map.tsv", "model.npz"))
    ids = [f"donor{i:02d}" for i in range(11)] + [f"other{i:02d}" for i in range(11)] + ["lowQ"]
    with vcf.open("w") as v, mapping.open("w") as m:
        print("##fileformat=VCFv4.2", "##private=unwanted", sep="\n", file=v)
        print(*"#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split(), *ids, sep="\t", file=v)
        print("chrom", "pos", "cm", sep="\t", file=m)
        for j in range(1, 51):
            print(1, j, j / 10, sep="\t", file=m)
            calls = ["0|0"] * 11 + ["1|1"] * 11 + ["0|1"]
            if j == 7:
                calls[0], calls[11] = "1|0", "0|1"
            print(1, j, "sensitive_id", "A", "G", "66", "PASS", "AC=98", "GT:DP",
                  *(gt + ":79" for gt in calls), sep="\t", file=v)
    _, grid, _ = _read(vcf, mapping, root)
    np.savez(model, version=MODEL, grid=grid, freq=np.tile([.05, .95][:k], (len(grid), 1)))
    return model, vcf, mapping, ids


def test_panel_uses_global_mixtures_and_rebuilds_minimal_vcf(tmp_path):
    model, vcf, mapping, ids = _inputs(tmp_path)
    out = tmp_path / "reference"
    main(["--vcf", str(vcf), "--map", str(mapping), "--model", str(model), "--out", str(out)])
    panel = out / "reference.tsv"
    expected = [f"{name}\tC{1 + int(i >= 11)}" for i, name in enumerate(ids[:-1])]
    assert panel.read_text().splitlines() == expected
    assert (out / "sources.txt").read_text() == "C1 C2\n"
    vcf_out = out / "reference.vcf.gz"
    text = gzip.open(vcf_out, "rt").read()
    assert not any(word in text for word in ("AC=", "lowQ", "DP", ":79", "unwanted", "sensitive_id"))
    calls = [s.split("\t") for s in text.splitlines() if not s.startswith("#")]
    assert len(calls) == 50 and calls[6][9] == "1|0" and calls[6][20] == "0|1"
    assert calls[6][:9] == ["1","7",".","A","G",".","PASS",".","GT"]
    selected, _, _ = _read(vcf_out, mapping, tmp_path)
    assert selected == ids[:-1]
    report = (out / "diagnostics.json").read_text()
    assert not any(name in report for name in ids)
    info = json.loads(report)
    assert info["excluded"] == 1 and info["counts"] == {"C1": 11, "C2": 11}
    assert info["sha256"]["reference"] == digest(vcf_out)
    assert info["sha256"]["panel"] == digest(panel)
    with pytest.raises(FileExistsError):
        build(model, vcf, mapping, out)
    assert panel.read_text().splitlines() == expected


def test_panel_candidate_allowlist_separates_calibration_samples(tmp_path):
    model, vcf, mapping, ids = _inputs(tmp_path)
    unrelated = tmp_path / "discovery.txt"
    keep = ids[1:11] + ids[12:22]
    unrelated.write_text("\n".join(keep) + "\n")
    out = tmp_path / "out"
    info = build(model, vcf, mapping, out, unrelated=unrelated)
    assert info["candidates"] == 20 and info["retained"] == [10, 10]
    assert _read(out / "reference.vcf.gz", mapping, tmp_path)[0] == keep
    assert ids[0] not in (out / "reference.tsv").read_text()


@pytest.mark.parametrize("minimum,donors", [(.50, 10), (1.01, 10), (.60, 1), (np.nan, 10), (.60, 12)])
def test_panel_thresholds_and_small_donor_groups(tmp_path, minimum, donors):
    model, vcf, mapping, _ = _inputs(tmp_path)
    out = tmp_path / "out"
    with pytest.raises(ValueError):
        build(model, vcf, mapping, out, minimum, donors)
    assert not out.exists()


@pytest.mark.parametrize("problem", ["map", "alleles", "version", "k1", "freq", "unphased", "space"])
def test_panel_rejects_mismatches_without_partial_publication(tmp_path, problem):
    model, vcf, mapping, _ = _inputs(tmp_path, k=1 if problem == "k1" else 2)
    if problem == "map":
        mapping.write_text(mapping.read_text().replace("1\t1\t0.1", "1\t1\t0.12"))
    if problem in {"alleles", "unphased", "space"}:
        key, new = {"alleles": ("\tA\tG\t", "\tG\tA\t"), "unphased": ("0|1", "0/1"),
                    "space": ("lowQ", "low Q")}[problem]
        vcf.write_text(vcf.read_text().replace(key, new, 1))
    if problem in {"version", "freq"}:
        with np.load(model, allow_pickle=False) as loaded:
            fields = dict(loaded)
        if problem == "version":
            fields["version"] = "incompatible"
        else:
            fields["freq"][0, 0] = np.nan
        np.savez(model, **fields)
    with pytest.raises(ValueError):
        build(model, vcf, mapping, tmp_path / "out")
    assert not (tmp_path / "out").exists()
