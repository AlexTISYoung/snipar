"""FLARE label, posterior and phase handling with known tiny fixtures."""

import gzip
import runpy
from pathlib import Path

import numpy as np
import pytest

from snipar.wfadmix.lai import convert


def vcf(path, fmt, calls, labels="##ANCESTRY=<C=2,A=0,B=1>\n"):
    path.write_text(
        "##fileformat=VCFv4.2\n" + labels +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n" +
        f"1\t10\t.\tG\tT\t.\tPASS\t.\t{fmt}\t{calls}\n")
    return path


def test_convert_by_ancestry_code_and_format(tmp_path):
    data = vcf(tmp_path / "source.vcf", "GT:AN2:AN1:ANP1:ANP2",
               "1|0:1:2:0.01,0.03,0.96:0.1,0.8,0.1\t0|1:2:0:1,0,0:0.33,0.33,0.34")
    phase = vcf(tmp_path / "phase.vcf", "GT", "1|0\t0|1", labels="")
    result = tmp_path / "out.tsv.gz"
    convert(data, result, phased=phase)
    with gzip.open(result, "rt") as f:
        assert f.read().splitlines() == [
            "chrom\tpos\tsample\thap1\thap2\tconf1\tconf2",
            "1\t10\ts1\tC\tB\t0.96\t0.8",
            "1\t10\ts2\tA\tC\t1.0\t0.34",
        ]
    vcf(phase, "GT", "0|1\t0|1", labels="")
    with pytest.raises(ValueError, match="GT mismatch"):
        convert(data, result, phased=phase)
    with gzip.open(result, "rt") as f:
        assert len(f.readlines()) == 3  # failed replacement left original intact


def test_hard_only_requires_explicit_opt_in(tmp_path):
    data = vcf(tmp_path / "source.vcf", "GT:AN1:AN2", "0|1:1:4\t1|1:0:2", labels="")
    result = tmp_path / "calls.tsv"
    with pytest.raises(ValueError, match="labels"):
        convert(data, result, allow_hard=True)
    names = "EAS AMR EUR AFR SAS".split()
    with pytest.raises(ValueError, match="No probabilities"):
        convert(data, result, labels=names)
    convert(data, result, labels=names, allow_hard=True)
    assert result.read_text().splitlines()[1] == "1\t10\ts1\tAMR\tSAS\tNA\tNA"


@pytest.mark.parametrize("field", [
    "1|1:2:0:1,0,0:1,0,0", "1/0:0:0:1,0,0:1,0,0", "1|0:-1:0:0,0,1:1,0,0",
    "1|0:0:0:1,0,0:1,1,0", "1|0:0:0:1,0,0:nan,0,0",
])
def test_invalid_calls(tmp_path, field):
    data = vcf(tmp_path / "source.vcf", "GT:AN1:AN2:ANP1:ANP2", f"{field}\t{field}")
    with pytest.raises(ValueError):
        convert(data, tmp_path / "new.tsv")
    assert not (tmp_path / "new.tsv").exists()


def test_permutation_and_allele_order():
    benchmark = runpy.run_path(str(Path(__file__).parents[1] / "examples/wfadmix/scripts/lai_benchmark.py"))
    truth = np.array([[0, 0, 1, 2, 2, 1], [2, 2, 2, 1, 1, 1]])
    perm = benchmark["align"](np.array([2, 0, 1])[truth], truth, 1, 3)
    np.testing.assert_array_equal(perm, [1, 2, 0])
    # Swapping phased homologues leaves diploid dosage unchanged.
    scores = benchmark["metrics"](truth, truth[::-1], np.ones_like(truth), 3)
    assert scores["dose_rmse"] == 0
    assert scores["hap_accuracy"] < 1
    assert scores["true_changes"] == 2  # boundaries at chromosome starts excluded
    assert benchmark["boundary_f1"](truth, truth) == 1

    # A second chromosome can have a different component key in a joint fit.
    truth = np.tile(np.arange(benchmark["M"] * 2) % 3, (2, 1))
    pred = truth.copy()
    pred[:, benchmark["M"]:] = (pred[:, benchmark["M"]:] + 1) % 3
    audit = benchmark["chromosome_audit"](pred, truth, 1, True)
    assert audit == {"chr_permutations": "ABC/CAB", "chr_aligned_accuracy": 1.}
