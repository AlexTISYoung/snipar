"""Phased BGEN input for both GRDR matrix builders and the hap-IBD scaffold."""
from contextlib import ExitStack
import io
import json

import numpy as np
import pytest

from snipar import rdr_bgen
from snipar.rdr_snp_matrices import main
from snipar.vcf import _PhasedWriter


IDS = ["a", "b", "c", "d", "e", "p", "m", "q"]
CALLS = np.array(
    [
        [[0, 0], [1, 1], [0, 1], [1, 0], [1, 0], [0, 1], [0, 0], [1, 0]],
        [[1, 0], [0, 0], [0, 0], [1, 0], [0, 1], [1, 0], [0, 1], [0, 1]],
        [[1, 1], [0, 1], [0, 1], [0, 0], [0, 1], [0, 0], [1, 1], [1, 0]],
    ],
    dtype=np.int8,
)


def write(path, chrom="01", order=None, calls=CALLS):
    if order is None:
        order = np.arange(len(IDS))
    with ExitStack() as stack:
        w = _PhasedWriter(stack, path, [IDS[j].encode() for j in order])
        for k, h in enumerate(calls[:, order]):
            w.write(
                chrom.encode(),
                10 * (k + 1),
                f"rs{chrom}_{k}".encode(),
                b"A",
                b"G",
                h[:, 0].copy(),
                h[:, 1].copy(),
            )
        w.finish()


def test_preserve_phase_missing_and_reorder_by_id(tmp_path):
    calls = CALLS.copy()
    calls[0, 1] = [-1, -1]
    write(tmp_path / "x1.bgen", calls=calls)
    write(tmp_path / "x2.bgen", chrom="chr2", order=np.arange(7, -1, -1))
    ids, blocks = rdr_bgen.phased_bgen([tmp_path / "x@"], 2)
    b = list(blocks)
    assert ids == IDS and [z.chrom[0] for z in b] == ["1", "1", "2", "2"]
    assert [len(z.pos) for z in b] == [2, 1, 2, 1]
    np.testing.assert_array_equal(np.vstack([z.haplotypes for z in b]), np.vstack([calls, CALLS]))
    assert b[0].dosage[0, 1] == -1
    with pytest.raises(ValueError, match="sample sets differ"):
        list(rdr_bgen.phased_bgen([tmp_path / "x1"], 1, keep=["missing"])[1])
    with pytest.raises(ValueError, match="distinct"):
        rdr_bgen.phased_bgen([tmp_path / "x1.bgen", tmp_path / "x1"], 2)


def test_keep_requested_scaffold_copy_order(tmp_path):
    file = tmp_path / "chr1.bgen"
    write(file)
    ids, targets = tmp_path / "ids", tmp_path / "positions"
    ids.write_text("q\nb\nc\n")
    targets.write_text("chr1\t10\nchr1\t20\nchr2\t30\n")
    out = io.StringIO()
    rdr_bgen.export_scaffold(file, "chr1", ids, targets, 15, 60, out)
    assert out.getvalue().splitlines()[-1].split("\t") == [
        "chr1",
        "20",
        "rs01_1",
        "A",
        "G",
        ".",
        "PASS",
        ".",
        "GT",
        "0|1",
        "0|0",
        "0|0",
    ]
    assert len([x for x in out.getvalue().splitlines() if not x.startswith("#")]) == 1
    with pytest.raises(ValueError, match="No matching"):
        rdr_bgen.export_scaffold(file, "chr1", ids, targets, 200, 300, out)


def test_require_two_confident_calls(monkeypatch):
    p = np.array(
        [
            [[1, 0, 0, 1]],
            [[0.99, 0.01, 1, 0]],
            [[0, 1, 0.993, 0.007]],
            [[np.nan] * 4],
            [[0.55, 0.45, 0.95, 0.05]],
        ],
        np.float32,
    )
    from snipar.read import bgen
    monkeypatch.setattr(bgen, "read_diploid_probabilities", lambda *args: p)
    ds, h = bgen.read_phased_calls(None, range(5), [0])
    np.testing.assert_array_equal(ds, [[1, -1, 1, -1, -1]])
    np.testing.assert_array_equal(h[0], [[0, 1], [-1, -1], [1, 0], [-1, -1], [-1, -1]])


def test_phased_bgen_marker_matrices_match_vcf_and_separate_scaffold(tmp_path):
    bgen = tmp_path / "panel.bgen"
    write(bgen)
    ped = tmp_path / "pedigree.tsv"
    ped.write_text(
        "family_id\tchild_id\tmother_id\tfather_id\tblock_id\n"
        "A\ta\tu\tv\tA\nA\tb\tu\tv\tA\n"
        "B\tc\tm\tp\tB\nC\td\tw\tq\tC\nC\te\tw\tq\tC\n"
    )
    origins = tmp_path / "origins.tsv"
    origins.write_text(
        "child_id\tparent_id\tchrom\tstart_bp\tend_bp\thap\n" "d\tq\t1\t1\t31\t0\ne\tq\t1\t1\t31\t0\n"
    )
    vcf = tmp_path / "panel.vcf"
    lines = ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(IDS)]
    for j, h in enumerate(CALLS):
        lines.append(
            f"1\t{10*(j+1)}\trs01_{j}\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(f"{i}|{k}" for i, k in h)
        )
    vcf.write_text("\n".join(lines) + "\n")
    for label, opts in [
        ("vcf", ["--vcf", str(vcf)]),
        ("bgen", ["--bgen", str(bgen)]),
        ("phase", ["--vcf", str(vcf), "--phase-bgen", str(bgen)]),
    ]:
        main(
            [
                *opts,
                "--origins",
                str(origins),
                "--pedigree",
                str(ped),
                "--block-size",
                "2",
                "--out",
                str(tmp_path / label),
            ]
        )
    for m in ("K.npy", "Q.npy"):
        ref = np.load(tmp_path / "vcf" / "common" / m)
        for root in ("bgen", "phase"):
            np.testing.assert_array_equal(np.load(tmp_path / root / "common" / m), ref)
    # No external origins needed. Three markers do not identify these
    # transmissions at 99% confidence. The sibling mean remains available.
    flags = ["--vcf", str(vcf), "--phase-bgen", str(bgen), "--pedigree", str(ped)]
    main([*flags, "--out", str(tmp_path / "auto")])
    manifest = json.loads((tmp_path / "auto/manifest.json").read_text())
    assert manifest["bins"][0]["supported_duo_family_loci"] == 0
    with pytest.raises(SystemExit):
        main([*flags, "--no-auto-origins", "--out", str(tmp_path / "invalid")])
