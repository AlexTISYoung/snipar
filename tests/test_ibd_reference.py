"""External AF and LD calibration, including a retained variant fixed in the study."""
import gzip

import h5py
import numpy as np
import pytest

from snipar import ibd_reference as ref
from snipar.scripts import ibd, family


def test_align_reference(tmp_path, capsys):
    panel = tmp_path / "cal_22.tsv.gz"
    with gzip.open(panel, "wt") as out:
        out.write(
            "#CHR BP A1 A2 AF L2 N\nchr22 50 G A .7 4 1000\n22 40 C T .2 .1 900\n"
            "22 50 T G .1 5 900\n21 40 T C .9 3 800\n"
        )
    x = ref.read_reference(
        tmp_path / "cal_@.tsv.gz", 22, [50, 40, 51, 50], [["A", "G"], ["C", "T"], ["C", "T"], ["T", "G"]]
    )
    np.testing.assert_array_equal(x.keep, [1, 1, 0, 1])
    np.testing.assert_allclose(x.freq, [0.3, 0.2, np.nan, 0.1])
    np.testing.assert_allclose(x.weight, [0.25, 1, np.nan, 0.2])
    assert "Dropping 1" in capsys.readouterr().err
    with pytest.raises(ValueError, match="Duplicate"):
        ref.read_reference(panel, 22, [50, 50], [["A", "G"], ["G", "A"]])
    with pytest.raises(ValueError, match="No reference"):
        ref.read_reference(panel, 22, [50], [["T", "C"]])


@pytest.mark.parametrize(
    "title,body",
    [
        ("AF", "1.1"),
        ("AF", "nan"),
        ("WEIGHT", "0"),
        ("WEIGHT", "2"),
        ("L2", "inf"),
        ("N", "14"),
        ("WEIGHT L2", ".9 4"),
        ("AF AF", ".3 .3"),
        ("AF", ".1\n22 47 G A .9"),
    ],
)
def test_reference_bad_value(tmp_path, title, body):
    path = tmp_path / "ref"
    path.write_text("CHR BP A1 A2 " + title + "\n22 47 A G " + body + "\n")
    with pytest.raises(ValueError):
        ref.read_reference(path, 22, [47], [["A", "G"]])


def test_one_individual_per_sibship_and_warnings(capsys):
    rows = np.arange(2400) * 2
    pairs = rows.reshape(-1, 2)
    chosen = ref.calibration_rows(rows, pairs, None)
    assert len(chosen) == len(np.unique(chosen // 2)) == 1000
    assert not capsys.readouterr().err
    np.testing.assert_array_equal(ref.calibration_rows(rows, pairs, None), chosen)
    for af, ld in ((None, None), ([0.4], None), (None, [0.1]), ([0.4], [0.1])):
        panel = ref.MarkerReference([True], af, ld)
        selected = ref.calibration_rows(rows[:10], pairs[:5], panel)
        warning = capsys.readouterr().err
        assert ("frequencies from" in warning) == (af is None)
        assert ("LD from" in warning) == (ld is None)
        assert ("--ibd-reference" in warning) == (af is None or ld is None)
        np.testing.assert_array_equal(selected, np.arange(10 if ld is None else 0))


def vcf(path, names, gt):
    with path.open("w") as out:
        out.write("##fileformat=VCFv4.2\n##contig=<ID=22>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for j, site in enumerate(gt):
            print(
                22,
                20101000 + 3500 * j,
                f"rs{j}",
                "A",
                "C",
                ".",
                "PASS",
                ".",
                "GT",
                *(f"{a}|{b}" for a, b in site),
                sep="\t",
                file=out,
            )
    return str(path)


def test_build_and_reuse_reference_without_ld_or_parents(tmp_path, capsys, monkeypatch):
    rng = np.random.default_rng(8166)
    genotypes = rng.integers(0, 2, (42, 13, 2))
    genotypes[:, 0, 0] = 0
    genotypes[:, 1, 0] = 1
    names = [f"r{i}" for i in range(13)]
    keep = tmp_path / "keep"
    keep.write_text("FID IID\n" + "".join(f"g {i}\n" for i in names[:-1]))
    words = ["--threads", "1", "--min_maf", "0", "--no-quality-filter"]
    (file,) = ibd.main(
        ibd.parser.parse_args(
            [
                *words,
                "--make-reference",
                "--reference-keep",
                str(keep),
                "--vcf",
                vcf(tmp_path / "panel.vcf", names, genotypes),
                "--out",
                str(tmp_path / "panel@"),
            ]
        )
    )
    with gzip.open(file, "rt") as stream:
        data = np.loadtxt(stream, dtype=str, skiprows=1)
    np.testing.assert_array_equal(data[:, 7].astype(int), 12)
    assert np.all(data[:, 3:5] == ["A", "C"])
    np.testing.assert_allclose(data[:, 5].astype(float), 1 - genotypes[:, :12].mean(axis=(1, 2)))
    assert "Only 12" in capsys.readouterr().err
    ped = tmp_path / "ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\nf a fa ma\nf b fa ma\n")
    sib = genotypes[:, 5:7].copy()
    sib[0] = 0
    words += [
        "--vcf",
        vcf(tmp_path / "sib.vcf", ["a", "b"], sib),
        "--pedigree",
        str(ped),
        "--ibd-reference",
        str(tmp_path / "panel@.ibd.reference.tsv.gz"),
        "--out",
        str(tmp_path / "sib@"),
    ]
    import snipar.ibd

    monkeypatch.setattr(
        snipar.ibd, "compute_ld_scores_packed", lambda *a: pytest.fail("recomputed reference LD")
    )
    ibd.main(ibd.parser.parse_args([*words, "--hbd", "--posterior", "--ld_out"]))
    captured = capsys.readouterr()
    assert "GRCh38" in captured.err and "Small in-sample" not in captured.err
    assert "no informative" in captured.out
    difference = np.mean(np.abs(1 - sib.mean(axis=(1, 2)) - data[:, 5].astype(float)))
    assert f"difference from reference = {difference:.4f} on 42 retained SNPs in 2 siblings" in captured.out
    with h5py.File(tmp_path / "sib22.ibd.posterior.hdf5") as h:
        assert len(h["positions"]) == 42 and h["positions"][0] == 20101000
        np.testing.assert_allclose(h["hbd/reference_frequency"][:], data[:, 5].astype(float))
    with gzip.open(tmp_path / "sib22.l2.ldscore.gz", "rt") as stream:
        ld = np.loadtxt(stream, skiprows=1, usecols=3)
    np.testing.assert_allclose(1.0 / ld, data[:, 6].astype(float), rtol=1.0e-5)
    with pytest.raises(ValueError, match="GRCh37"):
        ibd.main(ibd.parser.parse_args([*words, "--genome-build", "GRCh37"]))


@pytest.mark.parametrize("phased", [True, False])
def test_family_imputation_uses_original_family_and_marker_evidence(tmp_path, phased):
    rng = np.random.default_rng(4208)
    calls = rng.integers(0, 2, (48, 7, 2))
    # Include a typed father. Each child has a transmitted parental haplotype.
    calls[:, 1, 0] = calls[:, 0, 0]
    calls[:, 2, 0] = calls[:, 0, 1]
    calls[:, 3, 0] = calls[:, 0, 0]
    names = ["dad", "a", "b", "c", "x", "y", "z"]
    ped = tmp_path / "ped"
    ped.write_text(
        "FID IID FATHER_ID MOTHER_ID\n"
        + "".join(f"f {c} dad mom\n" for c in "abc")
        + "".join(f"g {c} fa ma\n" for c in "xyz")
    )
    panel = tmp_path / "ref"
    panel.write_text(
        "CHR BP A1 A2 AF WEIGHT\n"
        + "".join(f"22 {20101000+3500*j} C A 0.25 .8\n" for j in range(48) if j != 13)
    )
    opts = [
        "--vcf",
        vcf(tmp_path / "input.vcf", names, calls),
        "--pedigree",
        str(ped),
        "--threads",
        "1",
        "--impute",
        "--p_error",
        ".001",
        "--chunks",
        "3",
        "--min_maf",
        "0",
        "--no-quality-filter",
    ]
    family.main(
        family.parser.parse_args(
            [
                *opts,
                "--hbd",
                "--ibd-reference",
                str(panel),
                "--out",
                str(tmp_path / "out@"),
                *([] if phased else ["--unphased-ibd"]),
            ]
        )
    )
    with h5py.File(tmp_path / "out22.hdf5") as file, h5py.File(
        tmp_path / "out22.ibd.posterior.hdf5"
    ) as h:
        assert bool(h["hbd"].attrs["phased"]) == phased
        assert h["hbd/families"].shape == (2, 6)
        assert "robust_imputed_par_gts" in file
        counts = file["hbd_num_sibships"][:]
        assert counts[13] == 0 and np.all(np.delete(counts, 13) == 2)
        rows = file["families"].asstr()[:].tolist()
        for j, fam in enumerate(h["hbd/families"][:]):
            row = rows.index("f" if fam[4] else "g")
            expected = h["hbd/parental"][j, :, 0] + 0.75 * h["hbd/parental"][j, :, 1]
            np.testing.assert_allclose(np.delete(file["imputed_par_gts"][row], 13), expected, atol=0.001)


def test_sample_counts_and_compressed_selection(tmp_path, capsys):
    ids = tmp_path / "subset.txt.gz"
    with gzip.open(ids, "wt") as f:
        f.write("#IID\na\nb\nc\n")
    assert ref.reference_ids(ids) == {"a", "b", "c"}
    with gzip.open(ids, "at") as f:
        f.write("a\n")
    with pytest.raises(ValueError, match="distinct"):
        ref.reference_ids(ids)

    # A single well-called marker does not make a small external panel large.
    table = tmp_path / "panel"
    table.write_text("CHR BP A1 A2 AF N\n1 5 A C .8 1300\n1 6 A G .3 100\n1 9 C T .2 103\n")
    ref.read_reference(table, 1, [5, 6, 9], [["A", "C"], ["A", "G"], ["C", "T"]])
    assert "fewer than 500 people at 2 of 3" in capsys.readouterr().err
    ref.read_reference(table, 1, [6, 9], [["A", "G"], ["C", "T"]])
    assert "at most 103" in capsys.readouterr().err


@pytest.mark.parametrize("columns", ["AF", "WEIGHT", "AF WEIGHT"])
def test_partial_references_apply_only_requested_quantities(tmp_path, capsys, columns):
    # Site 0 is monomorphic in this pair. Site 2 has no reference match.
    gt = np.array([[[0, 0], [0, 0]], [[0, 0], [0, 1]], [[0, 1], [0, 1]], [[0, 1], [1, 1]]])
    table = tmp_path / "panel"
    row = " ".join({"AF": "0.3", "WEIGHT": "0.2"}[key] for key in columns.split())
    table.write_text(
        f"CHR BP A1 A2 {columns} N\n"
        + "".join(f"22 {20101000 + 3500 * j} C A {row} 1250\n" for j in (0, 1, 3))
    )
    ped = tmp_path / "ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\nf a f m\nf b f m\n")
    opts = [
        "--vcf",
        vcf(tmp_path / "sib.vcf", ["a", "b"], gt),
        "--pedigree",
        str(ped),
        "--threads",
        "1",
        "--p_error",
        "0.001",
        "--no-quality-filter",
        "--unphased-ibd",
        "--posterior",
        "--ibd-reference",
        str(table),
        "--ld_out",
        "--out",
        str(tmp_path / "fam@"),
    ]
    ibd.main(ibd.parser.parse_args(opts))
    log = capsys.readouterr()
    msg = log.err
    assert ("difference from reference" in log.out) == ("AF" in columns)
    assert "Dropping 1 unmatched" in msg
    assert ("Small in-sample" in msg) == (columns != "AF WEIGHT")
    assert ("frequencies from" in msg) == ("AF" not in columns)
    assert ("LD from" in msg) == ("WEIGHT" not in columns)
    with h5py.File(tmp_path / "fam22.ibd.posterior.hdf5") as h:
        expected = [20101000, 20104500, 20111500] if "AF" in columns else [20104500, 20111500]
        np.testing.assert_equal(h["positions"][:], expected)
        np.testing.assert_allclose(h["probabilities"][:].sum(axis=-1), 1.0, atol=1e-6)
    with gzip.open(tmp_path / "fam22.l2.ldscore.gz", "rt") as stream:
        ld = np.loadtxt(stream, skiprows=1, usecols=3)
    np.testing.assert_allclose(ld, 5.0 if "WEIGHT" in columns else 1.0)


def test_reference_difference_uses_observed_sibling_sites_across_blocks():
    x = np.arange(70000) / 70000
    q = x.copy()
    q[0] = .1
    q[-1] -= .15
    x[7] = np.nan
    # An uncalled site and an explicitly excluded site have no weight.
    q[3] = .5
    m = np.delete(np.arange(len(x)), 3)
    n, gap = ref.frequency_difference(x, q, m[::-1])
    assert n == len(x) - 2 and gap == pytest.approx(.25 / n)
    assert ref.frequency_difference(x, q, np.array([7])) == (0, None)
