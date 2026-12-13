"""Population transition maps never change the physical reporting grid."""
from types import SimpleNamespace

import numpy as np
import pytest

from snipar import ancestry_maps, map_panel, ibd
from snipar.scripts import ibd as command


def test_1kg_labels_and_reference_export(tmp_path, capsys):
    labels = tmp_path / "label"
    labels.write_text("FID IID Superpopulation\nf x CEU\nf y eas\nf p AFR\n")
    plan = ancestry_maps.AncestryMaps(
        labels, tmp_path, pedigree=np.array([["f", "x", "p", "m"], ["f", "y", "p", "m"]])
    )
    pat, mat = plan.family(["y", "x"])
    assert pat == (("AFR", 1.0),)
    assert mat == (("CEU", 0.5), ("EAS", 0.5))
    assert plan.duo("p", "x") == pat
    assert len(map_panel.populations(["ALL"])) == 26
    assert map_panel.populations(["EUR", "CEU"]) == sorted(map_panel.GROUPS["EUR"])
    assert set(map_panel.populations(list(map_panel.GROUPS))) == set(map_panel.SHA256)
    with pytest.raises(ValueError, match="GRCh37"):
        ancestry_maps.AncestryMaps(labels, tmp_path, build="GRCh37")
    with pytest.raises(ValueError, match="Unknown"):
        map_panel.populations(["US"])
    file = tmp_path / "common.map"
    map_panel.export_reference("chr22", file, "snipar")
    assert "GRCh38" in capsys.readouterr().err
    pos = np.array([18_202_376, 19_456_778, 20_222_888, 36_000_000])
    source = SimpleNamespace(bed=False)
    np.testing.assert_allclose(
        ibd._ibd_map(source, 22, pos, None), ibd._ibd_map(source, 22, pos, file), rtol=1.0e-13
    )
    assert "GRCh38" in capsys.readouterr().err
    with pytest.raises(ValueError, match="GRCh37"):
        ibd._ibd_map(source, 22, pos, None, genome_build="GRCh37")


def test_mixtures_common_lengths_and_map_cache(tmp_path, monkeypatch):
    labels = tmp_path / "labels"
    labels.write_text("IID CEU EUR DEFAULT\nu 1 3 0\nv 0 0 1\n")
    plan = ancestry_maps.AncestryMaps(labels, tmp_path)
    pos = np.array([100, 200, 300])
    ref = np.array([0.0, 0.8, 1.0])

    def members(folder, pop, chrom):
        return pos, np.array([0.0, 0.9 if pop == "CEU" else 0.4, 1.0])

    monkeypatch.setattr(map_panel, "load_population", members)
    grid = plan.grid("chr22", ["u", "v"], pos, ref)
    grid.prepare(plan.labels.values())
    np.testing.assert_allclose(grid.coordinates(plan.labels["u"]), [0.0, 0.6, 1.0])
    np.testing.assert_allclose(grid.coordinates(plan.labels["v"]), ref)
    np.testing.assert_allclose(grid.coordinates(grid.averaged([1, 0])), [0.0, 0.7, 1.0])
    np.testing.assert_allclose(ref, [0.0, 0.8, 1.0])
    with pytest.raises(ValueError, match="Missing"):
        plan.family(["absent"])


def test_calibration_interpolates_fine_scale_and_protects_hotspot_gaps():
    pos = np.array([10, 20, 30, 40, 50, 60, 70])
    raw = np.array([0.0, 0.1, 0.4, 80.0, 80.4, 80.5, 80.6])
    ref = np.array([0.0, 0.4, 0.6, 1.0, 1.1, 1.3, 2.0])
    bp, cm = map_panel.calibrate(pos, raw, pos, ref)
    np.testing.assert_array_equal(bp, pos)
    np.testing.assert_allclose(cm[[0, 3, 6]], ref[[0, 3, 6]])
    assert cm[3] - cm[2] == pytest.approx(0.4)
    assert cm[1] == pytest.approx(0.15)
    assert min(np.diff(cm)) >= 0
    with pytest.raises(ValueError, match="unordered"):
        map_panel.calibrate(pos[::-1], raw, pos, ref)


@pytest.mark.parametrize(
    "body",
    [
        "IID POP\na EUR\na AFR",
        "IID EUR AFR\na -1 2",
        "IID EUR AFR\na 0 0",
        "IID EUR AFR\na nan 1",
        "IID ancestry\na unknown",
    ],
)
def test_invalid_map_labels_fail_closed(tmp_path, body):
    path = tmp_path / "bad"
    path.write_text(body + "\n")
    with pytest.raises(ValueError):
        ancestry_maps.AncestryMaps(path, tmp_path)


@pytest.mark.parametrize("flags", [[], ["--unphased-ibd"], ["--hbd"], ["--hbd", "--unphased-ibd"]])
def test_transition_changes_but_reference_scale_is_fixed(tmp_path, flags):
    import h5py

    ped = tmp_path / "ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\nf a d u\nf b d u\ng c v w\ng e v w\n")
    label = tmp_path / "label"
    label.write_text("IID ancestry\na A\nb A\nc B\ne B\nd B\n")
    where = tmp_path / "manifest"
    where.write_text("ancestry map\nA low@\nB high@\n")
    for path, cm in (("low1", 0.001), ("high1", 50.0), ("common", 2.0)):
        (tmp_path / path).write_text(f"pposition gposition\n100 0\n120 {cm}\n")
    vcf = tmp_path / "input.vcf"
    with vcf.open("w") as f:
        f.write(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\te\td\n"
        )
        for j in range(21):
            calls = ["0|0", "0|0" if j < 7 else "1|1", "1|1", "0|0" if j < 15 else "1|1", "1|0"]
            print(1, 100 + j, "s" + str(j), "A", "C", ".", "PASS", ".", "GT", *calls, sep="\t", file=f)
    common = [
        "--vcf",
        str(vcf),
        "--pedigree",
        str(ped),
        "--threads",
        "1",
        "--p_error",
        ".001",
        "--map",
        str(tmp_path / "common"),
        "--no-quality-filter",
        "--min_maf",
        "0",
        "--posterior",
        *flags,
    ]
    results = []
    for name, extra in (
        ("plain", []),
        ("mapped", ["--ancestry", str(label), "--ancestry-maps", str(where)]),
    ):
        command.main(command.parser.parse_args([*common, *extra, "--out", str(tmp_path / (name + "@"))]))
        with h5py.File(tmp_path / (name + "1.ibd.posterior.hdf5")) as h:
            results.append((h["genetic_map_cm"][:], h["probabilities"][:]))
    np.testing.assert_array_equal(results[0][0], results[1][0])
    assert np.max(np.abs(results[0][1] - results[1][1])) > 1.0e-5
