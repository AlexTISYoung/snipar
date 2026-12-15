"""Paternal and maternal transitions, parental origin and common reporting lengths."""
import gzip
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from snipar import map_panel, sex_maps, ibd_prephase
from snipar.ibd_phased import infer_phased_pair_ibd
from snipar.map import GeneticMap, read_map_anchors
from snipar.scripts import ibd


def write(path, heights):
    path.write_text("pposition gposition\n" +
                    "".join(f"{100+10*j} {cm}\n" for j, cm in enumerate(heights)))
    return path


def test_bundled_coordinates_and_export(tmp_path, capsys):
    from snipar import ibd as analysis
    for i in range(1, 23):
        paternal, maternal = sex_maps.bundled(i)
        np.testing.assert_array_equal(paternal[0], maternal[0])
        for bp, cm in (paternal, maternal):
            assert np.all(np.diff(bp) > 0) and np.all(np.diff(cm) >= 0)
            assert cm[0] == 0. and cm[-1] > 0.
        assert not np.array_equal(paternal[1], maternal[1])
    np.testing.assert_allclose([paternal[1][-1], maternal[1][-1]], [70.697157, 86.140045])
    pos = np.array([18_202_376, 19_456_778, 20_222_888, 36_000_000])
    args = SimpleNamespace()
    default = sex_maps.resolve("chr22", sex_maps.from_args(args))
    assert "GRCh38" in capsys.readouterr().err
    for sex in ("average", *sex_maps.ROLES):
        path = tmp_path / f"{sex}22"
        map_panel.main(["export", "--chrom", "22", "--format", "snipar",
                        "--sex", sex, "--out", str(path)])
        assert path.exists()
        plink = path.with_suffix(".map")
        map_panel.export_reference("chr22", plink, sex=sex)
        for line in plink.read_text().splitlines():
            chrom, marker, _, bp = line.split()
            assert chrom == "chr22" and bp.isdigit() and marker == f"chr22:{bp}"
        if sex != "average":
            setattr(args, sex + "_map", tmp_path / (sex + "@"))
    explicit = sex_maps.resolve("chr22", sex_maps.from_args(args))
    np.testing.assert_allclose(sex_maps.coordinates(pos, default), sex_maps.coordinates(pos, explicit))
    source = SimpleNamespace(bed=False)
    expected = analysis._ibd_map(source, 22, pos, None)
    for name in ("average22", "average@.map"):
        np.testing.assert_allclose(analysis._ibd_map(source, 22, pos, tmp_path / name),
                                   expected, rtol=1.e-13)
    assert "GRCh38" in capsys.readouterr().err
    with pytest.raises(ValueError, match="GRCh37"):
        analysis._ibd_map(source, 22, pos, None, genome_build="GRCh37")


def test_common_map_formats_and_chromosome_selection(tmp_path):
    plink = tmp_path / "genome.map.gz"
    with gzip.open(plink, "wt") as stream:
        stream.write("2 a 6 200\nchr01 b 0 100\n2 c 4 100\n1 d 2 200\nchr1 e 2 300\n")
    named = tmp_path / "chr1.map"
    named.write_text("gposition marker pposition\n0 b 100\n2 d 200\n2 e 300\n")
    pos = np.array([50, 100, 150, 250, 350])
    curve = GeneticMap(plink, genome_build="GRCh37")
    expected = [-1, 0, 1, 2, 2]
    np.testing.assert_allclose(curve("chr1", pos), expected)
    np.testing.assert_allclose(GeneticMap(tmp_path / "chr@.map")("01", pos), expected)
    np.testing.assert_allclose(curve(2, pos), [3, 4, 5, 7, 9])
    with pytest.raises(ValueError, match="chromosome 3"):
        curve(3, pos)
    with pytest.raises(ValueError, match="multi-chromosome"):
        read_map_anchors(plink)


@pytest.mark.parametrize("rows, error", [
    ("1 a 1 100\n1 b 2 100\n", "strictly increasing"),
    ("1 a 2 100\n1 b 1 200\n", "monotonic"),
    ("1 a nan 100\n", "non-finite"),
    ("1 a 0\n", "PLINK"),
])
def test_invalid_plink_map_does_not_fall_back_to_bundled_map(tmp_path, rows, error):
    filename = tmp_path / "invalid.map"
    filename.write_text(rows)
    with pytest.raises(ValueError, match=error):
        GeneticMap(filename)(1, np.array([100, 200]))


def test_custom_map_validation_and_build_guard(tmp_path, capsys):
    dad = write(tmp_path / "p1", [0, 2, 4])
    mom = write(tmp_path / "m1", [0, 4, 10])
    args = SimpleNamespace(paternal_map=tmp_path / "p@", maternal_map=mom)
    maps = sex_maps.resolve("chr1", sex_maps.from_args(args), "GRCh37")
    positions = np.arange(100, 121, 5)
    grid = sex_maps.coordinates(positions, maps)
    np.testing.assert_allclose(grid[0], [0, 1, 2, 3, 4])
    np.testing.assert_allclose(grid[1], [0, 2, 4, 7, 10])
    np.testing.assert_equal(sex_maps.coordinates(positions[[1, 3]], maps), grid[:, [1, 3]])
    with pytest.raises(ValueError, match="together"):
        sex_maps.from_args(SimpleNamespace(paternal_map=dad))
    with pytest.raises(ValueError, match="custom"):
        sex_maps.from_args(SimpleNamespace(paternal_map=dad, maternal_map=mom, sex_averaged=True))
    assert sex_maps.resolve(1, None, "GRCh37") is None
    assert "outside GRCh38" in capsys.readouterr().err
    assert sex_maps.resolve(1, sex_maps.from_args(SimpleNamespace(sex_averaged=True))) is None
    assert sex_maps.coordinates(positions, None) is None


@pytest.mark.parametrize("guided", [False, True])
def test_hidden_parent_symmetry_and_equal_map_limit(guided):
    rng = np.random.default_rng(6017752)
    n = 37
    h = rng.integers(2, size=(2, n, 2))
    cm = rng.uniform(.001, 6., size=(2, n)).cumsum(axis=1)
    o = rng.integers(2, size=(2, n)) if guided else None
    copy = rng.integers(2, size=(2, n)) if guided else None
    f = np.linspace(.2,.7,n)
    def solve(x, origin, p, m):
        return infer_phased_pair_ibd(h, f, x, .001, .01, parent_origin=origin, parent_haplotype=p,
                                     other_parent_haplotype=m)[1]
    actual = solve(cm, o, copy, None)
    reverse = solve(cm[::-1], 1-o if guided else None, None, copy)
    np.testing.assert_allclose(actual, reverse, atol=1e-6)
    np.testing.assert_allclose(solve([cm[0], cm[0]], o, copy, None), solve(cm[0], o, copy, None), atol=0)
    if guided:
        assert np.max(abs(actual - solve(cm[::-1], o, copy, None))) > 1e-6
    with pytest.raises(ValueError, match="nondecreasing"):
        solve([cm[0], cm[1, ::-1]], o, copy, None)


@pytest.mark.parametrize("flags", [[], ["--hbd"], ["--auto-hbd"]])
def test_phased_parental_roles_in_chromosome_run(tmp_path, monkeypatch, flags):
    ped = tmp_path / "ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\nf a d m\nf b d m\ng c absent w\ng e absent w\n")
    vcf = tmp_path / "input.vcf"
    with vcf.open("w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\te\td\tm\tw\n")
        for j in range(21):
            # The father is heterozygous in the first family, the mother
            # in the second. Alternate parental homozygotes orient the child.
            mat = str(j % 2)
            calls = ["0|" + mat, ("0|" if j < 7 else "1|") + mat, "1|0",
                     "1|0" if j < 15 else "1|1", "0|1", mat + "|" + mat, "0|1"]
            print(1, 100+j, "s"+str(j), "A", "C", ".", "PASS", ".", "GT", *calls, sep="\t", file=f)
    p = write(tmp_path / "p1", [0, .01, .02])
    m = write(tmp_path / "m1", [0, 10, 20])
    common = write(tmp_path / "common", [0, 1, 2])
    seen = []
    native = ibd_prephase.call_parental_origin

    def record(h, pairs, r, **opts):
        seen.append((len(pairs), r[1:].copy()))
        return native(h, pairs, r, **opts)
    monkeypatch.setattr(ibd_prephase, "call_parental_origin", record)
    summaries=[]
    for i,(dad, mom) in enumerate(((p,m),(m,p))):
        seen.clear()
        args = ["--vcf",str(vcf),"--pedigree",str(ped),"--threads","1","--p_error",".001",
                "--map",str(common),"--no-quality-filter","--min_maf","0","--posterior",
                "--paternal-map",str(dad),"--maternal-map",str(mom),"--out",str(tmp_path/f"run{i}@")]
        ibd.main(ibd.parser.parse_args(args+flags))
        assert sorted(k for k, _ in seen)==[2,4]
        for count,r in seen:
            # Only two transmissions are from a father. Both families have a typed mother.
            d = .001 if (count == 2) == (i == 0) else 1.
            np.testing.assert_allclose(r, -.5*np.expm1(-d/50.))
        with h5py.File(tmp_path/f"run{i}1.ibd.posterior.hdf5") as archive:
            np.testing.assert_allclose(archive["genetic_map_cm"][:],np.arange(21)*.1)
            summaries.append(archive["probabilities"][:])
    assert np.max(abs(summaries[1]-summaries[0])) > 1e-6


def test_older_identity_renewal_uses_an_independent_grid():
    from snipar.ibd_hbd import infer_hbd_family
    rng = np.random.default_rng(134)
    x = rng.integers(2, size=(2, 18, 2))
    g = np.arange(18.)
    args = (x, np.array([[0,1]]), np.full(18,.3), [g*.5, g*1.5])
    y = infer_hbd_family(*args)
    z = infer_hbd_family(*args, renewal_map=g)
    np.testing.assert_array_equal(y.relatedness, z.relatedness)
    out = infer_hbd_family(*args, renewal_map=g*.02)
    assert np.max(abs(out.relatedness-z.relatedness)) > 1.e-5
    with pytest.raises(ValueError, match="renewal"):
        infer_hbd_family(*args, renewal_map=g[::-1])
