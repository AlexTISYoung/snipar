"""Route physical transmissions to imputation and ancestral sharing to GRDR."""
import csv
import gzip
import sqlite3
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from snipar import rdr, rdr_sibling_hbd, ibd_semantics as q
from snipar.imputation.ibd_posterior import SiblingIBDPosteriors
from snipar.rdr_reml_grm import build, load
from snipar.scripts import family


def make_family(folder, typed, mode):
    # The father has A, B and the mother C, D. The children inherit AC
    # and BD throughout. In the middle A and D share an older ancestor.
    n = 901
    rng = np.random.default_rng(12640)
    a, b, c, d = rng.integers(0, 2, (4, n))
    d[300:601] = a[300:601]
    calls = np.stack((np.stack((a, c), axis=1), np.stack((b, d), axis=1), np.stack((a, b), axis=1)))
    names = ["a", "b", "dad"] if typed else ["a", "b"]
    vcf = folder / "calls.vcf"
    ped = folder / "ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\nf a dad mom\nf b dad mom\n")
    ref = folder / "ibd.panel"
    pos = 21000000 + 3500*np.arange(n)
    with vcf.open("w") as out, ref.open("w") as panel:
        out.write("##fileformat=VCFv4.2\n##contig=<ID=22>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        panel.write("CHR BP A1 A2 AF WEIGHT\n")
        for j, bp in enumerate(pos):
            print(22, bp, f"s{j}", "A", "C", ".", "PASS", ".", "GT",
                  *(f"{x}|{y}" for x, y in calls[:len(names), j]), sep="\t", file=out)
            print(22, bp, "C", "A", .5, 1., file=panel)
    cm = folder / "grid"
    cm.write_text(f"pposition gposition\n{pos[0]} 0\n{pos[-1]} 9\n")
    family.main(family.parser.parse_args([
        "--vcf", str(vcf), "--pedigree", str(ped), "--map", str(cm), "--threads", "1",
        "--ibd-reference", str(ref), "--ibd", "--impute", mode, "--chunks", "3",
        "--min_maf", "0", "--no-quality-filter", "--p_error", ".001", "--out", str(folder / "run@"),
    ]))
    # VCF A is the reference allele counted in the output.
    return 2 - (c+d if typed else (a+b+c+d)*.5)



def grdr(folder, path, typed):
    def put(name, text):
        file = folder / name
        file.write_text(text.replace(" ", "\t"))
        return file

    mask = put("mask", "chrom start_cm end_cm\n22 3.5 5.5\n")
    states = folder / "summary"
    rdr_sibling_hbd.summarize(path, mask, states)
    args = SimpleNamespace(
        pedigree=put("families", "family_id child_id mother_id father_id block_id\n"
                     "f a mom dad f\nf b mom dad f\n"),
        genotyped=put("gen", "id\na\nb\n" + ("dad\n" if typed else "")),
        segments=put("seg", "id1 hap1 id2 hap2 chrom start_cm end_cm\n"),
        mask=mask, hbd=put("hbd", "id chrom start_cm end_cm\n") if typed else None, origins=None, origin_policy="partial",
        sibling_states=states, out=folder / "design", tmpdir=folder,
    )
    meta = rdr.build_design(args)
    assert meta["sibling_relatedness"] == q.ANCESTRAL
    with sqlite3.connect(args.out) as conn:
        r, d, two = conn.execute("SELECT r, r_self, ibd2 FROM sib_pairs").fetchone()
        assert two is None  # A physical state does not specify the dominance kernel.
        np.testing.assert_allclose([r, d], .5, atol=.001)
    out = folder / "grm"
    build(args.genotyped, args.segments, mask, args.hbd, out, sibling_design=args.out, offspring_only=True)
    matrix, ids = load(out)
    assert list(ids) == ["a", "b"]
    np.testing.assert_allclose(matrix.toarray(), [[1., .5], [.5, 1.]], atol=.001)


@pytest.mark.parametrize("typed,mode", [(True, "--auto-hbd"), (True, "--hbd"), (False, "--hbd")])
def test_cross_parent_match(tmp_path, typed, mode):
    truth = make_family(tmp_path, typed, mode)
    path = tmp_path / "run22.ibd.posterior.hdf5"
    with h5py.File(path) as h, h5py.File(tmp_path / "run22.hdf5") as f:
        center = slice(350, 550)
        for key, quantity in (("probabilities", q.TRANSMISSIONS), ("hbd/sharing", q.ANCESTRAL),
                              ("hbd/parental", q.PARENTAL)):
            assert h[key].attrs["quantity"] == quantity
        t = h["probabilities"][0]
        x = h["hbd/sharing"][0]
        assert np.max(x[center, :2]) < .001
        np.testing.assert_allclose(x[center, 2], .5, atol=.001)
        post = f["num_expected_observed_parental_alleles"][0, center]
        assert np.all(f["hbd_num_sibships"][center] == 1)
        if typed:
            # The typed father resolves the additional match. The two
            # siblings together reveal all four physical parental homologs.
            assert t[center, 0].min() > .999
            np.testing.assert_allclose(post, 4., atol=.001)
            np.testing.assert_equal(f["num_observed_parental_alleles"][0, center], 4.)
            np.testing.assert_allclose(f["imputed_par_gts"][0, center], truth[center], atol=.01)
            np.testing.assert_array_equal(f["robust_imputed_par_gts"][0, center], truth[center])
        else:
            # With no typed parent there is genuine uncertainty about T.
            # The number represented is 4 - T, even if R is well identified.
            count = 4 - t[center, 1] - 2*t[center, 2]
            np.testing.assert_allclose(post, count, atol=.002)
            assert np.min(post - (4 - 2*x[center, 2])) > .01
    if typed:
        with gzip.open(tmp_path / "run22.ibd.segments.gz", "rt") as f:
            states = list(csv.DictReader(f, delimiter="\t"))
            assert {int(row["IBDType"]) for row in states} == {0}
    summary = tmp_path / "rungenome.ibd.relatedness.tsv.gz"
    with gzip.open(summary, "rt") as f:
        rec = next(csv.DictReader(f, delimiter="\t"))
        for unit in ("cM", "Mb"):
            assert float(rec["R_" + unit]) > float(rec["PropIBD_" + unit]) + .01
    with pytest.raises(ValueError, match="mask-matched"):
        rdr_sibling_hbd.is_summary(summary)
    grdr(tmp_path, path, typed)


def test_wrong_quantity_cannot_be_used_for_imputation_or_grdr(tmp_path):
    make_family(tmp_path, True, "--hbd")
    path = tmp_path / "run22.ibd.posterior.hdf5"
    with h5py.File(path, "a") as h:
        h["probabilities"].attrs["quantity"] = q.ANCESTRAL
        h["hbd/sharing"].attrs["quantity"] = q.TRANSMISSIONS
    with pytest.raises(ValueError, match=q.TRANSMISSIONS):
        with SiblingIBDPosteriors(path, {"IID": [("a", "b")]}):
            pass
    with pytest.raises(ValueError, match=q.ANCESTRAL):
        grdr(tmp_path, path, True)
