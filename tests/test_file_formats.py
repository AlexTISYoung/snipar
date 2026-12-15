"""Round trips through public readers used by different commands."""
import gzip

import numpy as np
import pytest

from snipar import family_ld, pgs, rdr_inputs, sumstats, tables, vcf
from snipar.read.bed import bed_blocks
from snipar.read.bgen import phased_bgen
from snipar.read.phenotype import read_phenotype, read_covariates
from snipar.scripts import correlate


def make_vcf(path, samples, body):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        out.write("\t".join(samples) + "\n")
        out.write(body)


def test_vcf_bed_same_calls_and_marker_ids(tmp_path):
    path = tmp_path / "test.vcf.gz"
    make_vcf(
        path,
        ["0002", "0001", "0003", "0004"],
        "chr1\t8\t.\tA\tC\t.\tPASS\t.\tGT:DP\t0|1:2\t.:0\t1/1:9\t0/.:2\n"
        "1\t9\tx\tC\tG\t.\tbad\t.\tGT\t0|0\t0|0\t1|1\t1|1\n"
        "1\t10\ty\tT\tG\t.\t.\t.\tGT\t1/0\t1|0\t0|0\t.\n",
    )
    ids, stream = vcf.vcf_blocks([path], 8)
    (direct,) = stream
    result = vcf.convert_vcf(path, tmp_path / "out", min_quality={}, snp_pass_or_dot=True)
    bed_ids, blocks = bed_blocks(result.bed, 8, [1])
    (stored,) = blocks
    assert ids == bed_ids == ["0002", "0001", "0003", "0004"]
    assert tuple(direct.variant_ids) == tuple(stored.variant_ids) == ("1:8:A:C", "y")
    np.testing.assert_array_equal(direct.dosage, [[1, -1, 2, -1], [1, 1, 0, -1]])
    # BED counts the first allele, the converted file places REF first.
    np.testing.assert_array_equal(stored.dosage, np.where(direct.dosage < 0, np.nan, 2 - direct.dosage))
    np.testing.assert_array_equal(direct.haplotypes[1], [[-1, -1], [1, 0], [0, 0], [-1, -1]])


def test_vcf_bgen_same_copy_order_across_reordered_chromosomes(tmp_path):
    paths = [tmp_path / f"g{i}.vcf" for i in [1, 2]]
    make_vcf(paths[0], ["001", "002"], "1\t8\ta\tA\tC\t.\tPASS\t.\tGT:DP\t0|1:3\t1|0:9\n")
    make_vcf(paths[1], ["002", "001"], "2\t9\tb\tT\tC\t.\tPASS\t.\tGT:DP\t1|1:3\t0|0:9\n")
    ids, stream = vcf.vcf_blocks(paths, 1)
    result = vcf.convert_vcf(str(tmp_path / "g@.vcf"), tmp_path / "out", chromosomes=[1, 2], output="phased")
    bgen_ids, blocks = phased_bgen([result.bgen], 1, chromosomes=[1, 2])
    assert list(ids) == list(bgen_ids) == ["001", "002"]
    for direct, stored in zip(stream, blocks, strict=True):
        assert tuple(direct.variant_ids) == tuple(stored.variant_ids)
        np.testing.assert_array_equal(direct.haplotypes, stored.haplotypes)
        np.testing.assert_array_equal(direct.dosage, stored.dosage)


@pytest.mark.parametrize(
    "samples,reason",
    [("0|1:3", "sample count"), ("0|1:3\t0|2:1", "diploid"), ("0|1:3\t.:0\t0|0:1", "sample count")],
)
def test_vcf_rejects_invalid_records_in_both_paths(tmp_path, samples, reason):
    path = tmp_path / "test.vcf"
    make_vcf(path, ["a", "b"], f"1\t3\tx\tG\tA\t.\tPASS\t.\tGT:DP\t{samples}\n")
    with pytest.raises(ValueError, match=reason):
        list(vcf.vcf_blocks([path], 2)[1])
    with pytest.raises(ValueError, match=reason):
        vcf.convert_vcf(path, tmp_path / "converted")


def test_pedigree_and_trait_interchange(tmp_path):
    pedigree = tmp_path / "ped.gz"
    family = [["01", "002", "004", "003"]]
    tables.write_pedigree(pedigree, tables.PEDIGREE_COLUMNS, family)
    np.testing.assert_array_equal(tables.read_pedigree(pedigree), family)
    (row,) = rdr_inputs.pedigree_rows(pedigree)
    assert row["mother_id"] == "003" and row["father_id"] == "004"
    named = tmp_path / "pedigree.tsv"
    row["block_id"] = "07"
    tables.write_table(named, [row], fields=tables.PED_FIELDS)
    np.testing.assert_array_equal(tables.read_pedigree(named), family)
    assert list(rdr_inputs.pedigree_rows(named)) == [row]
    tables.write_pedigree(pedigree, [*tables.PEDIGREE_COLUMNS, "block_id"], [[*family[0], "07"]])
    assert list(rdr_inputs.pedigree_rows(pedigree)) == [row]
    pheno = tmp_path / "phenotype.tsv.gz"
    with gzip.open(pheno, "wt") as out:
        out.write("FID\tIID\theight\tage\n01\t002\t\t21\n01\t003\t1.2\t40\n")
    np.testing.assert_array_equal(read_phenotype(pheno, column="height").ids, ["003"])
    with rdr_inputs.phenotype_table(pheno, []) as table:
        assert list(table) == [["id", "height", "age"], ["002", "", "21"], ["003", "1.2", "40"]]
    keep = tmp_path / "keep"
    keep.write_text("FID IID\n01 003\n")
    assert list(tables.participant_ids(keep)) == ["003"]
    pcs = tmp_path / "pc"
    pcs.write_text("IID PC1\n003 0.3\n002 0.5\n")
    pc_ids, values = tables.read_pcs(pcs)
    covar = read_covariates(pcs)
    np.testing.assert_array_equal(pc_ids.astype(str), covar.ids)
    # The regression normalizes covariates after reading the raw PC panel.
    np.testing.assert_allclose(values - values.mean(axis=0), covar.gts)


def test_gwas_outputs_feed_direct_model_correlation_and_weights(tmp_path):
    # Two columns in a family GWAS with the combined parental term.
    common = dict(
        chrom=np.array(["1", "1"]),
        snp_ids=np.array(["001", "002"]),
        pos=np.array([8, 12]),
        alleles=np.array([["A", "C"], ["T", "G"]]),
        parsum=True,
        sib=False,
        sib_diff=False,
        alpha=np.array([[0.1, 0.2], [-0.3, 0.5]]),
        alpha_cov=np.repeat((np.eye(2) * 0.01)[None, :, :], 2, axis=0),
        sigmas=[1.0],
        freqs=np.array([0.25, 0.4]),
    )
    text = str(tmp_path / "out.sumstats.gz")
    hdf = str(tmp_path / "out.hdf5")
    sumstats.write_txt_output(outfile=text, **common)
    sumstats.write_output(outfile=hdf, alpha_ses=np.full((2, 2), 0.1), **common)
    direct = family_ld.read_sumstats(text)
    as_binary = family_ld.read_sumstats(hdf)
    assert list(direct.snp) == list(as_binary.snp) == ["001", "002"]
    np.testing.assert_allclose(direct.beta, as_binary.beta)
    np.testing.assert_allclose(direct.se, as_binary.se)
    multi, mode = correlate.read_sumstats([(text, 1)])
    assert mode == "average"
    np.testing.assert_allclose(multi["direct_Beta"], direct.beta)
    weights = pgs.read_weights(text, beta_col="direct_Beta")
    np.testing.assert_allclose(weights.weights, direct.beta)
    assert set(weights.snp_dict) == {"001", "002"}


def test_ld_score_round_trip_and_old_header(tmp_path):
    ld = tmp_path / "ld.gz"
    sumstats.write_ldscores(ld, 1, ["001", "002"], [8, 10], [1.234, np.nan])
    with gzip.open(ld, "rt") as f:
        assert f.readline() == "CHR\tSNP\tBP\tL2\n"
    old = tmp_path / "old.ldscore"
    old.write_text("chr rsid bp ldscore\n1 003 12 2.5\n")
    series = correlate.read_ldscores([(ld, 1), (old, 1)])
    assert list(series.index) == ["001", "002", "003"]
    np.testing.assert_allclose(series, [1.234, np.nan, 2.5])


def test_legacy_simulation_imputation_retains_first_child(tmp_path):
    import h5py
    from snipar.read import build_ped_from_par_gts

    path = tmp_path / "old.hdf5"
    with h5py.File(path, "w") as h:
        h["families"] = np.array(["01"], dtype="S")
        h["pedigree"] = np.array(
            [["01", child, "03", "04", "False", "False"] for child in ("001", "002")], dtype="S"
        )
    children, _ = build_ped_from_par_gts(path)
    np.testing.assert_array_equal(children[:, 1], ["001", "002"])
