"""Run the tutorial and simulation exercise against the installed SNIPar commands."""
import json
import re
import shutil
import subprocess
import textwrap
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import pandas as pd
from snipar.read import read_imputed_matrix


DOCS = Path(__file__).resolve().parents[1] / "docs"


def commands(source):
    """Read runnable shell and Python examples in their order on the page."""
    examples = []
    pattern = (r"^    ``([^\n]+?)``$|"
               r"^\.\. code-block:: (sh|bash|python)\n\n((?:[ \t]+[^\n]*\n|\n)+)")
    for match in re.finditer(pattern, source, re.MULTILINE):
        inline, language, block = match.groups()
        if inline is not None:
            # The simulation exercise also quotes output lines starting with a count.
            if not inline[0].isdigit():
                examples.append(inline)
        else:
            code = textwrap.dedent(block).strip()
            if language == "python":
                code = "python - <<'PYTHON_EXAMPLE'\n" + code + "\nPYTHON_EXAMPLE"
            examples.append(code)
    return examples


def run(lines, directory):
    # Keep cd, shell variables and process substitution exactly as a bash user enters them.
    script = "set -euxo pipefail\n" + "\n".join(lines)
    subprocess.run(["bash", "-c", script], cwd=directory, check=True)


def table(path, **kwargs):
    return pd.read_csv(path, sep=r"\s+", **kwargs)


def check_gwas(directory, names, n_snps=1000):
    for name in names:
        summary = table(directory / f"{name}.sumstats.gz")
        assert len(summary) == n_snps and summary.SNP.is_unique, name
        assert np.isfinite(summary.direct_Beta).all() and summary.direct_SE.gt(0).all(), name
        with h5py.File(directory / f"{name}.sumstats.hdf5") as h5:
            assert np.isfinite(h5["estimate"][:]).all(), name
            variances = np.diagonal(h5["estimate_covariance"][:], axis1=1, axis2=2)
            ses = h5["estimate_ses"][:]
            # SEs and covariances are rounded separately when written to HDF5.
            epsilon = max(np.finfo(variances.dtype).eps, np.finfo(ses.dtype).eps)
            np.testing.assert_allclose(variances, ses ** 2, rtol=4 * epsilon)


def compare_gwas_relationships(directory, pedigree_prefix, king_prefix):
    columns = ["direct_Beta", "direct_SE"]
    pedigree = table(directory / f"{pedigree_prefix}.sumstats.gz", index_col="SNP")
    king = table(directory / f"{king_prefix}.sumstats.gz", index_col="SNP")
    assert pedigree.index.is_unique and king.index.is_unique
    assert set(pedigree.index) == set(king.index)
    np.testing.assert_allclose(king.loc[pedigree.index, columns], pedigree[columns], rtol=2e-5, atol=1e-7)


def check_robust_pgs(directory, prefix, counts):
    effects = table(directory / f"{prefix}.effects.txt", index_col="statistic")
    designs = table(directory / f"{prefix}.robust.designs.txt", index_col="design")
    assert designs.n.to_dict() == counts
    fitted = designs.loc[designs.n > 0]
    assert fitted.status.eq("ok").all() and designs.loc[designs.n == 0, "meta_weight"].isna().all()
    covariance = table(directory / f"{prefix}.robust.vcov.txt", index_col="design")
    assert covariance.index.tolist() == covariance.columns.tolist() == fitted.index.tolist()
    terms = {"siblings": "proband", "trio": "proband", "paternal_duo": "paternal_haplotype",
             "maternal_duo": "maternal_haplotype"}
    individual = effects.loc[[f"robust.{name}.{terms[name]}" for name in fitted.index]]
    np.testing.assert_allclose(np.diag(covariance), individual.SE ** 2)
    weights = fitted.meta_weight.to_numpy()
    np.testing.assert_allclose(weights.sum(), 1)
    np.testing.assert_allclose(effects.loc["robust.direct"], [weights @ individual.est,
                                                             np.sqrt(weights @ covariance @ weights)])
    for parent in ("paternal", "maternal"):
        ntc = effects.loc[f"robust.{parent}_ntc"]
        if counts["trio"]:
            np.testing.assert_allclose(ntc, effects.loc[f"robust.trio.{parent}"])
        else:
            assert ntc.isna().all()
    return effects


def check_pgs(directory, prefix):
    effects = table(directory / f"{prefix}.effects.txt", index_col="statistic")
    assert list(effects.columns) == ["est", "SE"] and effects.index.is_unique, prefix
    assert np.isfinite(effects).all().all() and effects.SE.gt(0).all(), prefix
    for model in (1, 2):
        cov = table(directory / f"{prefix}.{model}.vcov.txt", index_col=0)
        np.testing.assert_allclose(np.diag(cov), effects.loc[[f"{model}.{t}" for t in cov.index], "SE"] ** 2)
    cross = table(directory / f"{prefix}.1_2.cross_vcov.txt", index_col=0)
    paired = np.diag(effects.loc[["1.proband", "2.proband"], "SE"] ** 2)
    paired[0, 1] = paired[1, 0] = cross.loc["proband", "proband"]
    pop, direct = effects.loc[["1.proband", "2.proband"], "est"]
    gradient = np.array([-direct / pop**2, 1 / pop])
    np.testing.assert_allclose(effects.loc["direct_population_ratio"],
                               [direct / pop, np.sqrt(gradient @ paired @ gradient)])
    return effects


def check_binary(directory, prefix, expected_counts):
    info = table(directory / f"{prefix}.model_info.tsv")
    assert len(info) == 2 and info.convergence.eq("OK").all() and info.ratio_status.eq("ok").all()
    assert (info[["n", "cases", "controls", "n_families"]].values == expected_counts).all()
    np.testing.assert_allclose(info.random_intercept_variance, info.random_intercept_sd ** 2)
    assert info.loc[~info.boundary, "random_intercept_variance_se"].gt(0).all()
    assert info.loc[info.boundary, "random_intercept_variance_se"].isna().all()


def tutorial(root):
    example = root / "example_data"
    lines = commands((DOCS / "tutorial.rst").read_text())
    steps = []
    for line in lines:
        steps.append(line)
        if line.startswith("pgs.py direct --bed "):
            steps.append("cp direct.effects.txt ../from_genotypes.effects.txt")
    run(steps, root)
    assert len(table(example / "chr_1.l2.ldscore.gz")) == 1000
    assert len(table(example / "chr_genome.ibd.relatedness.tsv.gz")) == 2014
    for prefix, n_markers in (("chr_1", 1000), ("chr_1_vcf", 1000),
                              ("bgen_1", 1000), ("subset_1", 100)):
        assert (example / f"{prefix}.ibd.segments.gz").stat().st_size > 0
        with h5py.File(example / f"{prefix}.ibd.posterior.hdf5") as h5:
            probabilities = h5["probabilities"]
            assert probabilities.shape == (2014, n_markers, 3)
            np.testing.assert_allclose(probabilities[0].sum(axis=1), 1, atol=1e-6)
    for prefix in ("chr_1", "chr_1_vcf"):
        with h5py.File(example / f"{prefix}.hdf5") as h5:
            gts = read_imputed_matrix(h5["imputed_par_gts"])
            assert gts.shape == (2000, 1000) and np.isfinite(gts).all()
    with h5py.File(example / "chr_1_vcf.hdf5") as original, h5py.File(example / "reused_1.hdf5") as reused:
        for key in ("imputed_par_gts", "robust_imputed_par_gts", "num_observed_parental_alleles"):
            np.testing.assert_array_equal(read_imputed_matrix(original[key]), read_imputed_matrix(reused[key]))
    check_gwas(example, ["chr_1_young", "chr_1_bgen_young", "chr_1_vcf_young", "chr_1_unified",
                         "chr_1_robust", "sibs_chr_1", "trios_sibs_chr_1", "trios_sibs_singletons_chr_1"])
    compare_gwas_relationships(example, "trios_sibs_chr_1", "king_trios_1")
    unphased = {"siblings": 3036, "trio": 1496}
    phased = {"siblings": 2000, "trio": 1496, "paternal_duo": 780, "maternal_duo": 738}
    bed = check_robust_pgs(example, "observed_bed", unphased)
    king = check_robust_pgs(example, "observed_king", unphased)
    np.testing.assert_allclose(king.loc[bed.index], bed, rtol=1e-5, atol=1e-7)
    vcf = check_robust_pgs(example, "observed_phased", phased)
    refit = check_robust_pgs(example, "observed_refit", phased)
    np.testing.assert_allclose(refit.loc[vcf.index], vcf, rtol=1e-5, atol=1e-7)
    np.testing.assert_allclose(bed.loc["robust.direct"], [1.007, .030], atol=.0005)
    np.testing.assert_allclose(vcf.loc["robust.direct"], [1.012, .032], atol=.0005)
    check_pgs(example, "observed_paired")
    check_pgs(example, "direct_vcf")
    est = table(example / "effect_corrs.txt", index_col=0)
    diagnostics = json.loads((example / "effect_diagnostics.json").read_text())
    assert diagnostics["converged"] and diagnostics["n_snps"] == 1000
    assert table(example / "effect_delete.txt").block.nunique() == diagnostics["n_blocks"] == 200
    assert est.shape == (17, 2) and np.isfinite(est).all().all()
    reference = {"r_direct_population": .895, "r_direct_avg_NTC": .471, "sqrt_var_ratio_population_direct": 1.523}
    for label, value in reference.items():
        assert abs(est.loc[label, "est"] - value) < est.loc[label, "SE"], label
    effects = check_pgs(example, "direct")
    from_genotypes = table(root / "from_genotypes.effects.txt", index_col="statistic")
    np.testing.assert_allclose(effects, from_genotypes, rtol=1e-5, atol=1e-5)
    assert abs(effects.loc["2.proband", "est"] - 1) < .05
    binary = check_pgs(example, "direct_binary")
    check_binary(example, "direct_binary", [5014, 2494, 2520, 3000])
    np.testing.assert_allclose(binary.loc["direct_population_ratio"], [.777, .023], atol=.002)
    return len(lines)


def simulation(root):
    main, linked = (DOCS / "simulation.rst").read_text().split(".. _sibling_sharing_exercise:")
    lines = commands(main)
    # The exercise asks readers to repeat the observed-trio analysis in the control directory.
    selected = lines.index("cd sim_stabilizing")
    neutral = lines.index("cd ../sim_neutral")
    analysis = lines[selected + 1:neutral]
    run(lines[:neutral + 1] + analysis + lines[neutral + 1:], root)
    sim = root / "sim"
    phenotypes = table(sim / "phenotype.txt")
    assert len(phenotypes) == 6000 and phenotypes.FID.nunique() == 3000
    check_gwas(sim, [f"chr_1_{m}" for m in ("sibdiff", "trio", "imp", "robust", "phased", "unified", "no_singletons")])
    compare_gwas_relationships(sim, "chr_1_sibdiff", "chr_1_king_sibdiff")
    siblings = check_robust_pgs(sim, "siblings_only", {"siblings": 6000, "trio": 0})
    king = check_robust_pgs(sim, "siblings_king", {"siblings": 6000, "trio": 0})
    np.testing.assert_allclose(king.loc[siblings.index], siblings, rtol=1e-5, atol=1e-7, equal_nan=True)
    check_robust_pgs(sim, "mixed_observed", {"siblings": 4500, "trio": 1500})
    for prefix in ("direct", "direct_v1", "direct_v1_obs", "direct_v1_binary"):
        check_pgs(sim, prefix)
    check_binary(sim, "direct_v1_binary", [6000, 3000, 3000, 3000])
    for name, neutral in (("sim_stabilizing", False), ("sim_neutral", True)):
        folder = sim / name
        meta = json.loads((folder / "selection_metadata.json").read_text())
        assert meta.get("neutral_control", False) is neutral and meta["n_generations"] == 3
        assert meta["selection_variance"] == (None if neutral else 0.25)
        offspring = table(folder / "phenotype.txt")
        assert len(offspring) == 3000 and offspring.FID.nunique() == 1500
        pedigree = table(folder / "pedigree.txt").set_index("IID").loc[offspring.IID]
        combined_ids = set(table(folder / "chr_1_combined.fam", header=None)[1])
        for relatives in (offspring.IID, pedigree.FATHER_ID, pedigree.MOTHER_ID):
            assert set(relatives) <= combined_ids
        check_gwas(folder, ["trio_1"], n_snps=100)
        trio = table(folder / "trio_1.sumstats.gz")
        for parent in ("paternal", "maternal"):
            assert np.isfinite(trio[f"{parent}_Beta"]).all() and trio[f"{parent}_SE"].gt(0).all()
        diagnostics = json.loads((folder / "effects_diagnostics.json").read_text())
        assert diagnostics["input"]["mode"] == "parental" and diagnostics["input"]["ld_weight"] == "none"
        assert diagnostics["converged"] and diagnostics["n_blocks"] == 20
        assert 20 <= diagnostics["n_snps"] <= len(trio)
        estimates = table(folder / "effects_corrs.txt", index_col=0)
        ratio = estimates.loc["sqrt_var_ratio_population_direct"]
        assert ratio.SE > 0 and np.isfinite(ratio.SE)
        np.testing.assert_allclose(ratio.est, np.sqrt(estimates.loc["var_population", "est"] /
                                                      estimates.loc["var_direct", "est"]))
        assert "r_direct_avg_NTC" in estimates.index
        phases = {(row["generation"], row["phase"]): row for row in meta["history"]}
        for generation in range(3):
            before = phases[generation, "before_selection"]["n_individuals"]
            after = phases[generation, "after_selection"]["n_individuals"]
            if neutral:
                assert after == before
            else:
                assert 0 < after < before
    linked_dir = root / "sibling_sharing"
    linked_dir.mkdir()
    shutil.copyfile(DOCS / "examples/sibling_sharing.py", linked_dir / "sibling_sharing.py")
    linked_steps = commands(linked)
    run(linked_steps, linked_dir)
    scores = pd.read_csv(linked_dir / "sibling_scores.tsv", sep="\t", index_col="Fit")
    incompatible = scores["Impossible family-markers"].str.split("/", expand=True).astype(int)
    assert incompatible[1].eq(24 * 800).all()
    assert incompatible.loc[["dosage_1", "joint_1"], 0].eq(0).all()
    assert scores["Shared dosages"].gt(0).all() and np.isfinite(scores["Maternal RMSE"]).all()
    return len(lines) + len(analysis) + len(linked_steps)


if __name__ == "__main__":
    with TemporaryDirectory(prefix="snipar-examples-") as directory:
        root = Path(directory)
        total = tutorial(root) + simulation(root)
        print(f"Passed {total} documented examples and their output checks.")
