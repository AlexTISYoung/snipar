# snipar

<p align="center">
  <img src="https://raw.githubusercontent.com/AlexTISYoung/snipar/HEAD/docs/snipar_logo.png" width="350" alt="snipar logo">
</p>

![Python Versions](https://img.shields.io/badge/Python-3.11--3.14-blue?style=flat-square&labelColor=3776AB&color=FFD43B&logo=python&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg?style=flat-square)
![CI](https://github.com/alextisyoung/snipar/actions/workflows/build.yml/badge.svg)
[![Documentation](https://img.shields.io/badge/docs-8A2BE2.svg?style=flat-square)](https://snipar.readthedocs.io/en/latest/index.html)
[![Guide](https://img.shields.io/badge/guide-red.svg?style=flat-square)](https://snipar.readthedocs.io/en/latest/guide.html)
[![Tutorial](https://img.shields.io/badge/tutorial-20B2AA.svg?style=flat-square)](https://snipar.readthedocs.io/en/latest/tutorial.html)
[![Exercise](https://img.shields.io/badge/sim-exercise-20B2AA.svg?style=flat-square)](https://snipar.readthedocs.io/en/latest/simulation.html)
[![Publication](https://img.shields.io/badge/Published-Nature%20Genetics-26af64.svg?colorB=26af64&style=popout)](https://www.nature.com/articles/s41588-025-02118-0)
<a href="https://twitter.com/intent/follow?screen_name=alextisyoung"> <img src="https://img.shields.io/twitter/follow/alextisyoung.svg?style=social" alt="follow on Twitter"></a>
[![PyPI Downloads](https://static.pepy.tech/badge/snipar)](https://pepy.tech/projects/snipar)

### Experimental imputation from siblings

This branch adds [family haplotype copying and parental imputation](docs/sibling_imputation.md) to the Python API. It supports two to four phased full siblings, masked variants, an eight-state dosage for pairs, an optional first-cousin contrast and a local ancestry screen. The existing GWAS commands are unchanged. The new methods require calibration in families with withheld parents before cohort use.

SNIPar (single nucleotide imputation of parents) uses the genotypes of relatives to infer sibling identity by descent (IBD), impute missing parental genotypes, and estimate direct and indirect genetic effects in family GWAS and polygenic score analyses.

## Estimate within-family ancestry associations

Use [`pgs.py --transmission`](docs/wfadmix.rst) to estimate ancestry contrasts from
trios, single-parent transmissions and sibling differences without imputing missing
parents. With statistically phased VCFs, the [worked pipeline](examples/wfadmix/README.md)
learns ancestry components, orients parental transmissions and infers local
ancestry. Use SNIPar’s sparse GRM when relatives span families.
The [release note](examples/wfadmix/docs/WFAdmix-release-note.pdf) and
[illustrated guide](examples/wfadmix/docs/WFAdmix-guide.pdf) compare FLARE, Gnomix and RFMix on simulated families
from public chromosome 22 haplotypes and include an All of Us v9 protocol.

For projected PCs, [score all axes together](docs/pgs.rst#project-pcs-for-grdr)
using per-allele weights from an independent sample. SNIPar reuses the
genotype blocks and parental origin assignments across PCs.

```sh
pgs.py study --robust --pedigree pedigree.txt --vcf phased.vcf.gz \
    --weights loadings.txt --beta_col PC1 PC2
snipar-rdr joint12 --design design.sqlite --phenotypes traits.tsv --trait height \
    --pc-scores study.PC1.pgs.txt study.PC2.pgs.txt --out height.pc
```

For separate weight files, replace `--weights loadings.txt --beta_col PC1 PC2`
with `--weights PC1.weights.txt --weights PC2.weights.txt`.
See the [worked PC example](examples/wfadmix/docs/pc.md) for allele coding
and marker coverage.

## Run a family analysis

The combined `family.py` workflow is part of the development branch. Install this checkout in your Python environment before running the examples. [Installing from source](#installing-from-source)

Copy the bundled example to a new directory. The phased VCF contains chromosome 1 genotypes, and the accompanying pedigree identifies offspring and their parents.

```sh
snipar_example_data.py --dest example_data
cd example_data
family.py --vcf chr_1.vcf.gz --pedigree pedigree.txt --map genetic_map.txt \
    --impute --out family_@ --threads 2
gwas.py phenotype.txt --vcf chr_1.vcf.gz --imp family_@ --chr_range 1 \
    --out gwas_@ --threads 2
```

The first analysis detects phase, uses duoHMM when a parent is genotyped, and infers IBD when a sibling pair is available. It writes parental dosages to `family_1.hdf5` and sibling segments and probabilities beside it. The GWAS reads those dosages through the `--imp` prefix. Here `@` expands to the chromosome number. The tutorial also uses these files to calculate and analyze family polygenic scores. [Worked tutorial](docs/tutorial.rst)

[![FGWAS and FPGS defaults, IBD and marker heritability, joint SNP–IBD analysis and genetic correlation from markers or robust FGWAS summaries.](docs/snipar_flowchart.png)](docs/guide.rst#workflow)

For FGWAS, add a phenotype to `gwas.py`. For FPGS, supply SNP weights to `pgs.py` and add a quantitative phenotype with `--phenofile`. [Choose an estimator for the available genotypes](docs/guide.rst#choosing-an-fgwas-or-fpgs-estimator).

Panel B shows four routes. Use [individual-level SNP matrices](docs/rdr_snp.rst), [joint SNP and IBD analysis](docs/rdr_joint_tutorial.rst), or [robust FGWAS results and family LD scores](docs/family_ld_tutorial.rst) for marker analyses. `snipar-rdr snp-grm` and `snp-rhe` read BED, phased BGEN (`--bgen`) and VCF. Pass a separate phased scaffold with `--phase-bgen` or `--phase-vcf` when needed.

For IBD heritability, start with phased BGEN or VCF. A single SNIPar run writes both overall sibling relatedness (weighted by cM and by Mb) and the local intervals used by GRDR. [Prepare the two sets of calls](docs/rdr.rst#preparing-ibd-calls-from-phased-genotypes) on a common map. Pass SNIPar full-sibling states to `snipar-rdr design --sibling-states` and hap-IBD tracts to `--segments` and `--hbd`. Use the resulting `design.sqlite` with each trait in `snipar-rdr joint12`. [Phased genotype walkthrough](examples/rdr_aou/README.md)

For an observed-only GWAS or PGS, supply `--pedigree pedigree.txt` or `--king king.kin0 --agesex agesex.txt`. When all selected chromosomes have phased VCF or BGEN genotypes and you omit `--imp`, `gwas.py` defaults to the robust direct-effect estimator. It uses trios, siblings and parent–offspring duos. In one-parent sibships it jointly fits transmission from the typed parent and differences between siblings in the alleles inherited from the untyped parent.

```sh
gwas.py phenotype.txt --vcf chr_1.vcf.gz --pedigree pedigree.txt \
    --map genetic_map.txt --out observed_@
```

The simulated tutorial genotypes come with their own map. For GRCh38 autosomes, omit `--map` to use SNIPar’s bundled sex-averaged deCODE map. To supply your own [genetic map](docs/input%20files.rst#genetic-map), use `--map chr_@.txt` with `pposition gposition` columns (bp, cM) or `--map autosomes.map` with PLINK columns (chromosome, marker ID, cM, bp). Use the same map for robust GWAS, family LD and SNP GRDR.

For unphased observed genotypes, GWAS defaults to combining trio and sibling-difference estimates. To request that design on phased data, use `--trios-sibs`. For quantitative phenotypes, `pgs.py` uses robust family designs by default with observed genotypes. For paired population and direct PGS coefficients and their ratio, request `--gen_models 1-2`. [Observed-only GWAS and PGS walkthroughs](docs/tutorial.rst#family-based-gwas-without-imputed-parental-genotypes)

With `gwas.py --robust --imp`, a one-parent family can contribute a fully recovered missing genotype, a parent-specific transmission, or a sibling contrast. Phased imputation now saves the transmissions in the HDF5 file so GWAS can use them with observed BED data. When using older imputation files, supply phased BGEN or VCF genotypes to infer transmissions. [Imputation-based robust GWAS](docs/guide.rst)

For phased cohorts with a mixture of sibling pairs and larger sibships, run `family.py --impute --min-sibship-size 3`, then `gwas.py --hybrid --imp` with the selective parental file and the full pedigree. This uses phased contrasts in pairs and reserves sibling IBD and imputation for larger sibships with missing parents. Siblings without phenotypes count toward the threshold. [Commands and family selection](docs/guide.rst#selective-imputation-for-larger-sibships)

| To do this | Use |
| --- | --- |
| Infer sibling sharing and relatedness in cM and Mb | `family.py --ibd` with the genotype and relationship inputs. Add `--posterior` for per-marker IBD0, IBD1 and IBD2 probabilities. |
| Calibrate sibling IBD in a small sample | Use `ibd.py --make-reference` on unrelated people, then `--ibd-reference` with `family.py` or `ibd.py`. [Reference panel and worked example](docs/ibd_hbd.rst) |
| Distinguish parental transmission from ancestral IBD | Phased inference uses bundled sex-specific deCODE maps on GRCh38. Use `--auto-hbd` for automatic selection or `--hbd` in known inbred pedigrees. [Map options and examples](docs/ibd_hbd.rst) |
| Obtain mutually consistent sharing calls for three or four genotyped full siblings | Add `--joint` to `--ibd` or `--impute`. It derives all pair segments from one family inheritance path. Pairs are fitted independently by default. |
| Export offspring haplotypes in paternal–maternal order | Add `--parent-origin-out offspring_@.vcf.gz` to a phased analysis with a genotyped parent, or use this option on its own. BGEN export is also supported. |
| Reuse existing sibling segments to impute parents | Use `family.py --impute --ibd-input PREFIX` with observed genotypes and a pedigree. For larger sibships, supply joint segments to retain consistent hard calls. |
| Estimate direct-effect heritability or genetic correlation from robust summary statistics | Use `family_ld.py h2` or `family_ld.py rg` with observed family genotypes and robust GWAS summary statistics. [Command reference](docs/family_ld.rst) · [Worked tutorial](docs/family_ld_tutorial.rst) · [Height and BMI across 22 autosomes](docs/family_ld_biobank.rst) |
| Screen all traits and run a selected panel | [`snipar-rdr screen` and `run_panel.py`](examples/rdr_meta/README.md) count unique eligible offspring and complete-case intersections. Reuse the genotype caches for single traits and trait pairs. |
| Count measured relatives and forecast precision | [`snipar-rdr plan`](docs/rdr.rst) uses the pedigree and measured roster. Use `--trait-pairs` to count the people measured for each pair of phenotypes. |
| Estimate total heritability from IBD segments | [`snipar-rdr design` and `joint12`](docs/rdr.rst) use sibling sharing and observed transmissions in families with zero, one or two genotyped parents. |
| Estimate marker components alone or jointly with residual IBD | [`snipar-rdr snp-grm` and `snp-fit`](docs/rdr_snp.rst) use measured marker matrices. [`snp-rhe`](docs/rdr_randomized.rst) can stream genotypes or reuse the same K and Q bundle with [`--matrices`](docs/rdr_randomized.rst#build-once-and-fit-more-phenotypes). |
| Fit genetic covariances and correlations from measured genotypes | [`snipar-rdr snp-rg`](docs/rdr_correlations.rst) fits all pairs or a requested subset. [Local study scripts](examples/rdr_meta/README.md) prepare a reviewable summary for pooling estimates from independent studies. |

The simulation exercise uses families with three or four siblings and known parental transmissions. Fit independent pairs and a joint model to the same families, then check which calls are compatible with a single set of transmissions and how well they recover the masked parental genotypes. [Simulation exercise](docs/simulation.rst#checking-sibling-ibd-and-parental-imputation-against-truth)

## Supported genotype formats

See [Shared files across commands](docs/file_formats.rst) for the inputs, outputs and readers used by each command. The same VCF reader handles plain, gzip and BGZF files for direct analysis and conversion, including records with extra FORMAT fields.

| Format | Option | Input |
| --- | --- | --- |
| PLINK BED | `--bed` | BED prefix with matching `.bim` and `.fam` files |
| BGEN | `--bgen` | Phased or unphased BGEN prefix, with a `.sample` file when sample IDs are external |
| VCF | `--vcf` | Phased or unphased diploid, biallelic autosomal `GT` calls in plain, gzip, or BGZF files |

For the family GWAS and PGS commands, VCFs with a recognized variant imputation-quality field use a default cutoff of **0.99**. For BGEN, supply an external quality table with `--bgen-quality` to apply the filter. For repeated analyses, `vcf_to_genotypes.py` can prepare a reusable BED or BGEN input. [Genotype input and filter reference](docs/input%20files.rst)

For smaller parental imputation files, add `--imputation-encoding allele-count` to `family.py --impute`. It packs common dosages into four-bit codes and preserves other estimates at their original precision. GWAS and PGS read either layout with the same `--imp` prefix. The default writes gzip-compressed floating-point matrices that can also be sliced directly in R or Python. [Parental genotype storage](docs/output%20files.rst#parental-genotype-storage)

## Other analyses

- `gwas.py` fits family GWAS with observed or imputed parental genotypes, including sibling differences, the unified estimator, and the robust estimator. [Simulation exercise](docs/simulation.rst)
- `pgs.py` computes family scores, fits quantitative-trait mixed models, and can adjust for assortative mating. `pgs.R` fits binary-trait models using the same scores. [Quantitative traits](docs/pgs.rst) · [Binary traits](docs/pgs_binary.rst)
- `simulate.py` simulates pedigrees, genotypes, and phenotypes under random or assortative mating, direct and indirect genetic effects, and stabilizing selection. It can use phased BGEN or VCF founder haplotypes. [Simulation models](docs/simulation.rst)
- `correlate.py` uses family GWAS summary statistics to estimate correlations between direct, non-transmitted and population effects, with genomic block-jackknife standard errors. [Effect correlations](docs/correlate.rst)

# Publications

**Please cite at least one of these publications if you use snipar in your work!**

The methodologies implemented in *snipar* are described in the following publications: 

[![Young2022](https://img.shields.io/badge/Young-Nature%20Genetics%202022-blue.svg?style=flat-square)](https://www.nature.com/articles/s41588-022-01085-0)     
**Mendelian imputation of parental genotypes improves estimates of direct genetic effects.**   
[Alexander Strudwick Young](https://alextisyoung.github.io/), SM Nehzati, ..., Augustine Kong.  
Describes the method for imputation of missing parental genotypes and family-based GWAS with imputed parental genotypes.  
[🔗 Full Text](https://www.nature.com/articles/s41588-022-01085-0)

[![Young2023](https://img.shields.io/badge/Young-bioRxiv%202023-3498DB.svg?style=flat-square)](https://www.biorxiv.org/content/10.1101/2023.07.10.548458v1)     
**Estimation of indirect genetic effects and heritability under assortative mating.**   
[Alexander Strudwick Young](https://alextisyoung.github.io/).    
Describes family-PGS analysis with adjustment for the impact of assortative mating on estimates of indirect genetic effects.  
[🔗 Full Text](https://www.biorxiv.org/content/10.1101/2023.07.10.548458v1)

[![Tan2024](https://img.shields.io/badge/Tan-medRxiv%202024-9B59B6.svg?style=flat-square)](https://doi.org/10.1101/2024.10.01.24314703)     
**Family-GWAS reveals effects of environment and mating on genetic associations.** .   
Tammy Tan, H Jayashankar, J Guan, SM Nehzati, M Mir, M Bennett, E Agerbo, ..., [Alexander Strudwick Young](https://alextisyoung.github.io/).    
Shows *snipar* applied to generate family-GWAS summary statistics from 17 different cohorts that are meta-analyzed. Describes the methodology for estimating genome-wide correlations between the different classes of effects estimated by family-GWAS.  
[🔗 Full Text](https://doi.org/10.1101/2024.10.01.24314703)

[![Guan2025](https://img.shields.io/badge/Guan-Nature%20Genetics%202025-blue.svg?style=flat-square)](https://www.nature.com/articles/s41588-025-02118-0)   
**Family-based genome-wide association study designs for increased power and robustness.**  
Describes additional family-GWAS designs: the *unified estimator*, which increases power for estimating direct genetic effects in homogeneous samples (typical for GWAS) by including all samples through linear imputation; and the *robust estimator*, which maximizes power in strongly structured or admixed samples without introducing bias. The linear mixed model used in *snipar* family-GWAS and PGS analyses is described here.    
Junming Guan, T Tan, SM Nehzati, M Bennett, P Turley, DJ Benjamin, [Alexander Strudwick Young](https://alextisyoung.github.io/).  
[🔗 Full Text](https://www.nature.com/articles/s41588-025-02118-0)

## Documentation

Start with the [family-GWAS and polygenic score examples](docs/family_analyses.rst) or the [heritability and genetic correlation examples](docs/heritability_analyses.rst). The latter include runnable [IBD](docs/examples/grdr_ibd_tutorial.sh) and [array plus IBD](docs/examples/grdr_snp_ibd_tutorial.sh) analyses on simulated families. The pooled fit automatically chooses the sibling solver and records its numerical checks.

The [family segregation guide](docs/rdr.rst) explains how `joint12` selects a quantitative IBD analysis for each trait. With siblings and no genotyped parents, it combines the squared sibling sum and genomic sibling-contrast REML. The [within-versus-between test](docs/rdr_sharing.rst) uses separate weights and retains the other sibling scores. For the earlier five-score analysis, use `--one-step`.

Ordinary mixed samples contribute up to eleven estimates. When at least 90% of measured offspring have both parents genotyped, the trio component runs to convergence. At 90% effective duos the fit uses separate parental-origin weights when the necessary information is available. Check `joint12_estimator` and `weights.joint12` in the QC JSON. The [All of Us v9 example](examples/rdr_aou/README.md) runs the estimator from phased VCFs and includes a synthetic release for testing.

The [guide](docs/guide.rst) explains how to choose a family model. The [command reference](docs/scripts.rst) and [output file reference](docs/output%20files.rst) describe flags and file contents for this checkout.

To build the HTML documentation locally, run these commands from the repository root in an environment with SNIPar installed.

```sh
python -m pip install -r docs/requirements.txt
python -m sphinx -b html -W --keep-going docs docs/_build/html
```

Open `docs/_build/html/index.html` to read the local build. [Hosted documentation](https://snipar.readthedocs.io/en/latest/)

# Installing Using pip

SNIPar requires Python 3.11.5 through 3.14. On Intel macOS use Python 3.11 or 3.12 for prebuilt dependencies. Python 3.12 is a suitable choice on Linux, Windows and macOS, including Apple Silicon. With Conda, create and activate an environment named `snipar`.

> `conda create -n snipar python=3.12 pip`

> `conda activate snipar`

Install the published release with the Python interpreter in that environment.

> `python -m pip install --upgrade pip`

> `python -m pip install snipar`

The Python tools install together and include the VCF reader. To run the binary-trait command `pgs.R`, also install R and its `lme4` package. In a Conda environment you can install both with one command.

> `conda install -c conda-forge r-base r-lme4`

# Installing From Source

To install the version in a repository checkout, run the following command from the directory containing `pyproject.toml`.

> `python -m pip install .`

A source build compiles two C++ extensions and requires a C++ compiler with OpenMP support. Use GCC and its OpenMP runtime on Linux or the Microsoft C++ Build Tools on Windows. On macOS, install the Xcode Command Line Tools and the OpenMP runtime for your architecture.

> `xcode-select --install`

> `brew install libomp`

SNIPar detects Homebrew's default `libomp` location and the active environment's `include/omp.h`. For a custom installation, set `SNIPAR_OPENMP_PREFIX` to the directory containing the OpenMP `include` and `lib` directories before running the source install.

# Running tests
To check that the code is working properly and that the C modules have been compiled, you can run the tests using this command:

> `python -m unittest snipar.tests`
