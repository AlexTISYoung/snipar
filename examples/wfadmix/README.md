# Inherited ancestry in SNIPar

Estimate within-family associations with inherited ancestry using observed trios, parent–offspring duos and full siblings. The primary fit does not impute missing parental ancestry. This example uses the [snipar.wfadmix package](../../snipar/wfadmix) and the [`pgs.py --transmission` workflow](../../docs/wfadmix.rst).

**Study families and outcomes are simulated.** The chromosome example uses public phased 1000 Genomes donor haplotypes. Only aggregate summaries from that experiment are included. The [All of Us CDRv9 workflow](docs/workbench.md) identifies the release, genotype and phenotype inputs, family screens and validation steps to execute inside an authorized Researcher Workbench. The cloud queries and real cohort analysis have not run. The [published MCPS comparison](docs/estimator.md#check-against-published-mcps-results) uses supplementary summaries.

## Choose a command

* For haplotype-specific ancestry calls, use `pgs.py --transmission score` to produce `scores.tsv`. Use `pgs.py --transmission fit` for a quantitative phenotype or pass the table to `snipar-rdr joint12 --ancestry-proportions`.
* For projected PCs, use `pgs.py axes --robust` with observed genotypes and a pedigree. Specify several columns with `--beta_col PC1 PC3` or repeat `--weights` for separate files. Both use one parental origin analysis per chromosome. Supply the outputs together to `snipar-rdr joint12 --pc-scores axes.PC1.pgs.txt axes.PC3.pgs.txt`. See the [PC example](docs/pc.md) for input weights and marker coverage checks.

Run `python run.py --help` **from this directory** for simulations, validation against known transmissions, and published benchmarks. The [experiment code](experiments/) and synthetic fixtures are part of the source checkout. Cohort analyses do not need them.

## From statistical phase to within-family estimates

The [one-page release note](docs/WFAdmix-release-note.pdf) and [illustrated guide](docs/WFAdmix-guide.pdf) give the workflow and expected outputs. The example with unknown ancestry includes both mosaic and single-source genomes.

![Analysis workflow](docs/WFAdmix-workflow.svg)

Install from the repository root, then run the examples in fresh directories.

```bash
python -m pip install .
cd examples/wfadmix
bash scripts/workbench_pipeline.sh demo runs/demo
python run.py learn demo --out runs/learned
cat runs/learned/audit.json
```

* [Whole-chromosome simulation](docs/chromosome.md) draws separate discovery and founder haplotypes from 1000 Genomes chromosome 22. Follow 150 families through clean and switched inputs, pedigree phasing, unknown-source inference and joint regression.
* [Compare local ancestry methods](docs/callers.md) on 10,145 sites and the same transmissions. [Gnomix](docs/gnomix.md) and FLARE can use supplied donor labels or an [inferred panel](docs/panel.md). Both preserved the contrasts well in this example. The dense frequency model over-segmented the chromosome. Validate panels and marker spacing before interpreting effects.
* [Native robust PGS](docs/pgs_bridge.md) accepts integrated family scores for two components with known roles for typed parents. Use the joint [fit](docs/estimator.md) or [sparse GRM](docs/grm.md) for multiple sources or uncertain roles. Slopes, standard errors and intervals describe **100 percentage points** of one ancestry replacing the omitted source.
* [Joint mate choice](docs/equilibrium.md) follows ancestry and phenotype assortment for 20 generations including study children. The final cohort still has changing ancestry variance and tract lengths. The [one-generation comparison](docs/simulation.md) isolates matching and enrollment.
* [Mating, linkage and transmission](audits/transmission/README.md) derives the within-family slope and tests it over 20 generations on human maps. The [methods note](audits/transmission/transmission.pdf) compares recurrent exchange, backcrosses and a common mating pool.
* [All of Us v9](docs/workbench_pipeline.md) covers a synthetic 22-autosome rehearsal, private pilot, checks and calibrated FLARE alternative. [Pedigree phase](docs/phase.md) establishes copy order before ancestry inference.

To regenerate the release documents and SVG in this directory, install `reportlab` and `matplotlib` then run `python scripts/build_guide.py --out docs`. The script reads the aggregate results in this checkout.

## Reproduce the known-tract example

Install SNIPar from the development checkout. From its root run the following commands in an activated environment.

```bash
python -m pip install .
cd examples/wfadmix
bash scripts/demo.sh
```

The optional published summary check uses the [Wang et al. Supplementary Tables 1–13](https://doi.org/10.1038/s41586-026-11039-9). Install the `admix-benchmark` extra or openpyxl and provide the downloaded workbook with `python run.py mcps --workbook /path/to/41586_2026_11039_MOESM3_ESM.xlsx --out runs/mcps.json`. The supplementary files are not redistributed. Run the commands in the linked guides from `examples/wfadmix` after installing SNIPar.

The demo generates genotypes, a pedigree, reference donors, ancestry and transmission truth. It prepares the VCF, infers parental origin from genotype anchors, then fits both true tracts and [archived FLARE calls](results/lai/workbench_calls.tsv.gz). It also runs the phase stress test and writes `axes.PC1.pgs.txt` and `axes.PC3.pgs.txt` in one scoring run using the bundled weights. No external LAI binary is needed for the replay. The command writes to `runs/` by default. Use a new output directory for each analysis.

## Read the results

The 48 synthetic families include 88 children. The generating slope is 2.566 outcome SD per 100 percentage points of A replacing B. Estimates and family-cluster SEs in parentheses use the same SD (3.896637 in the archived trait units). The pooled fit counts each child once. Comparison rows overlap.

| Analysis | Families | [Known tracts](results/demo/truth.json) | [FLARE](results/demo/flare.json) |
|---|---:|---:|---:|
| Pooled | 48 | 2.428 (0.723) | 1.981 (0.630) |
| Trios | 16 | 2.231 (1.416) | 1.888 (1.198) |
| Duos | 16 | 3.265 (2.888) | 1.736 (2.055) |
| Siblings without parents | 16 | 2.417 (0.758) | 2.149 (0.642) |
| Any observed parent | 32 | 2.440 (1.245) | 1.848 (1.017) |
| All sibling differences | 24 | 2.714 (0.738) | 2.361 (0.619) |

The archived JSONs retain the original scale. Use `--scale_phen` for these standardized results. See the [native input guide](docs/native.md) and [simulation audits](audits/README.md) for tests of PC variation, false ancestry calls and selection into mixed unions.

## Analysis guide

* [Workbench inputs and QC](docs/workbench.md) covers CDRv9, height extraction, relationship confirmation and phased inputs. [Local ancestry](docs/local_ancestry.md) compares reference-based and learned components, including 31 executed benchmark rows.
* [Origin validation](docs/phase.md) explains switch modeling and masked-parent checks. [Joint sibling posteriors](docs/joint.md) use the native SNIPar branch's phased HDF5 output with genotype verification.
* [Estimator and assumptions](docs/estimator.md) defines the contrasts, uncertainty and optional exact larger-sibship analysis. [Projected PCs](docs/pc.md) explains allele scaling, compares scores with known transmissions and shows how GRDR uses the files.
* [Simulation results](docs/simulation.md) compare 23 scenarios with 250 repetitions and an expanded set of 12 scenarios with 800 repetitions, 2,000 candidate families each. [Aggregate estimates](results/expanded/summary.tsv) and [diagnostics](results/expanded/diagnostics.tsv) separate the transmission target, population association, mate selection and enrollment.

For a first custom run, supply an ordinary SNIPar pedigree or KING plus ages and sexes, one phased GT per retained marker, a matching genetic map and calls on the same haplotypes. Keep phenotype and covariate files separate from ancestry scores. For LAI calls produced by FLARE, check phase with `pgs.py --transmission lai convert --phased phased.vcf --input fit.anc.vcf.gz --out calls.tsv.gz`.

```bash
pgs.py --transmission score --king study.kin0 --agesex agesex.txt --vcf phased.vcf --map map.tsv \
  --calls calls.tsv.gz --sources A B C --out runs/study
pgs.py --transmission fit --phenofile traits.txt --phen trait --scale_phen --scores runs/study/scores.tsv --axes A C --baseline B \
  --out runs/study/estimates.json
```

Read `diagnostics.json` before interpreting `estimates.json`. The first coefficient compares A with B conditional on C. Slopes, SEs and confidence limits are already expressed per full substitution. Check retained span, conflicts, coverage, counts, residual variation, fit status and sensitivity to confidence cutoffs. Keep individual data and all score or orientation files inside their approved environment.
