# Inherited ancestry in SNIPar

Estimate within-family associations with inherited ancestry using observed trios, parent–offspring duos and full siblings. The primary fit does not impute missing parental ancestry. This example uses the [snipar.wfadmix package](../../snipar/wfadmix) and the [snipar-admix command](../../docs/wfadmix.rst).

**All people in the example are synthetic.** The [All of Us CDRv9 workflow](docs/workbench.md) identifies the release, genotype and phenotype inputs, family screens and validation steps to execute inside an authorized Researcher Workbench. The cloud queries and real cohort analysis have not run. The [published MCPS comparison](docs/estimator.md#check-against-published-mcps-results) uses supplementary summaries.

## From statistical phase to within-family estimates

The [one-page release note](docs/WFAdmix-release-note.pdf) and [illustrated guide](docs/WFAdmix-guide.pdf) give the workflow and expected outputs. The example with unknown ancestry includes both mosaic and single-source genomes.

![Analysis workflow](docs/WFAdmix-workflow.svg)

Install from the repository root, then run the examples in fresh directories.

```bash
python -m pip install .
cd examples/wfadmix
bash scripts/workbench_pipeline.sh demo runs/demo
snipar-admix learn demo --out runs/learned
cat runs/learned/audit.json
```

* [Statistical phasing and parental origin](docs/phase.md#phase-before-calling-ancestry) starts from a simulation with the original phase removed. After Beagle, pedigree correction and source discovery, the family estimate is 0.984 cm per 10 percentage points against a generating value of 1 cm.
* [Unknown sources](docs/learned.md) demonstrates choosing K, fitting one model across batches, decoding single-source and mosaic genomes, and checking all stages against truth. The first run selects three components. A second simulation selects four despite three true sources.
* [All of Us implementation](docs/workbench_pipeline.md) includes a synthetic GRDR rehearsal on 22 autosomes, a bounded Controlled Tier pilot, scale checks and a fixed FLARE comparison.
* [Sparse GRM](docs/grm.md) models relatives across nuclear families. [Mate choice simulations](docs/simulation.md#joint-assortment-on-ancestry-and-phenotype) combine ancestry and phenotype assortment and examine subsequent enrollment.

To regenerate the release documents and SVG in this directory, install `reportlab` and `matplotlib` then run `python scripts/build_guide.py --out docs`. The script reads the aggregate results in this checkout.

## Reproduce the known-tract example

Install SNIPar from the development checkout. From its root run the following commands in an activated environment.

```bash
python -m pip install .
cd examples/wfadmix
bash scripts/demo.sh
```

The optional published summary check uses the [Wang et al. Supplementary Tables 1–13](https://doi.org/10.1038/s41586-026-11039-9). Install the `admix-benchmark` extra or openpyxl and provide the downloaded workbook with `snipar-admix mcps --workbook /path/to/41586_2026_11039_MOESM3_ESM.xlsx --out runs/mcps.json`. The supplementary files are not redistributed. Run the commands in the linked guides from `examples/wfadmix` after installing SNIPar.

The demo generates genotypes, a pedigree, reference donors, ancestry and transmission truth. It prepares the VCF, infers parental origin from genotype anchors, then fits both true tracts and [archived FLARE calls](results/lai/workbench_calls.tsv.gz). It also runs the phase stress test and projects two PC axes. No external LAI binary is needed for the replay. The command writes to `runs/` by default. Use a new output directory for each analysis.

## Read the results

The fixture contains 16 families of each design, 88 children in total. Source A replaces B. The outcome is simulated height with a generating slope of 1 cm per 10 percentage points. The numbers below are **cm per 10 points (family-cluster SE)**. Each phenotype appears once in the pooled estimate. Comparison rows overlap.

| Analysis | Families | [Known tracts](results/demo/truth.json) | [FLARE](results/demo/flare.json) |
|---|---:|---:|---:|
| Pooled | 48 | 0.946 (0.282) | 0.772 (0.245) |
| Trios | 16 | 0.869 (0.552) | 0.736 (0.467) |
| Duos | 16 | 1.272 (1.125) | 0.677 (0.801) |
| Siblings without parents | 16 | 0.942 (0.295) | 0.837 (0.250) |
| Any observed parent | 32 | 0.951 (0.485) | 0.720 (0.396) |
| All sibling differences | 24 | 1.058 (0.287) | 0.920 (0.241) |

The pooled FLARE interval is 0.278 to 1.266 cm. The tiny design-specific samples illustrate scaling and uncertainty. No estimate here measures a trait difference in a human population.

## Analysis guide

* [Workbench inputs and QC](docs/workbench.md) covers CDRv9, height extraction, relationship confirmation and phased inputs. [Local ancestry](docs/local_ancestry.md) compares reference-based and learned components, including 31 executed benchmark rows.
* [Origin validation](docs/phase.md) explains switch modeling and masked-parent checks. [Joint sibling posteriors](docs/joint.md) use the native SNIPar branch's phased HDF5 output with genotype verification.
* [Estimator and assumptions](docs/estimator.md) defines the contrasts, uncertainty and optional exact larger-sibship analysis. [Projected PCs](docs/pc.md) documents allele scaling, an independent `pgs.py` comparison, and the separate parent-outcome model.
* [Simulation results](docs/simulation.md) compare 23 scenarios with 250 repetitions and an expanded set of 12 scenarios with 800 repetitions, 2,000 candidate families each. [Aggregate estimates](results/expanded/summary.tsv) and [diagnostics](results/expanded/diagnostics.tsv) separate the transmission target, population association, mate selection and enrollment.

For a first custom run, supply QCed families, one phased GT per retained marker, a matching genetic map and calls on the same haplotypes. All tabular inputs have a header and are tab-separated. For LAI calls produced by FLARE, check phase with `snipar-admix lai convert --phased phased.vcf --input fit.anc.vcf.gz --out calls.tsv.gz`.

```bash
snipar-admix score --families families.tsv --vcf phased.vcf --map map.tsv \
  --calls calls.tsv.gz --sources A B C --out runs/study
snipar-admix fit --scores runs/study/scores.tsv --axes A C --baseline B \
  --out runs/study/estimates.json
```

Read `diagnostics.json` before interpreting `estimates.json`. The first coefficient compares A with B conditional on C. Multiply slopes and SEs by 0.10 for a 10-point change. Check retained span, conflicts, coverage, counts, residual variation, fit status and sensitivity to confidence cutoffs. Keep individual data and all score or orientation files inside their approved environment.
