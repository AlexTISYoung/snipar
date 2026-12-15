# Compare local ancestry methods on the same transmissions

Run [chromosome 22](chromosome.md) through `python run.py chromosome run` first. All seven methods see the same 10,145 sites and the same families. The score inputs use all confidence levels, with minimum origin posterior 0.90 when needed and minimum score coverage 0.95. No study outcomes are used for ancestry inference. Results from a single seed do not establish a general ranking.

## Which method to try

[FLARE](https://github.com/browning-lab/flare) supplies probabilities and ancestry on each ordered haplotype, models linked donor segments and preserves the marker-level GT for verification. A compatible frozen model can be applied to different family batches. [Gnomix](gnomix.md) is useful for repeated prediction on a fixed grid, particularly when training cost can be amortized. It preserved the within-family contrasts well here. Its windows restrict where a breakpoint can be placed. [RFMix](https://github.com/slowkoni/rfmix/blob/master/MANUAL.md) uses a different window classifier and conditional random field. It used the least caller memory among these external methods. Its posterior grid needs an explicit scoring convention.

All three need references. For unknown labels, choose a discovery model first and consider [candidate donor groups](panel.md) after independent validation. The unlabeled frequency HMM is a diagnostic baseline. Its excess fragmentation on this dense grid materially distorted the regression. Inferred panels here are a favorable case because the discovery people come from well-separated groups. Missing donors, low representation, extensive historical mixing and source label instability all warrant fresh validation. Include single-source families. Avoid a selection rule based on the child's ancestry.

## Reproduce the external calls

Use the development installation in `examples/wfadmix`. Run a fresh simulation and use the value of `r` from the [main example](chromosome.md). Obtain FLARE and RFMix separately under their applicable terms. The tested FLARE build was 0.6.1 (49250163f, 5 December 2026), jar SHA-256 `1d8a37e57a4f6f81331806a016e4e691efa93fc2a8a4db097c4cd67e1c0fb31d`. The RFMix executable reported v2.03-r0 and was built from [09599c1](https://github.com/slowkoni/rfmix/tree/09599c19c69f81571c7a7aab4cd2d847a9e0633a) on arm64 with C++11 and optimization enabled.

```bash
set -euo pipefail
umask 077
export FLARE_JAR=/path/to/flare.jar RFMIX=/path/to/rfmix
for c in clean switch; do
    for method in flare inferred-flare rfmix; do
        bash scripts/benchmark_chromosome.sh "$r" "$method" "$c"
    done
done
```

The [driver](../scripts/benchmark_chromosome.sh) expects a new method directory under each condition and orchestrates the [caller settings](../scripts/compare_callers.py), conversion and audit. Keep private temporary files and do not reuse a partial output as a completed run.

| Stage | Software and inputs | Main outputs under `$r/$c/$method/` |
|---|---|---|
| Donor grouping for inferred FLARE | `learn-panel` implementation, `model/model.npz`, `discovery.vcf.gz`, `map.tsv` | `caller/panel/reference.vcf.gz`, `reference.tsv`, `diagnostics.json`, `sources.txt` |
| FLARE, either mode | Java with `-Xmx2g`, `phase/phased.vcf`, `plink.map` and reference VCF and labels | `caller/chr22.anc.vcf.gz`, `chr22.model`, `timing.json` |
| RFMix | `phase/phased.vcf`, supplied-label reference, headerless map from `map.tsv` | `caller/chr22.fb.tsv`, `chr22.msp.tsv`, `timing.json` |
| Convert | `pgs.py --transmission lai convert` with corrected VCF or `convert_windows.py` with the reference marker grid | `caller/calls.tsv.gz`, plus `windows.json` for RFMix |
| Audit | `python run.py chromosome audit` with calls, phase, families, map and evaluation truth | `scores.tsv`, `diagnostics.json`, `fit.json`, `audit.json` |

* FLARE starts at `gen=8` with `em=true probs=true min-maf=0 min-mac=0 nthreads=1 seed=2418`. This is a whole-cohort run per condition, fitting nuisance parameters without outcomes. For many batches use [separate calibration](panel.md) with `em=false` in each analysis batch. FLARE's inferred panel uses the same 190 donors as Gnomix. The exploratory 0.60 threshold was chosen after inspecting discovery memberships. Donor order and all 1,927,550 genotypes from the initial selector were checked against the integrated exporter.
* RFMix uses `--chromosome=22 --n-threads=1 --random-seed=2418 -G 8 -c 5 -s 50 -t 100`. [The converter](../scripts/convert_windows.py) checks the query hash, marker index, sample and haplotype order and probabilities. Assign the marginal mode and maximum probability at the nearest physical grid point. Break ties to the left. The 2,029 points place every scored SNP within 22,714 bp. No calls are inferred from family outcomes.
* Run both [Gnomix arms and their conversion commands](gnomix.md) next. Pretrained prediction uses the same model across conditions with Gnofix off. Inferred labels are aligned to simulation A, B, C only for the audit. The key in this seed is C2, C3, C1. Keep the actual component labels in cohort applications.

## Compare the score the regression actually uses

```bash
python -m scripts.contrast_error --root "$r" --out "$r/contrast_error.json"
```

The [comparison](../scripts/contrast_error.py) requires identical child, parent, family and design membership. Compute the three component deviations for each child before nuisance adjustment. Use child minus midparent in trios, transmitted contribution minus half the observed parent's score in duos, and sibling-centered fractions otherwise. The omitted component deviation is minus the sum of the other two. Take the square root of mean squared error over children and components. Compare [the paired errors](../results/callers/contrast_error.json) against known transmissions, resampling whole families within design 5,000 times with seed 1561. The intervals condition on the donor sample, fitted calls and chromosome.

The table uses the **switched** condition. Haplotypes are weighted by bp, global RMSE is over all individual diploid fractions, and contrast RMSE uses all 225 children. F1 matches changes within 0.1 cM on the same copy. Single-source counts require perfect calls across the entire chromosome. Regression slopes and family SEs use the original outcome units per **100 percentage points** of the indicated component replacing C. Generating slopes were 8 and −5. Known transmissions gave 6.658 (0.896) and −4.686 (1.051).

| Caller | Haplotype accuracy | Global RMSE | Contrast RMSE | F1 | Single source | A replacing C (SE) | B replacing C (SE) |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Frequency HMM](../results/chromosome/switch.json) | 75.46% | 0.12081 | 0.03939 | 0.051 | 0/44 | 7.119 (1.430) | -10.153 (2.266) |
| [LD sensitivity](../results/chromosome/switch_ld.json) | 92.11% | 0.05006 | 0.01775 | 0.197 | 8/44 | 6.323 (0.969) | -5.653 (1.295) |
| [RFMix](../results/callers/switch_rfmix.json) | 97.52% | 0.01882 | 0.00926 | 0.254 | 24/44 | 6.715 (0.893) | -4.520 (1.102) |
| [FLARE labeled](../results/callers/switch_flare.json) | 98.03% | 0.01596 | 0.00947 | 0.458 | 37/44 | 6.590 (0.874) | -4.504 (1.045) |
| [Gnomix labeled](../results/callers/switch_gnomix.json) | 97.58% | 0.01569 | 0.00879 | 0.218 | 29/44 | 6.465 (0.872) | -4.694 (1.059) |
| [FLARE inferred](../results/callers/switch_inferred-flare.json) | 97.97% | 0.01666 | 0.00976 | 0.454 | 37/44 | 6.552 (0.872) | -4.468 (1.035) |
| [Gnomix inferred](../results/callers/switch_inferred-gnomix.json) | 97.50% | 0.01716 | 0.00927 | 0.219 | 23/44 | 6.475 (0.883) | -4.643 (1.082) |

In this switched condition Gnomix produced the smallest pooled contrast RMSE among labeled callers. Its paired difference from FLARE was −0.00069 (95% bootstrap interval −0.00235 to 0.00085). For inferred donors it was −0.00049 (−0.00212 to 0.00097). Both include zero. With clean inputs FLARE had the lower contrast error in both comparisons. Gnomix only changes ancestry at window edges. FLARE recovered more boundary locations under the strict tolerance. Compare [time and memory](../results/callers/resources.json) with [Gnomix training and prediction](../results/callers/gnomix_resources.json) separately. The Gnomix prediction time excludes training. FLARE timings here include fitting. Neither measures throughput on a live cohort.
