# From unknown ancestry to family estimates

This experimental route learns anonymous source components in a separate set of unrelated people. It then estimates ancestry along each phased chromosome in the families. Neither fitting nor projection requires a donor panel, source labels, phenotypes or an assumption that everyone is admixed. The named sources in the validation exist only in simulation. **C1, C2 and C3 describe a fitted model. The same code can refer to a different component after refitting.**

## Reproduce the example

Run from examples/wfadmix in the installed Python environment. The example runner generates the simulated data and calls the same estimation routines as `pgs.py --transmission learn`.

```sh
python run.py learn demo --out runs/learned
python run.py learn demo --seed 928 --out runs/learned_independent
python run.py learn demo --seed 928 --k 3 --out runs/learned_fixed
```

The first command generates inputs, chooses a source count, orients the children's phased genotypes, infers local ancestry, integrates family scores, fits within-family models and checks them against hidden truth. The other two commands show why source selection needs sensitivity analysis. Use a separate output directory for each analysis. The [saved results](../results/learned/) were computed with Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. The first run also reproduced the reported values with Python 3.9.13, NumPy 1.21.1 and SciPy 1.7.1. No cohort observations or externally trained models were used.

## Run each stage separately

**1. Prepare a discovery sample and a family sample.** This generates the two VCFs and the exact site map. For cohort data, substitute the [Workbench preparation workflow](workbench_pipeline.md). Discovery IDs are a headerless text file, one ID per line. Screen them independently for relatedness to each other and the target families. The software checks presence and uniqueness. It cannot infer whether a submitted list meets those criteria.

```sh
d=runs/learned_steps
python run.py learn simulate --out "$d"
```

Use numerically ordered autosomes, one PASS biallelic SNP per position, harmonized forward-strand REF/ALT, complete chromosome-wide phased GT and a matching tab-delimited map with `chrom`, `pos`, `cm` columns in VCF order. Remove unresolved phase blocks in preparation. Keep the same genome build and genetic map in all batches. Mask unreliable and long-range LD regions and thin strong within-source LD using a consistent, prespecified panel. Strong LD can make posterior support too high. Keep markers dense enough to resolve transitions.

**2. Learn one component key for all chromosomes.** The three candidate values below ask whether 2, 3 or 4 components predict the genotypes of the held-out discovery individuals. The simulation truth files are separate. Do not condition marker or sample selection on outcomes.

```sh
pgs.py --transmission learn fit --vcf "$d/discovery.vcf.gz" --map "$d/map.tsv" \
  --unrelated "$d/unrelated.txt" --k 2 3 4 --out "$d/model"
cat "$d/model/diagnostics.json"
```

Inspect `sources`, `mean_membership`, held-out log likelihoods, differences and their paired SEs, agreement across starts and the change in allele frequencies after local refinement. The command requires at least 50 markers and max(30, 5K) unrelated people. These software checks provide no assurance of identifiability. With one supplied K the fit is fixed. K = 1 is useful as a null model, but leaves no ancestry substitution to estimate. If the preferred K lies at a search boundary, expand the grid and check stability. Save `model.npz` together with its diagnostics and use this exact model for every family batch.

**3. Resolve statistical phase using observed relatives.** The simulation injects switches at rate 1.2 per Morgan and randomly orients every chromosome. This command uses that known rate for the worked example. Estimate the appropriate sensitivity range for cohort data using genotype transmission checks. Parent 1 denotes an observed individual. Cases with no known biological role stay unoriented with respect to mother versus father.

```sh
pgs.py --transmission phase --families "$d/families.tsv" --vcf "$d/statistical.vcf.gz" \
  --map "$d/map.tsv" --switch-rate 1.2 --out "$d/phase"
```

The [phase model](phase.md) uses genotype evidence. The output records each child's copy order in the original VCF, the applied swaps, posterior support and file checksums. The corrected VCF keeps allele dosages fixed. Siblings without observed parents supply dosage contrasts.

**4. Infer local ancestry in corrected haplotype order.** Phase and project in that order to preserve the alignment of genotype and ancestry. The discovery model stays fixed. Projection estimates each target's mixture from their own genotypes. It does not infer a missing parent's ancestry.

```sh
pgs.py --transmission learn project --model "$d/model/model.npz" \
  --vcf "$d/phase/phased.vcf" --map "$d/map.tsv" --out "$d/calls.tsv.gz"
cat "$d/calls.tsv.gz.json"
```

The default requires exact agreement with the training grid. With `--allow-subset`, every target marker must still match chromosome, position, cM, REF and ALT in order. The sidecar JSON counts retained sites by chromosome. Keep this file with the calls. It records SHA-256 digests of the model, VCF, map and calls. Scoring checks the VCF, map and calls when the learned report is present. The Workbench join also verifies the common model digest and settings. Repeat projection after a phase change. A tiny or nonrepresentative overlap can distort transmission contrasts. Compare coverage across family strata, check common intervals and rerun on a shared subset. Use all intended chromosomes together. Subsetting changes the information used for individual mixtures and single-source support. Keep `calls.tsv.gz.samples.tsv` private, as it contains individual estimates.

**5. Score once per child and fit the observed-transmission models.** These commands use the first example's three selected components. In another run use all K names from the model and K−1 axes with one omitted source. `--phase-dir` retains uncertainty from the original orientation instead of treating a swap as certain.

```sh
pgs.py --transmission score --families "$d/families.tsv" --vcf "$d/phase/phased.vcf" \
  --phase-dir "$d/phase" --calls "$d/calls.tsv.gz" --map "$d/map.tsv" \
  --sources C1 C2 C3 --out "$d/score"
pgs.py --transmission fit --scores "$d/score/scores.tsv" --axes C1 C2 \
  --baseline C3 --out "$d/estimates.json"
python run.py learn audit --out "$d"
```

Only the last command needs simulation truth. The ordinary fit and validation report slopes, SEs and confidence limits per **1.0 (100%) substitution** for the omitted source. In the example that source is C3. A family with no ancestry variation has no true transmission information on that axis. Keep single-source individuals in the sample and inspect residual variation, rank and errors in nominally invariant families. Discarding children based on their estimated ancestry can itself select transmissions. Interpret the coefficients using the [estimator assumptions](estimator.md).

## How the learner works

The [implementation](../../../snipar/wfadmix/learn.py) is an exploratory statistical model. It combines a global allele-frequency factorization and a linked hidden Markov model. It uses no external ancestry software. The [separate software benchmark](local_ancestry.md) evaluates labeled FLARE, clustered FLARE and STRUCTURE.

1. **Global initialization and EM.** Let G be a diploid ALT count matrix indexed by site and individual, F the site-by-source ALT frequencies and Q the individual-by-source mixing fractions. The working model is G ~ Binomial(2, F Qᵀ). A randomized low-rank approximation to the centered genotype covariance initializes repeated K-means partitions. At each EM step, expected ALT and REF counts for component k are proportional to Qᵢₖ Fⱼₖ and Qᵢₖ (1−Fⱼₖ), normalized over k separately for each allele. Normalize expected counts to update Q and use half a count of each allele when updating F. Three starts and 25 iterations per start are defaults. Compare more starts and longer runs before application.
2. **Predictive choice of K.** Withhold 20% of individuals from discovery F estimation. Estimate Q for those people on 80% of markers and score the other 20% using the frozen frequencies. Use the highest training likelihood start for each K. Across people compute the mean paired gap from the best validation score and its standard error. Select the smallest K within one such SE of the best. This is a prediction heuristic. Linked validation sites can resemble fitted sites. Also assess alternative splits, region holdouts, K and cohort subsets. Neither the selected count nor the source definitions are guaranteed by this criterion.
3. **Alignment and refinement.** Match restarts via maximum total cosine similarity of marker-centered frequency profiles. Refit the selected model on all unrelated individuals, ordering sources by decreasing average Q. Carry this common ordering over the full genome. Refine emissions once using the linked model's expected haplotype counts from these same discovery individuals. The model file stores frequencies, ordered markers, alleles, map and software format tag. For comparisons between separate models, use independent overlapping anchors or compare aligned frequency profiles, checking for component splits, mergers and poor matches before naming contrasts.
4. **Per-copy decoding.** For a person with newly estimated mixture q, the mosaic model uses q′ = (1−s)q + s/K, where s = 0.25 by default. Shrinkage guards against assigning negligible prior weight to minority tracts when the global estimate lies near a corner. A chromosome starts from q′. Across distance d Morgans a copy keeps its state with probability exp(−gd), otherwise it redraws from q′. The default g = 10 is a working tract parameter. The emission probability for ALT in state k is Fⱼₖ. Scaled forward-backward recursions exploit the shared redraw distribution, requiring O(K) work per site and copy.
5. **Whole-genome single-source model.** With prior mass 0.2, one source drawn uniformly governs both copies on every chromosome. The remaining prior mass goes to the mosaic model. Combine their likelihoods across both copies and all chromosomes in log space. At each marker average their state probabilities using the resulting model weights and emit the most likely state with its support. A high `single_weight` indicates support for the explicit single-source model. The mosaic model can also produce a constant path, so a constant sequence of hard calls is a distinct measurement. The `q_*` columns are plug-in estimates, and `single_*` columns are contributions of the single-source states to the mixture. Neither represents a certified origin. The reported probabilities condition on estimated parameters and working independence assumptions.

Use `--single-prior`, `--shrink` and `--generations` consistently in fit and projection when varying these assumptions. Training holds a discovery dosage matrix and copies of training and validation subsets in memory. It streams the EM arithmetic in blocks of 1,024 sites. Projection uses temporary disk arrays of about 18 bytes per sample-marker before text output. Its forward-state buffer alone uses 8 × markers × batch × K bytes, about 1.0 GB at 400,000 markers, 64 people and five sources. Lower `--batch` if needed. Process related people together, use the same model across batches, and measure disk/RAM on a small full-genome pilot before scaling. No biobank-scale validation has been performed.

## Validation and limits

The [generator](../experiments/learn_demo.py) simulates two 500-marker chromosomes, variable recombination distances, three differentiated sources and modest local dependence from sharing a uniform allele draw in 20% of eligible adjacent pairs. Source allele frequencies have beta dispersion parameter F = 0.20. Roughly half the 180 unrelated discovery people draw a single source. Others draw Dirichlet mixtures. Parental haplotypes redraw ancestry at rate 8 per Morgan. Families include admixed pairs, same-source pairs and parents from different single sources. Meioses switch parental homologues at one crossover per Morgan. Randomized chromosome orientations and independent phase switches are applied **after** transmission. This approximates statistical phasing errors. No sequencing or external phasing engine was simulated.

The outcome has additive effects of +8 and −5 cm per full A and B fraction replacing C, a family intercept, parental ancestry effects and individual residual noise. There are 40 families per design. The [seed 817 audit](../results/learned/audit.json) aligns components to known frequency profiles for evaluation only. The assigned order here happened to be A, B, C. The model was fitted without these identities.

| Design | Children | A replacing C | B replacing C |
|---|---:|---:|---:|
| Generating slopes | — | +8.000 | −5.000 |
| Pooled using true transmissions | 184 | +10.892 (2.147) | −2.720 (2.333) |
| Pooled using inferred transmissions | 184 | +9.976 (2.121) | −1.990 (2.260) |
| Trios | 48 | +9.898 (1.332) | −7.727 (1.848) |
| Duos | 48 | +17.638 (9.539) | +8.991 (7.723) |
| Siblings without parents | 88 | +6.493 (1.187) | −3.753 (1.274) |

Units are simulated cm per 100% substitution, with family-cluster SEs in parentheses. The pooled 95% intervals using inferred transmissions are 5.775 to 14.176 cm for A and −6.465 to 2.485 cm for B, each replacing C. Duo variation is large even using true transmissions. Each row represents one realization. Differences between rows cannot establish systematic bias.

- The [model diagnostics](../results/learned/model.json) favor K = 3 by the one-SE rule. K = 4 had the largest mean validation log likelihood, ahead by only 0.000083 per allele (paired SE 0.000201).
- Among 96,000 child-marker assignments with an observed parent and 185 true within-chromosome switches, 95,044 were resolved. Resolved origin accuracy was 99.962%. After applying all swaps, 99.622% of those 96,000 slots had the first observed parent's allele in slot one. [Scoring diagnostics](../results/learned/score.json) record 1,135 ancestry conflicts among 95,583 assessable child-to-parent transmissions. Ancestry prediction errors remain after accurate phasing.
- The local haplotype accuracy was 94.76% with 1.86 percentage points of global fraction RMSE averaged over samples and sources on the equally spaced marker grid. Among 55 single-source people, 54 had every copy correct. None of 249 mosaics was assigned a constant path. The explicit single-source branch had [weight at least 0.9 for 44 people](../results/learned/projection.json).
- Seed 817 informed the choice of mixture shrinkage and the linked update. The separate [seed 928 selection](../results/learned/seed928_model.json) chose **four** components. The [audit declined a one-to-one comparison](../results/learned/seed928_audit.json). A [fixed K = 3 sensitivity run](../results/learned/seed928_fixed3.json) on those same independent data recovered 94.76% of haplotype labels and pooled slopes of +9.639 (1.848) for A and −4.730 (3.016) for B on the same scale. That sensitivity uses the true source count. It does not validate an automatic discovery rule.

Before interpreting real estimates, examine source stability, alternative phasing, held-out relatives, tract and dosage errors under plausible demographics, the sensitivity of family inclusion and whether LD or reference mismatch creates spurious within-family variation. A discovery panel missing informative source variation may not recover the intended contrasts. The unknown-source and labeled-panel routes should be compared on matched families and a common marker grid.
