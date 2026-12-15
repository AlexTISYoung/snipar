# Parental origin and tract validation

For a genotyped parent, the first question is which child copy was inherited from **that individual**. A separate question is whether the observed parent is the mother or father. The genotype model answers only the first. Unknown roles remain unknown. For siblings without typed parents this pipeline uses diploid fractions, even when the two haplotypes have been distinguished.

## From genotypes to an observed transmission

Use an autosomal, sorted PASS VCF with a complete phased biallelic GT for each family member, a `chrom pos cm` map row per marker, and [local calls](local_ancestry.md) on exactly that phase and build. The [preparation step](workbench.md) screens samples, removes incompatible sites after counting them, and rejects ambiguous phase blocks. `score` requires identical coordinates and order. The LAI TSV lacks alleles, so always use the converter's `--phased` check for FLARE.

1. At each marker, check both assignments of child copies to parents against the observed parental genotypes. A unique possible assignment provides an anchor. For example, a 0|1 child with a 0|0 parent received copy 1 from that parent. A 0|1 child with a 0|1 parent may need the other parent or linked markers. No compatible assignment stops scoring.
2. The [two-state model](../../../snipar/wfadmix/origin.py) tracks which input copy came from parent 1, resetting to equal prior odds at each chromosome. Over d Morgans the swap probability is (1 − exp(−2rd))/2 with r = 0.05 switches per Morgan by default. An informative genotype has likelihood 0.999 in the indicated state and 0.001 in the other. Ambiguous genotypes have equal likelihood. Forward and backward log odds give the marginal posterior. These are working assumptions. They distinguish changes of phase order from recombination within a parent's own gamete. They are not a fitted duoHMM error process.
3. `--joint` uses [SNIPar joint posteriors](joint.md) at validated child-marker matches. It does not multiply two inferences using the same genotypes. In `orientation.tsv`, hap 1 or 2 identifies the VCF slot, hap 0 marks a posterior below the cutoff, and posterior is the larger state probability. A tie always stays unresolved. Rephase first or apply every segment swap to both alleles and ancestry posteriors. In particular, ancestry smoothing cannot establish maternal or paternal identity.
4. The default marker weight is the length of its nearest-marker interval within the first to last retained positions of that chromosome. Endpoints receive half the adjoining interval. The denominator sums covered base pairs, without extrapolation to chromosome ends. `--weighting cm` changes the target to recombination-map coverage. Inspect long gaps, coverage by chromosome, centromeres and differences in mask across families. These weights assign large gaps to neighboring markers. Split or exclude unreliable spans upstream.
5. LAI confidence is the probability of the called source on each copy. A positive `--min-confidence` requires posterior information. Hard calls remain marked NA and are usable at the default zero threshold. The confidence filter applies a common family mask. In duos, unresolved origins are usable for ancestry only if both child labels agree. Otherwise all observed-side contributions for that sibship omit that site, on both parent and gamete. Full child dosage uses the family LAI mask. Trios need no ordering for the child and midparent fit. Their optional transmitted score is blank when its mask differs from the parent's. The default minimum coverage is 95%. Refit at other thresholds and examine ascertainment due to masking.
6. `diagnostics.json` records disagreements with anchors, confident adjacent orientation changes, and transmitted labels absent from both homologs of parent 1. The latter are diagnostic discrepancies, counted before per-family coverage filtering. The pipeline does not rewrite a child's ancestry to fit the parent's. The count of confident adjacent switches misses changes separated by a gap of unresolved sites.

## Measured performance

Run `python run.py validate --example examples/workbench --calls results/lai/workbench_calls.tsv.gz --out runs/phase.json`. The [saved results](../results/phase.json) compare 8,000 observations across 40 offspring and two chromosomes. The original dataset has one orientation per chromosome. The stress test swaps child GT and matching LAI order together once near the middle of every child chromosome. It isolates orientation uncertainty given fixed LAI calls. Each model uses a 0.90 posterior cutoff. The LAI-only comparator treats ancestry labels as if they were alleles, making it sensitive to correlated tract errors.

| Injected switches | Called | Correct among called | Genotype conflicts | Transmitted label accuracy | Exact boundary F1 |
|---|---:|---:|---:|---:|---:|
| Constant GT order | 98.75% | 56.59% | 796 | 81.43% | 0.234 |
| Switching GT model | 92.10% | 99.86% | 0 | 95.36% | 0.416 |
| LAI-only orientation | 82.59% | 79.69% | 209 | 92.64% | 0.363 |
| Switching GT, second parent hidden | 88.49% | 99.84% | 0 | 95.51% | 0.406 |

The switching GT model made 8 transition errors in 7,226 adjacent called pairs. Its Brier score was 0.0182 over **all** sites. Among 508 trio sites resolvable only with the second parent present, masking that parent left 425 confident assignments with no mistakes. With original phase the genotype model assigned all 8,000 correctly. Transmitted tract accuracy still reached only 95.49%, with exact boundary F1 0.446. The boundary metric uses calls on adjacent confident sites for predicted changes and all true changes for recall. It differs from the one-marker tolerance across all haplotypes in the LAI benchmark.

## Scale and validation before deployment

Scoring materializes one chromosome at a time. Memory scales with markers times people and offspring. Use family-disjoint batches with the **same** marker grid, map, panel, model and component key. Concatenate the resulting score rows once, check unique family IDs, and fit jointly. Avoid averaging per-chromosome percentages or per-batch slopes. The long text format is a transparent interchange for a bounded pedigree subset and is expensive at biobank scale.

Before interpreting cohort estimates, mask observed parents in a held-out family set, check accuracy versus posterior and confidence by ancestry and chromosome, and compare switch and boundary rates after any correction. Use the same families for the comparison and track exclusions. The small synthetic example cannot calibrate a real phase model. [duoHMM](https://pmc.ncbi.nlm.nih.gov/articles/PMC3990520/) and [Gnofix](https://doi.org/10.1038/s41467-026-75391-0) use different evidence. Native duoHMM was checked in the PC comparison. Gnofix is reviewed as an alternative, without a new Gnofix performance claim.

## Phase before calling ancestry

When starting with statistically phased genotypes, run the following from the example directory. Set `p` to the prepared family directory and supply the previously trained, common source model. This illustration assumes three components.

```bash
p=runs/learned
pgs.py --transmission phase --vcf "$p/statistical.vcf.gz" --families "$p/families.tsv" \
  --map "$p/map.tsv" --switch-rate 1.2 --out "$p/rephase"
pgs.py --transmission learn project --model "$p/model/model.npz" --vcf "$p/rephase/phased.vcf" \
  --map "$p/map.tsv" --out "$p/recalls.tsv.gz"
pgs.py --transmission score --families "$p/families.tsv" --map "$p/map.tsv" \
  --phase-dir "$p/rephase" --vcf "$p/rephase/phased.vcf" \
  --calls "$p/recalls.tsv.gz" --sources C1 C2 C3 --out "$p/rescore"
```

The 1.2 rate matches this [three-source simulation](learned.md). Calibrate it separately on study data. Set `--joint` at the phase step if using native joint evidence. [Phase](../../../snipar/wfadmix/phase.py) writes a GT-only VCF with the most likely observed-parent copy first, including uncertain assignments. Ties retain the input order. An anchor conflict is reset to probability 0.5. In `rephase/orientation.tsv`, hap indexes the **input** VCF. A zero records uncertainty at the chosen cutoff. The swap flag records the actual change in order. With `--phase-dir`, scoring verifies SHA-256 hashes for the output VCF, map, assignments and ordered pedigree including roles. It reuses the original probabilities in corrected order, allowing a new posterior threshold. The resulting `rescore/orientation.tsv` refers to the **corrected** VCF. For [PC projection](pc.md), use ordinary robust scoring with phased genotypes or a paternal-first haplotype export. The genotype check protects dosage, while external LAI still needs its own phase and allele check.

### Optional software integrity check with Beagle

This small synthetic run checks file handling and preservation of genotype dosage through statistical phasing. It cannot establish a benefit from rephasing or calibrate ancestry effects in a cohort. To replay it, obtain the [Beagle 5.5 jar](https://faculty.washington.edu/browning/beagle/beagle.html) dated 27Feb25.75f. Set BEAGLE_JAR to its path. Run `python -m scripts.statistical_demo --beagle "$BEAGLE_JAR" --out runs/beagle`. The [script](../scripts/statistical_demo.py) strips the original phase, runs Beagle with one thread and seed 5931, checks dosages, then compares calling ancestry before and after pedigree correction. It uses 60 anonymized simulated training donors and 48 target families. It unblinds the simulated source labels and original transmissions only to evaluate the results. The [archived report](../results/statistical/report.json) records the jar hash and all 27,200 dosage checks. Its regression diagnostics use cm per 1.0 (100%) substitution of A for B throughout.
