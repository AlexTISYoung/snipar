# Local ancestry for inheritance analyses

The [chromosome comparison](callers.md) also evaluates [Gnomix](gnomix.md) with preserved copy order, RFMix and two frequency HMM approaches. Compare inherited contrasts directly and validate inferred donor groups before use.

For unknown sources, start with [source discovery](learned.md) and the [batched pipeline](workbench_pipeline.md). This page covers the alternative with labeled references.

**Use phased, per-copy calls with a fixed component key.** For the [All of Us example](workbench.md), fit FLARE on all eligible families to obtain allele-specific posteriors. [CDR v9 release calls](https://support.researchallofus.org/hc/en-us/article_attachments/52660257034132) cover an ancestry-selected subset. Use them in a sensitivity analysis on the same families. When donor labels are only rough proxies, test FLARE's clustered model against the labeled fit. A donor-free linkage model is useful as a small-scale check on component identifiability. An ancestry label describes similarity under a particular model and reference set. It cannot establish maternal or paternal identity.

## Run the family example

The [saved FLARE calls](../results/lai/workbench_calls.tsv.gz) cover the [synthetic Workbench fixture](../examples/workbench/) only. From the examples/wfadmix directory after installing SNIPar from this branch, these commands use the archived calls without external LAI software.

```sh
f=examples/workbench/prepared
pgs.py --transmission score --families "$f/families.tsv" --vcf "$f/phased.vcf" \
  --map "$f/map.tsv" --calls results/lai/workbench_calls.tsv.gz \
  --sources A B --out runs/flare
pgs.py --transmission fit --scores runs/flare/scores.tsv --axes A \
  --baseline B --out runs/flare/fit.json
```

Across 136 synthetic people and 200 markers, FLARE classified 95.81% of the 54,400 haplotype calls correctly. It called 798 ancestry changes versus 1,448 true changes, with boundary F1 of 0.588 within one marker. The global fraction RMSE was 2.70 percentage points. At posterior ≥0.9, 90.08% of individual calls remained, with accuracy 98.56%. These percentages describe individual calls. Requiring confidence across every relative at once can discard much more data.

Using all calls and the default orientation threshold, 41 of 8,000 assessable transmissions had an ancestry label absent from both copies of the observed first parent. The pooled slope from 88 children in 48 families was 7.718 simulated cm per 100% substitution of A for B (cluster SE 2.455, 95% interval 2.780 to 12.657). The generating coefficient was 10. This one realization cannot measure attenuation. The fixture uses deliberately separated allele frequencies and true chromosome phase up to unknown orientation. Neither marker accuracy nor this slope predicts cohort performance.

## Infer and convert calls

To regenerate the toy calls, set `FLARE_JAR` to the vetted executable described below and put Java on PATH.

```sh
mkdir -p runs/lai
d=examples/workbench
awk 'NR>1 {print $1, ".", $3, $2}' "$d/prepared/map.tsv" > runs/lai/plink.map
java -Xmx1g -jar "$FLARE_JAR" gt="$d/prepared/phased.vcf" \
  ref="$d/reference.vcf" ref-panel="$d/reference.tsv" map=runs/lai/plink.map \
  out=runs/lai/toy probs=true nthreads=1 seed=2418 min-mac=0 min-maf=0
pgs.py --transmission lai convert --input runs/lai/toy.anc.vcf.gz \
  --phased "$d/prepared/phased.vcf" --out runs/lai/calls.tsv.gz
```

For real data, use the same genome assembly and strand, normalize variants, remove duplicate positions and harmonize biallelic SNPs by chromosome, position, REF and ALT. Restrict both VCFs and the map to the retained overlap after QC. The reference sample file has two whitespace-separated fields per line (sample ID and panel), no header. Audit counts by source, unexpected overlap or relatedness to targets, and ancestry coverage. FLARE needs complete phased GT and a chromosome-matched PLINK map in cM. The zero MAC and MAF limits above retain the fixed simulation grid. For WGS choose and record filters on real reference counts, initially evaluating the [FLARE defaults](https://github.com/browning-lab/flare#other-optional-parameters). Reconcile any filtered sites across all inputs before scoring.

The [converter](../../../snipar/wfadmix/lai.py) streams FLARE VCF into sorted long TSV with columns `chrom pos sample hap1 hap2 conf1 conf2`. It reads `##ANCESTRY` by integer code and uses AN1/AN2 in GT order with their matching ANP1/ANP2 probabilities. It checks rounded posterior vectors and the maximum-probability label. Retain the original VCF for complete posteriors. `--phased` checks exact allele, sample, coordinate and phased GT agreement. A failed check blocks replacement of the output. Do not mix calls from one phase with a separately rephased child. After a phase change, rerun LAI or carry the identical segment swaps into all call and posterior fields, then repeat the transmission checks.

If a prepared release subset contains only GT, AN1 and AN2, supply `--allow-hard` to preserve confidence as `NA`. If metadata were stripped, use `--labels` with the verified zero-based order from that release. The five-source example below assumes the CDR v9 mapping in the [release report](https://support.researchallofus.org/hc/en-us/article_attachments/52660257034132). Verify the codebook on the original file before subsetting. Leave `--min-confidence` at zero for these hard calls.

```sh
pgs.py --transmission lai convert --input prepared/phased.vcf \
  --allow-hard --labels EAS,AMR,EUR,AFR,SAS --out calls.tsv.gz
```

## Three-source benchmark

The [replicate table](../results/lai/benchmark.tsv) records actual program runs. The [script](../scripts/lai_benchmark.py) simulated two chromosomes with 200 SNPs apiece, spaced 0.2 cM apart, in 72 unrelated diploid targets. At each marker an ancestral frequency uniform on [0.2, 0.8] parameterizes three independent beta draws with concentration (1/F − 1). Each person draws mixing proportions from Dirichlet(0.7, 0.7, 0.7). Both haplotypes independently redraw their source with those weights at chromosome starts and with probability 1 − exp(−10 × 0.002) per interval. Redraws can retain the same source. Conditional on the path, alleles are independent. This removes the background LD and long shared donor haplotypes that copying models can exploit. The sparse design stresses the methods and favors frequency-based models. It cannot rank tools for WGS.

- **Matched** uses F = 0.20 and 30 reference people per source.
- **Small** keeps the same targets and the first four reference people per source.
- **Proxy** keeps the same targets and replaces C donors with a panel drawn from frequencies 0.3 × C + 0.7 × B. The panel remains labeled C in the direct fit.
- **Weak** redraws matched data at F = 0.04. This tests weak differentiation separately from proxy mismatch.

Unlabeled methods receive the correct number of components. A maximum-overlap assignment uses the first 12 people's true paths **only** to name inferred components, with one permutation for both chromosomes. All methods use the remaining 60 people's paths for scoring. Their genotypes participate in model fitting. The direct labeled fit keeps its declared labels. STRUCTURE has no panel, so the matched target run also applies to the small and proxy conditions. Each table entry is the mean of three runs, seeds 2418–2420.

| Scenario | Method | Haplotype accuracy | Worst source recall | Global RMSE (pp) | Boundary F1 | Mean confidence |
|---|---|---:|---:|---:|---:|---:|
| Matched | FLARE labeled | 80.55% | 74.67% | 10.44 | .012 | .941 |
| Matched | FLARE clustered | 88.40% | 85.16% | 6.30 | .101 | .928 |
| Matched | STRUCTURE | 77.53% | 76.03% | 12.36 | .205 | .927 |
| Small | FLARE labeled | 71.24% | 38.64% | 21.28 | .036 | .396 |
| Small | FLARE clustered | 85.85% | 79.43% | 7.52 | .075 | .852 |
| Proxy | FLARE labeled | 64.10% | 12.86% | 28.23 | .005 | .858 |
| Proxy | FLARE clustered | 78.55% | 70.10% | 13.97 | .041 | .883 |
| Weak | FLARE labeled | 63.08% | 49.68% | 21.30 | .011 | .478 |
| Weak | FLARE clustered | 58.50% | 31.39% | 25.13 | .010 | .563 |
| Weak | STRUCTURE | 55.94% | 47.46% | 28.65 | .022 | .652 |

The mean of the per-run minimum recall reveals a source that overall accuracy can hide. Global RMSE compares each individual's source fraction averaged over markers and copies to truth, pooled across people and sources. The TSV uses fractions and adds diploid marker dosage RMSE on the 0–2 scale. Boundary F1 pairs changes one-to-one within one marker on the same chromosome and copy, ignoring source names. Mean confidence averages support for the called label. Empty high-confidence accuracy means no call reached 0.9.

Three practical cautions follow.

1. In the proxy condition, labeled FLARE's mean confidence was 0.858 despite accuracy of 0.641. Clustering helped there but lost accuracy in weakly differentiated data. Population labels and model confidence alone cannot validate transmission contrasts.
2. Labeled FLARE recovered only about 31 changes per matched replicate against 424 true changes. Its estimated generations parameter averaged 0.86 with a simulated redraw rate of 10 per Morgan. Check estimated map scale and tract lengths, and evaluate held-out breakpoints in addition to aggregate accuracy.
3. In matched seed 2420, one global assignment gave STRUCTURE 47.94% accuracy. The two chromosomes favored different permutations on the 12 calibration people. With those separate permutations accuracy rose to 92.58%. The TSV retains both measures for diagnosis. In real data, lock a common key on independent anchor samples or align copying/allele-frequency profiles to fixed sources and check stability across chromosomes, replicates and K. Flag weak, split or merged assignments. Without credible anchors, report anonymous components and withhold named contrasts.

## Software choices and scale

| Software | Inputs, components and output | Practical implications |
|---|---|---|
| [FLARE](https://github.com/browning-lab/flare) and [donor clustering](https://github.com/browning-lab/flare#creating-a-model-file-via-clustering) | Labeled phased panels, phased targets and map. Standard fit uses panel names. The second mode fits K latent groups to window copying profiles and re-estimates the relationships to donors. Both emit per-copy calls and optional posteriors. | Reuse the same trained model and codebook on all chromosomes and family batches with `em=false`. Donor clustering still requires panels. |
| [STRUCTURE linkage](https://pmc.ncbi.nlm.nih.gov/articles/PMC1462648/) | With map distances and phased targets, learn K linked assignments and frequencies without donors. SITEBYSITE provides per-copy posterior support. | Jointly fit chromosomes with resets, align independent chains, inspect convergence and prior sensitivity. The [authors discuss scale limits](https://web.stanford.edu/group/pritchardlab/structure_software/release_versions/v2.3.4/html/GWA.html). |
| [MOSAIC](https://academic.oup.com/genetics/article/212/3/869/5931232) | A two-layer copying model learns multiple latent sources and their relationships to grouped donors. It returns local ancestry probabilities and ancestry-informed phase. | Compare on subsets when sources lack close surrogates. Align by donor profiles and recheck phase against the pedigree. |
| [RFMix v2](https://github.com/slowkoni/rfmix/blob/master/MANUAL.md) | Phased reference labels and targets, map, multiclass forests and conditional random field. Per-copy MSP segments and FB marginals. | Fix the panel key and verify output order. Record EM settings, window size, license and posterior calibration. |
| [Gnomix and Gnofix](https://www.nature.com/articles/s41467-026-75391-0) | Supervised window classification and smoothing for multiple sources, with per-copy probabilities. Gnofix swaps segments using ancestry evidence. | Reuse trained classifiers on the matched variant grid. In an alternative phase arm, check whether swaps contradict informative transmissions. Same-source stretches cannot orient the pair this way. |
| [Recomb-Mix](https://github.com/ucfcbb/Recomb-Mix) | Labeled reference graph, phased targets and map, with multiclass per-haplotype segment output. | Evaluate on small panels. Treat segment labels as hard calls unless an independently validated confidence estimate is available. |
| [ELAI](https://github.com/haplotype/ELAI/blob/main/elai-manual.tex) and [phase-free comparisons](https://pmc.ncbi.nlm.nih.gov/articles/PMC12341942/) | ELAI's labeled training mode supports multiple sources with phased haplotypes or diploid inputs. Diploid posteriors/dosages support sensitivity to phase error. | Unordered ancestry counts can check sibling and trio dosage. A duo's parent-specific transmission still needs orientation evidence. |

The earlier small examples ran FLARE and STRUCTURE. The [whole-chromosome comparison](callers.md) ran FLARE, RFMix and Gnomix with Gnofix disabled, alongside both native models. [Browning et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9943733/) reported a 35-minute FLARE analysis of a simulated 40 cM segment for 10,000 targets and three panels of 50,000 each, using 20 threads. In a separate chromosome 20 comparison, MOSAIC exceeded 384 GB with ≥1,000 donors per source and RFMix exceeded 48 hours with 10,000 per source. These results depend on density, software version, hardware and model settings. For planning, pilot one representative chromosome and measure peak RAM, CPU, disk and throughput on the target platform. At 100,000 subjects and one million sites, even two single-byte labels per site require 200 GB uncompressed. Five float32 posteriors per haplotype need another 4 TB. Use family-preserving batches and compact archives. WFAdmix's text adapter is intended for selected pedigrees. The scorer materializes one chromosome at a time.

## Reproduce the external runs

Install WFAdmix in an isolated environment and obtain the following files from their maintainers. Verify SHA-256 before use. The URLs can change contents. The local FLARE runs used 0.6.1, build 49250163f (5 December 2026), with Java 21.0.13.1. Re-running the saved example only requires the core dependencies.

| File | SHA-256 |
|---|---|
| [flare.jar](https://faculty.washington.edu/browning/flare.jar) | `1d8a37e57a4f6f81331806a016e4e691efa93fc2a8a4db097c4cd67e1c0fb31d` |
| [create_model_file.py](https://raw.githubusercontent.com/browning-lab/flare/master/create_model_file.py) | `e7a04a1116abbf6cc29e7b554b8e66037a87593f24168e01ed51dcc7a27783f3` |
| [STRUCTURE kernel source](https://web.stanford.edu/group/pritchardlab/structure_software/release_versions/v2.3.4/structure_kernel_source.tar.gz) | `f2b72b9189a514f53e921bbdc1aa3dbaca7ac34a8467af1f972c7e4fc9c0bb37` |
| [Linkage patch](https://web.stanford.edu/group/pritchardlab/structure_software/release_versions/v2.3.4/html/structure-linkagemodel-patch.c) | `8523df702fed91506120c8ac7a8b1f8f9dcd46e61f804f345c243924b3a09ea3` |

Use a clean tools directory containing these downloads. Apply the [authors' fix](https://web.stanford.edu/group/pritchardlab/structure_software/release_versions/v2.3.4/html/known_issues.html) by compiling the replacement file in place of structure.c. The run here used Zig 0.13.0 as the C compiler on macOS arm64. From the examples/wfadmix directory, with `TOOLS` pointing to the downloads, run

```sh
(
  cd "$TOOLS" &&
  tar -xzf structure_kernel_source.tar.gz &&
  cd structure_kernel_src &&
  cc -O2 -fcommon -I. ../structure-linkagemodel-patch.c params.c datain.c \
     output.c ran.c mymath.c -lm -o structure
)
python -m pip install scikit-learn==1.7.2
python scripts/lai_benchmark.py --jar "$TOOLS/flare.jar" \
  --cluster-script "$TOOLS/create_model_file.py" \
  --structure "$TOOLS/structure_kernel_src/structure" --out runs/lai-benchmark
```

The benchmark used Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1 and scikit-learn 1.7.2. Omit the clustering or STRUCTURE flags to run a subset. With `--replicates 0` only the family fixture runs. FLARE gets one thread, a 1 GiB heap ceiling, seed per replicate and the default EM fit. Clustering uses 2 cM windows to obtain enough markers per window and seeds NumPy before the authors' Gaussian mixture fit. STRUCTURE uses one linkage chain per data set with 250 burn-in iterations (50 initial admixture iterations) and 300 retained iterations. These deliberately short fits do not establish convergence. The TSV reports wall seconds for executable calls including process startup, excluding input generation, conversion and scoring. Timings vary across systems. No participant data, external binaries or reference genomes are bundled.
