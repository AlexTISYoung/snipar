Robust GWAS with phased family genotypes
========================================

The packaged chromosome 1 tutorial has 8,014 genotyped people, 6,000
phenotypes and 1,000 markers with known simulated direct effects.
The observed-only command uses both genotyped parents for 1,496 offspring,
the genotyped sibship for 3,036 others, and transmission from the only
genotyped parent for 482 offspring without a genotyped sibling (234 fathers
and 248 mothers). Of the 3,036 offspring in the sibling analysis,
1,036 have one genotyped parent and 2,000 have neither parent genotyped.
All family counts refer to offspring with phenotypes.

Two analysis routes
-------------------

The observed-only command infers the parental transmission in isolated duos
using the genetic map. The imputation-based command obtains a parental file
from phased sibling IBD inference and imputation, then fits the robust GWAS
using that file. Both use the same phased genotypes, quantitative phenotype
and sibling plus residual variance model. Variance components are fitted
separately to each selected cohort. Starting in the bundled
``snipar/example/example_data`` directory, run:

.. code-block:: sh

   gwas.py phenotype.txt --bgen chr_1 --pedigree pedigree.txt --robust \
       --map genetic_map.txt --threads 2 --cpus 1 --out observed
   family.py --bgen chr_@ --chr_range 1 --pedigree pedigree.txt --impute \
       --map genetic_map.txt --threads 2 --out family_@
   gwas.py phenotype.txt --bgen chr_1 --imp family_1 --robust \
       --threads 2 --cpus 1 --out imputed

The benchmark matches variant IDs and effect alleles to ``chr_1.bim`` before
comparing estimated direct effects with the first column of
``phenotype.effects.txt``. The regression slope is the coefficient of true
effect in a regression of estimated effect on true effect with an intercept.
Coverage is the fraction of marker-wise 95% intervals containing the true
effect. The reported slope SE is the ordinary regression SE across sites.
These estimates describe a single simulated phenotype and chromosome.

Agreement and accuracy
----------------------

Both routes used the same 5,014 offspring and returned a finite DGE at
all 1,000 sites. The across-site correlation between their estimates was
0.942. The imputation-based estimator had a 1.4% smaller mean SE and a
3.7% smaller RMSE. The new route recovered a slope closer to one. The
empirical interval coverage of 92.6% and 94.2% was below 95% for both
routes in this replicate.

.. csv-table::
   :header: Cohort,Route,People,Finite SNPs,Slope (SE),Mean error,Mean SE,RMSE,95% coverage

   All,Observed,5014,1000,1.021 (0.039),-0.00011,0.02317,0.02472,92.6%
   All,Imputed,5014,1000,1.071 (0.038),-0.00053,0.02285,0.02381,94.2%
   Mixed background,Observed,3978,1000,0.999 (0.044),0.00036,0.02591,0.02770,93.4%
   Mixed background,Imputed,3978,1000,1.047 (0.043),-0.00015,0.02540,0.02705,93.1%

The mixed background excludes the 1,036 offspring with one typed parent
and a typed sibling. Adding those families reduced mean SE from 0.02591
to 0.02317 on the observed-only route and from 0.02540 to 0.02285 on the
imputation route. The across-site correlation was 0.968 on the background
cohort. The comparison includes the extra information imputation can
recover about the missing parent and the difference between the two
estimators' marker-specific designs.

.. csv-table:: Observed-only GWAS restricted to each family type
   :header: Typed relatives,People,Finite SNPs,Slope (SE),Mean error,Mean SE,RMSE,95% coverage

   Both parents,1496,1000,0.990 (0.068),-0.00054,0.04016,0.04271,93.1%
   Siblings and one parent,1036,1000,1.099 (0.090),-0.00180,0.05135,0.05635,91.8%
   Siblings only,2000,1000,0.991 (0.060),0.00074,0.03502,0.03741,93.9%
   One parent only,482,1000,1.234 (0.204),0.00435,0.12636,0.12797,94.9%

The existing imputation-based robust command requires four identifiable
allele-observation groups per marker. None of the four family types alone
returned a finite imputation-based estimate. The sibling-only cohort
produced 1,000 missing estimates. The other three single-type analyses
stopped while constructing the required sibling design. Per-type
correlations and imputation-based accuracy measures are consequently
undefined. The mixed background provides a comparison on shared,
estimable markers after removal of the one-parent sibling families.

Runtimes and memory
-------------------

With one GWAS worker and two threads on an arm64 Mac (Python 3.12.16),
observed-only BGEN took 2.43 seconds from startup to summary statistics.
Starting from the same genotypes, the imputation-based route took 8.25
seconds, the median of the three paired sums of stage times. When the
parental genotype file is already available, its GWAS took 2.62 seconds.

.. csv-table::
   :header: Command and input,Median wall time (s),Median peak RSS (MiB)

   Observed-only GWAS (BGEN and pedigree),2.43,400
   Observed-only GWAS (VCF and pedigree),2.76,389
   Observed-only GWAS (BGEN and KING with ages and sexes),2.45,399
   Sibling IBD and parental imputation (BGEN and pedigree),5.65,502
   GWAS with existing imputed parental genotypes,2.62,369

The observed-only effect estimates and SEs matched exactly across the VCF,
BGEN and KING analyses. The `machine-readable results
<results/observed_robust_gwas.json>`_ contain the three timings for each
stage and the complete comparison statistics.

Reproduction
------------

From an installed checkout run:

.. code-block:: sh

   python benchmarks/profile_observed_robust_gwas.py --output /tmp/snipar-robust-gwas

The script creates a writable copy of the tutorial BGEN, generates the
family keep lists, runs both routes, and saves logs, effect estimates and
JSON under the output directory. Each main timing is the median of three
complete CLI subprocesses after one warm-up per workload. The family stage
runs fresh sibling IBD inference, posterior output and imputation on every
pass with NumPy seed 1202; the script checks beta and SE arrays against
the warm-up on every subsequent trial. The final parental file supplies
all imputation-based subgroup runs. The script repeats observed-only GWAS with the phased VCF and with
pedigrees reconstructed from ``--king king.kin0 --agesex agesex.txt``.
It also runs each robust estimator on identical family-type subsets.

Whole chromosome 9 in 2,048 two-child families
----------------------------------------------

We reused the 24,000-marker chromosome 9 storage benchmark generated from the
haplotypes of 503 European 1000 Genomes participants. Both parents were hidden
in 1,024 sibships. The remaining families had a typed father (512) or mother
(512). All 4,096 children had a phenotype. This design tests the precision cost
of using sibling differences throughout when sibling IBD could recover more
parental information. Every child contributes to the sibling stratum in the
observed-only fit.

At rs150986694, the conditional phenotype mean increased by 0.20 units per
offspring T allele and by 0.25 units per observed parental T allele, centered
among offspring with a genotyped parent.
Independent shared-family and individual Gaussian terms had variances 0.3 and
0.7, respectively. We supplied these variance components to both fits. The
two estimates at that marker were 0.109 (SE 0.042) for observed-only GWAS
and 0.128 (SE 0.038) with imputation. With the same genotypes and the
conditional mean phenotype, they were 0.20000 and 0.20016. With fixed GLS
weights, these last values give the conditional expectations over repeated
phenotype draws. Linkage disequilibrium with the causal marker affects
marginal associations elsewhere on the chromosome.

Both methods estimated all 24,000 SNPs. Their allele-aligned direct-effect
estimates had correlation 0.780. Mean SE was 0.05005 for observed-only GWAS
and 0.04562 with imputation. The median ratio of imputed to observed-only
sampling variances was 0.830, so sibling differences retained 83% of the
estimated information at the median SNP.

In the one-parent sibships, the hard-state imputation recorded all four
parental alleles in a median of 50.0% of families per SNP (range 47.3–53.1%).
Within each of six MAF intervals, we compared the bottom and top quartiles of
this recovery fraction, including ties. Pooling the intervals gave median
recovery fractions of 48.9% and 51.5%. Median observed-only to imputed SE
ratios across all families were 1.100 and 1.094, respectively. The small
variation in recovery across these SNPs limits what this comparison can say
about its contribution to the overall precision difference.

Single-worker, single-thread elapsed times from CLI startup through output
were 7.07 seconds for observed-only GWAS and 24.18 seconds using the
existing allele-count HDF5. Both used warm compilation caches on arm64 macOS.
Earlier four-thread measurements on the full input recorded 38.25 seconds
for phased sibling IBD and 34.71 seconds for imputation including writing
(median of three imputation runs). These preprocessing times are separate
from the GWAS comparison.

Prepare the chromosome 9 data and fixed-seed IBD/posterior outputs following
the `storage benchmark <IMPUTATION_STORAGE.rst>`_. Use the following commands
from the installed checkout to create the compatible parental file and run
the comparison. The phenotype seed is 473902 and the genotype seed is 20261202.

.. code-block:: sh

   family.py --impute --bgen simulated/observed_9 --pedigree simulated/pedigree.txt \
       --map simulated/map.txt --chrom 9 --ibd-input simulated/fixed_@.ibd \
       --ibd-posterior simulated/fixed_@.ibd.posterior.hdf5 \
       --parent-origin simulated/fixed_@.ibd.origin.hdf5 --chunks 24 --threads 4 \
       --imputation-encoding allele-count --out simulated/allele_@
   python benchmarks/compare_observed_robust_chr9.py --data simulated \
       --output chromosome9_gwas --target-count 24000 --seed 473902

The `chromosome 9 results <results/observed_robust_chr9.json>`_ include
input checksums and the MAF-stratified recovery comparison. The script
also writes one row per SNP with aligned estimates, SEs and recovery.
