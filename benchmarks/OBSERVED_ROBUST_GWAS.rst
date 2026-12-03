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

The observed-only command uses the genetic map to infer transmissions from
each typed parent in isolated duos and one-parent sibships. In a sibship,
the joint regression uses offspring dosage, typed-parent dosage and the
mean allele transmitted by the untyped parent. That mean requires calls
for the proband and at least one genotyped full sibling. When the joint
design is unavailable, the estimator uses the sibling and parental
transmission contrasts that can be fitted at the marker.
The imputation-based command obtains a parental file
from phased sibling IBD inference and imputation, then fits the robust GWAS
using that file. Both use the same phased genotypes, quantitative phenotype
and sibling plus residual variance model. Variance components are fitted
separately to each selected cohort. Starting in the bundled
``snipar/example/example_data`` directory, run:

.. code-block:: sh

   gwas.py phenotype.txt --bgen chr_1 --pedigree pedigree.txt \
       --map genetic_map.txt --threads 2 --cpus 1 --out observed
   family.py --bgen chr_@ --chr_range 1 --pedigree pedigree.txt --impute \
       --map genetic_map.txt --threads 2 --out family_@
   gwas.py phenotype.txt --bgen chr_1 --imp family_1 --robust \
       --threads 2 --cpus 1 --out imputed

The first command uses the joint robust model by default with phased input
and no imputation file. Adding ``--robust`` gives the same estimates. With
an imputation file, the final command explicitly requests the robust estimator.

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
0.945. The imputation-based estimator had a 0.4% smaller mean SE and a
2.3% smaller RMSE. The observed-only route recovered a slope closer to one.
Empirical interval coverage of 93.0% and 94.2% was below 95% for both
routes in this replicate.

In the phased tutorial BGEN, all 482,000 isolated-duo offspring–marker
observations had a called transmission. All 1,036,000 one-parent
sibship offspring–marker observations met the joint regression's
requirement for calls in the proband and at least one sibling.

.. csv-table::
   :header: Cohort,Route,People,Finite SNPs,Slope (SE),Mean error,Mean SE,RMSE,95% coverage

   All,Observed,5014,1000,1.023 (0.039),0.00009,0.02293,0.02437,93.0%
   All,Imputed,5014,1000,1.071 (0.038),-0.00053,0.02285,0.02381,94.2%
   Mixed background,Observed,3978,1000,0.999 (0.044),0.00036,0.02591,0.02770,93.4%
   Mixed background,Imputed,3978,1000,1.047 (0.043),-0.00015,0.02540,0.02705,93.1%

The mixed background excludes the 1,036 offspring with one typed parent
and a typed sibling. Adding those families reduced mean SE from 0.02591
to 0.02293 on the observed-only route and from 0.02540 to 0.02285 on the
imputation route. The across-site correlation was 0.968 on the background
cohort. The comparison includes the extra information imputation can
recover about the missing parent and the difference between the two
estimators' marker-specific designs.

.. csv-table:: Observed-only GWAS restricted to each family type
   :header: Typed relatives,People,Finite SNPs,Slope (SE),Mean error,Mean SE,RMSE,95% coverage

   Both parents,1496,1000,0.990 (0.068),-0.00054,0.04016,0.04271,93.1%
   Siblings and one parent,1036,1000,1.098 (0.084),-0.00078,0.04909,0.05280,92.4%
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
observed-only BGEN took 2.71 seconds from startup to summary statistics.
Starting from the same genotypes, the imputation-based route took 8.44
seconds, the median of the three paired sums of stage times. When the
parental genotype file is already available, its GWAS took 2.95 seconds.

.. csv-table::
   :header: Command and input,Median wall time (s),Median peak RSS (MiB)

   Observed-only GWAS (BGEN and pedigree),2.71,468
   Observed-only GWAS (VCF and pedigree),2.74,459
   Observed-only GWAS (BGEN and KING with ages and sexes),2.62,474
   Sibling IBD and parental imputation (BGEN and pedigree),5.60,541
   GWAS with existing imputed parental genotypes,2.95,395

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

Sibling-only baseline on chromosome 9
-------------------------------------

We reused the 24,000-marker chromosome 9 storage benchmark generated from the
haplotypes of 503 European 1000 Genomes participants. Both parents were hidden
in 1,024 sibships. The remaining families had a typed father (512) or mother
(512). All 4,096 children had a phenotype. This design tests the precision cost
of using sibling differences throughout when sibling IBD could recover more
parental information. This archived baseline uses ``--no-sibling-transmissions``
so every child contributes solely to the sibling stratum. The overlapping
analysis below uses the same genotypes and phenotype.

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


Adding parental transmissions to the sibling regression
-------------------------------------------------------

Among the 2,048 offspring with one genotyped parent, the flanking
markers and parent–child genotypes identified the transmitted parental
allele in 49,062,381 of 49,152,000 child–marker observations (99.82%).
For heterozygous parents, the call rate was 15,818,543 of 15,837,864
(99.88%). There were 677 confidently called heterozygous-parent
transmissions at the median SNP. The 2,048 offspring with neither parent
genotyped contribute sibling information alone. We compared the original
sibling-only analysis, the covariance-weighted combination of sibling and
transmission regressions, the joint haplotype regression and the existing
imputation-based robust estimator on the same genotypes, map and phenotype.
All four fits used the supplied family and residual variance components
of 0.3 and 0.7.

For each one-parent sib pair with two confident origin assignments at a
marker, the joint regression includes offspring dosage, typed-parent
dosage and the mean allele transmitted by the other parent across the
two siblings. Paternal and maternal designs are fitted separately. The
overlap estimator uses the sibling regression and a separate typed-parent
transmission regression on those same individuals, then combines DGE
estimates with their sampling covariance. For incomplete joint calls
the default retains available sibling and typed-parent contrasts at that
marker.

We define information at a marker as the reciprocal of the squared DGE SE.
The reported proportion of the gap closed is the difference in summed
information between a method and the sibling-only fit, divided by the
difference between the imputed and sibling-only fits. All three sums use
the same markers. Sites in LD each enter this descriptive comparison of
marker-wise precision. The per-SNP table also gives the fraction of
one-parent families with four recovered parental alleles and the number
of callable transmissions.

.. csv-table:: Precision across all 4,096 offspring and all 24,000 markers
   :header: Robust estimator,Mean SE,Information relative to sibling only,Information relative to imputed,Gap closed

   Sibling only,0.05005,1.000,0.830,0.0%
   Covariance-weighted overlap,0.04871,1.055,0.876,27.0%
   Joint haplotype regression,0.04703,1.132,0.940,64.6%
   Imputation based,0.04562,1.205,1.000,100.0%

The joint regression recovered 64.6% of the additional precision available
with imputation. Its median SE was 6.0% below the sibling-only SE, 3.45%
below the overlap SE, and 3.15% above the imputation-based SE. All 24,000
markers gained information relative to sibling-only regression; 1.70% had a
smaller SE than the imputation-based estimator.

.. csv-table:: Causal marker rs150986694 (T allele; true direct effect 0.20)
   :header: Estimator,DGE,SE,DGE with conditional mean phenotype

   Sibling only,0.10911,0.04212,0.20000
   Covariance-weighted overlap,0.12948,0.04105,0.19917
   Joint haplotype regression,0.12532,0.03960,0.20000
   Imputation based,0.12815,0.03837,0.20016

As a negative control, we kept only the causal marker in the BGEN, so neither
child's inherited copy could be anchored by flanking data. Both
transmission-enabled analyses reverted to the sibling estimate and SE
at this marker. The conditional-mean comparison above used the full
chromosome for both transmission-enabled estimators.

Restricting both observed analyses to the 1,024 families with a genotyped
parent isolates the change in the families that supply these transmissions.
All 24,000 sites remained estimable in this subset. Relative to the sibling
regression on the same 2,048 offspring, summed information increased by
13.5% under the overlap method and by 26.2% under the joint method.
Mean SE was 0.07044, 0.06608 and 0.06270, respectively.

Across six MAF bins, the joint model closed between 64.4% and 65.3% of
the gap. Within each bin we also grouped SNPs by the number of callable
transmissions from heterozygous parents, retaining ties at the quartile
thresholds. Pooling the bottom and top quartiles across bins gave 62.1%
and 67.1% of the gap closed, respectively. The corresponding bottom and
top quartiles of imputed four-allele recovery gave 63.9% and 65.4%.
Joint calls were available at 48,977,010 of 49,152,000 one-parent
child–marker observations (99.64%), including 2,038 of 2,048 at the
causal marker.

Whole-chromosome GWAS took 6.98 seconds for sibling-only, 20.97 seconds
for overlap, 29.25 seconds for the joint model, and 24.79 seconds for
the imputation-based model using existing parental genotypes. These were
single timed invocations including process startup, input and output, on
arm64 macOS with one worker and one thread. The 38.25-second sibling
IBD and 34.71-second imputation measurements above describe the separate
four-thread preprocessing needed to create the parental file.

To rerun all four fits, use the chromosome 9 inputs prepared above.
The optional ``--previous`` argument checks all 24,000 sibling-only and
imputed SNP estimates and SEs against the original per-marker results.

.. code-block:: sh

   python benchmarks/compare_overlapping_robust_chr9.py --data simulated \
       --previous chromosome9_gwas/chr9_comparison.tsv.gz --output chromosome9_joint

The program writes ``chr9_robust_models.tsv.gz`` with effect alleles,
estimates, SEs, and transmission diagnostics, plus
``chr9_robust_models.json`` with the estimates for the conditional-mean
phenotype, timings and MAF-stratified comparisons. The ``causal_DGE``
column is the simulated structural effect. Markers in LD with the causal
site can have a nonzero marginal association. The `four-model results
<results/chr9_robust_models.json>`_ include input checksums and the
precision changes in each MAF bin.

Repeated-phenotype check of sampling covariance
-----------------------------------------------

At rs150986694 we independently constructed the family covariance and
the weights applied to the phenotypes by each identifiable contrast.
We held the chromosome-wide origin calls fixed and drew 10,000 null
phenotypes with family and individual variances 0.30 and 0.70.
The joint regression reported an SE of 0.03960, with empirical SD
0.03993 and 94.84% coverage for its nominal 95% interval. For the
separate overlapping contrasts, using their covariance gave an SE
of 0.04105, empirical SD 0.04153 and coverage of 94.87%. Giving the
same separate estimates inverse-variance weights under an independence
assumption gave an SE of 0.03581, empirical SD 0.04232 and coverage
of 90.09%. These calculations condition on this marker, its origin
calls and the supplied variance components.

.. code-block:: sh

   python benchmarks/check_sibship_contrast_covariance.py --data simulated \
       --out chromosome9_joint/chr9_sibship_contrast_covariance.json

The machine-readable results in `the calibration report <results/chr9_sibship_contrast_covariance.json>`_
include the component correlations, combination weights and exact
sampling standard deviations for the fixed genotype designs.
