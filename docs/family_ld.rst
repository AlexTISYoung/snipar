Direct-effect heritability and genetic correlation
==================================================

``family_ld.py`` uses observed relatives to estimate how direct effects on one
autosome contribute to the marginal direct-effect estimates at its SNPs. A
reference can be reused across traits analyzed with SNIPar's robust
observed-family GWAS. All commands work with quantitative traits on the scale
of the supplied summary statistics.

Follow the :ref:`worked two-trait tutorial <family_ld_tutorial>` to run these
commands on downloadable simulated families and inspect the expected results.
The :ref:`biobank walkthrough <family_ld_biobank>` takes native height and BMI
GWAS files through a timed pilot and an analysis of all 22 autosomes.

Single-cohort analyses
----------------------

Generate the reference and estimate heritability in one command::

    family_ld.py h2 --bed 'observed/chr@' --pedigree pedigree.txt \
        --sumstats 'trait_a/chr@.sumstats.hdf5' --keep probands.txt \
        --phenotype-variances 1.35 --write-cache 'ref/chr@.npz' --out trait_a.json

Reuse the reference to estimate the correlation of two sets of direct effects::

    family_ld.py rg --cache 'ref/chr@.npz' \
        --trait1 'trait_a/chr@.sumstats.hdf5' --trait2 'trait_b/chr@.sumstats.gz' \
        --phenotype-variances 1.35 0.82 --out trait_ab.json

Either fitting command also accepts genotypes directly. To compute just the
reference, for example from phased genotypes and inferred relationships, run::

    family_ld.py score --bgen 'observed/chr@' --king relatives.kin0 --agesex agesex.txt \
        --grm related.seg --sparse_thresh 0.05 --out 'ref/chr@.npz'

The same observed PLINK BED, BGEN and diploid VCF inputs and pedigree or KING
options as ``gwas.py`` are available. Use ``--vcf`` for phased or unphased
VCF. PED fields are FID, IID, FATHER_ID and MOTHER_ID. KING FS and PO
relationships use a companion table with IID, age and sex (M/F). For phased
duos, use the same :ref:`--map <common_genetic_map>` as the observed GWAS.
Omit it in both commands for the bundled GRCh38 deCODE map. ``--keep`` takes
one eligible proband IID per line. Other genotyped members of the same
family still supply parental dosages or the sibship mean. Select probands
representative of those tested for the traits. In the absence of a keep
list, all eligible relatives can contribute.

Summary HDF5 input uses the ``direct`` entry of ``estimate_cols`` with its
allele, estimate and standard error arrays. Native plain or gzip text needs
``chromosome SNP pos A1 A2 direct_Beta direct_SE``. Each regression matches
variant ID, chromosome, physical position and allele pair to the reference.
It reverses signed effects for swapped alleles. Provide alleles on the same
genome build and strand. The JSON reports how many input variants matched,
the regression sample size, and the size of the background marker panel.

Reference construction
----------------------

Trio rows use the offspring allele dosage minus half the sum of the two
parental dosages. Other full sibships use each eligible offspring's dosage
minus the mean over its genotyped full sibship. Isolated phased duos use the
observed-parent transmitted allele from the SNIPar duo HMM minus half that
parent's genotype. An isolated unphased duo has no observable single-parent
transmission and contributes no row. The sibling contrast also applies to
one-parent sibships for which the robust GWAS can exploit additional joint
sibling and parental transmissions. Missing contrasts receive their
conditional Mendelian mean of zero. ``--max-missing`` limits their frequency
at each marker (default 0.10). The default proband MAF cutoff is 0.01.

Let :math:`D_{hj}` denote the column of these contrasts at SNP :math:`j`
in reference group :math:`h`. The transfer to a background SNP :math:`k` is
:math:`T_{hjk}=D_{hj}^{T}D_{hk}/(D_{hj}^{T}D_{hj})`. The split-reference
score at :math:`j` sums :math:`T_{Ajk}T_{Bjk}/s_k^2` over retained variants
on its chromosome. Chromosomes are processed separately. :math:`s_k` is
the pooled empirical offspring dosage SD among eligible reference probands.
A common external scale file can override it. Treating effect variances as
inversely proportional to :math:`s_k^2` defines the effect model.
Strong departures from this relationship can change the fitted slope.

The default ``--reference-mode split`` groups genotyped relatives and
shared pedigree parents, and optionally joins connected families using KING
IBD ``--grm`` or GCTA ``--grmgz`` edges above ``--sparse_thresh``. Reference
halves balance the number of informative probands by connected component.
Only the reference computation uses this partition. A full-sample GWAS can
use its sparse GRM across all families. This reference omits the GWAS-specific
precision matrix, covariate projection and trait-specific observation pattern.
Differences in weighting or ancestry composition can therefore bias its scores.
The split requires two informative components. If relatedness connects all
families, ``--reference-mode pooled`` uses squared transfer estimated from the
entire genotype reference. This alternative includes positive finite-reference
squared sampling noise. A free intercept may absorb some of it, depending on
its relationship with the predictor. Quantify the difference where both modes
are feasible.

By default 256 shared Rademacher probes give an unbiased stochastic estimate
of the empirical chromosome score. ``--probes``, ``--column-block`` and
``--probe-block`` control precision and working memory.
``--tmpdir`` sets the disk location for one chromosome of float32 contrasts,
approximately four bytes per proband per prefilter marker. The time scales
linearly in the numbers of contrast rows, reference SNPs and probes. An
optional ``--exact`` calculation costs quadratic time in chromosome marker
count. ``--probe-iv`` in the fitting command uses independent interleaved
probe groups to correct dilution caused by finite probe count. A small or
nonpositive cross-probe predictor covariance signals weak identification.
Increasing the probe count reduces this Monte Carlo error. Finite-family
reference error and mismatch with GWAS weighting remain.

Reading the estimates
---------------------

For traits :math:`t,u`, the response is :math:`Z_{jt}Z_{ju}` and the
predictor is :math:`L_j/(M\,SE_{jt}SE_{ju})`, where :math:`M` counts all
reference background SNPs across the supplied chromosomes. Trait pairs
use shared regression SNPs. The fitted slopes ``v1``, ``v2`` and ``v12``
are effect variance and covariance parameters under the chosen scales.
The intercept for each moment is free, including the cross-trait intercept
that captures a constant component of correlated sampling noise with
overlapping samples. A reference representative of both traits is needed
when their analyzed subsets differ.

The ``seg_factor`` is the mean over background SNPs of estimated offspring
segregation variance divided by :math:`s_k^2`. Sibling residuals are
corrected by the sibship-size factor :math:`n/(n-1)`. Isolated duos estimate
one parental contribution and that variance is doubled, assuming exchangeable
parental contributions. Multiplying the fitted slopes by this factor gives
``seg_variance1``, ``seg_variance2`` and ``seg_covariance`` under the random
effects model. ``seg_h2_1`` and ``seg_h2_2`` divide by the specified
phenotype variances. For example, use 1 for a phenotype standardized to
unit variance in the target sample. If omitted, SNIPar's fitted phenotype
variance is taken from the HDF5 null-model components or reconstructed from
the rounded text effective sample sizes. This denominator can differ from
the marginal variance of the original phenotype. Supply the target variance
explicitly to define that denominator.

``rg`` divides the covariance slope by the geometric mean of the marginal
slopes. It can fall outside the conventional correlation bounds in finite
samples. A nonpositive marginal variance yields JSON ``null`` for the ratio.
An unavailable standard error also yields ``null``. The delete-autosome
jackknife holds the reference, probe seed, background size and conversion
factor fixed. Single-chromosome input defaults to up to 20 contiguous
equal-count blocks. ``--blocks`` sets an alternative count. These standard
errors exclude reference estimation and phenotype-scale uncertainty.

.. _family_ld_meta:

Combining cohorts
-----------------

Each cohort can compute its own reference and share signed sketches without
sharing individual genotypes. For example, MCPS, All of Us, Our Future Health
and UK Biobank can each run the following with its own genotypes and pedigree::

    family_ld.py score --vcf 'observed/chr@.vcf.gz' --pedigree pedigree.txt \
        --scale-file common_scales.tsv --save-projections --probes 512 --seed 31 \
        --out 'ref/chr@.npz'

The common whitespace-delimited table has ``CHR SNP A1 A2 SCALE`` columns
and an optional ``POS`` column. Specify a common causal variant panel,
positive scales, coordinate build, reference mode, seed and probe count.
Estimate the scales once for the scientific target. Each cohort must have the
declared panel after QC. Test effects may be missing in particular cohorts.
The reference sorts variants by position and ID, orients alleles
lexicographically and records a digest of the variants and scales.
The signed per-half projections preserve the cross-cohort LD terms needed
for the meta-analysis. Scalar LD scores discard these terms.

Run ``family_ld.py meta --manifest cohorts.json --out meta.json``. Here is
a minimal two-cohort, two-trait manifest for one chromosome. Add a cache
entry and the corresponding summary files for each autosome, and a cohort
entry and target weight for every contributing cohort::

    {
      "target_weights": [0.6, 0.4],
      "phenotype_variances": [1.35, 0.82],
      "cohorts": [
        {"name":"MCPS", "caches":{"1":"mcps/ref/chr1.npz"},
         "sumstats":[["mcps/a/chr1.sumstats.gz"], ["mcps/b/chr1.sumstats.gz"]]},
        {"name":"All of Us", "caches":{"1":"aou/ref/chr1.npz"},
         "sumstats":[["aou/a/chr1.sumstats.gz"], ["aou/b/chr1.sumstats.gz"]]}
      ]
    }

Paths are relative to the JSON file. Use one explicit file list per phenotype
in the same order in every cohort, and a common set of autosome keys for
``caches``. Use a single nested file list per cohort for a one-trait analysis.
Define the target population with nonnegative ``target_weights`` summing to
one in cohort order. ``phenotype_variances`` gives one positive target
variance per trait in its GWAS units. Omitting the variances requests
segregation (co)variances and the genetic correlation alone. Ratios require
compatible phenotype definitions and measurement units across cohorts.

The default ``--combine both`` returns two analyses.

* The top-level ``estimate`` pools aligned allelic effects with per-SNP,
  per-trait precision weights. A shared set of underlying per-allele effects is
  assumed. The signed projections supply the cross-cohort terms for this
  regression. ``--combine signed`` selects this mode alone. For overlap
  between cohorts, ``sampling_correlations`` takes a list of positive-definite
  cohort-by-cohort correlation matrices with unit diagonal, one matrix per
  phenotype. Independent cohorts within each phenotype are the default.
  A known ``cross_trait_sampling_correlation`` matrix can be supplied with
  rows in trait 1 cohort order and columns in trait 2 cohort order. This
  subtracts the expected cross-trait sampling term before the intercept fit.
  The default leaves correlated cross-trait noise to the fitted intercept.
* The ``cohort_first`` result fits a separate set of slopes and intercepts to
  each cohort's diagonal LD scores. It multiplies each slope by the cohort's
  segregation factor and averages these (co)variances with the target
  weights. It then forms heritability and correlation from these pooled
  components. This defines a mixture of within-cohort segregation covariances
  and allows cohort-specific effects. It omits covariance from differences
  in cohort means. ``by_cohort`` reports the individual fitted components
  and marker counts. A positive-weight cohort with an unidentified component
  leaves the corresponding mixture quantity unidentified. The
  ``--combine cohort`` mode can use scalar LD caches created without
  ``--save-projections``, including exact caches. It checks the common causal
  panel, effect scales and reference mode, and permits cohort-specific
  probe counts or seeds.

The chromosome jackknife deletes the same autosome across every cohort,
including when recomputing the cohort-first ratios. At least three autosomal
caches are required for a meta-analysis jackknife standard error. Uncertainty
conditions on the genotype references, target weights and externally
specified phenotype variances or sampling correlations.
