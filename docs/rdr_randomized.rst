.. _rdr_randomized:

Randomized GRDR from genotypes or saved SNP matrices
====================================================

Use ``snipar-rdr snp-rhe`` for a single phenotype. Stream the genotypes
directly or use ``--matrices`` to repeat analyses on a panel prepared by
``snp-grm``. Both routes use the same randomized equations, exact family
entries and fitted genomic sampling SEs.

For 0/1 outcomes the program uses the same :doc:`liability conversion <rdr_binary>`
as ``snp-fit``. Sibling entries needed for the conversion
are available exactly. Each probe group repeats the conversion when
estimating numerical uncertainty. See ``liability_numerical_se`` and
``liability_numerical_covariance.tsv`` as well as ``liability_se``.

With genotype input, ``snipar-rdr snp-rhe`` uses two fit scans by default. The first scan
estimates heritability and fits the genomic covariance. The second
computes sampling SEs for the requested SNP sums and any joint total.
A :ref:`temporary LD cache <rdr_ld_cache>` lets both scans reuse the resolved
transmissions. Without caching, automatic inference runs on each fit scan. For a quick
one-scan check, use ``--working-se``. This keeps the point estimates and
numerical SEs and uses a fixed sibling correlation of 0.2 for sampling
SEs. The older ``--fitted-component-se`` spelling remains valid.

.. _rdr_randomized_matrices:

Build once and fit more phenotypes
----------------------------------

For a dense panel, build the offspring relationship matrix K and the
segregation matrix Q once. Save the whole directory, including the
offspring IDs, pedigree, exclusions and bin definitions. Keep it in the
approved environment for individual-level data.

.. code-block:: bash

   snipar-rdr snp-grm --bgen 'genotypes/chr@' --pedigree pedigree.txt \
     --min_maf 0.01 --out common_matrices

   snipar-rdr snp-rhe --matrices common_matrices \
     --phenotypes height.txt --pheno height_std --between-only --out height_saved

   snipar-rdr snp-rhe --matrices common_matrices \
     --phenotypes bmi.txt --pheno bmi_std --between-only --out bmi_saved

For these phased BGENs, ``snp-grm`` assigns parental origin automatically.
Use a matching ``--map`` at construction if the bundled GRCh38 map is
unsuitable. Supply marker filters, bins, weights and phase options only to
``snp-grm``. Rebuild when those choices or the genotyped reference roster
change. The ``--matrices`` argument takes the directory from ``snp-grm``.
A diploid GRM alone lacks Q. A separate ``--grm`` is for joint IBD analysis.

The fit uses the saved pedigree. Optionally repeat ``--pedigree`` to verify
it. Phenotype missingness, ``--keep`` and covariates can differ across fits.
GRDR matches IDs, selects the measured submatrices and retains the original
sibling references, including unmeasured genotyped siblings. Give each fit
a new output directory. The same bin sums, joint IBD options, seeds and
numerical diagnostics apply as with genotype input.

The first matrix pass computes the equations and the fitted covariance.
The second applies K and Q to the new vectors needed for the sampling SE.
Neither pass reads genotypes or reruns duoHMM. ``fit.json`` reports
``marker_scans`` of zero and ``matrix_passes`` of two (one for
``--working-se``). ``manifest.json`` distinguishes the source variant count
from the zero variants read in the fit. Small rounding differences from a
direct genotype run can arise from float32 storage. ``snp-fit --matrices``
uses the same bundle for the :doc:`exact response calculation <rdr_snp>`.

Start with a common array
-------------------------

For a single common SNP panel use the phased genotypes, pedigree and
phenotype from the robust family GWAS. Here the input contains height
residuals standardized to variance one among the eligible offspring.
The analysis includes autosomal SNPs passing QC at 1% MAF or higher.

.. code-block:: bash

   snipar-rdr snp-rhe --bgen 'genotypes/chr@' --pedigree pedigree.txt \
     --phenotypes height.txt --pheno height_std --min_maf 0.01 \
     --between-only --out height_grdr

This example uses the bundled GRCh38 deCODE map. If the GWAS used a
custom map, supply the same :ref:`--map <common_genetic_map>` here.
For phased BGEN and VCF, the robust GWAS duoHMM
assigns parental origin automatically. See :ref:`rdr_phased_bgen`.
With unphased BED (``--bed array``) a lone duo needs a separate phased
scaffold. The between-family score retains sibling contrasts across
families. It omits the additional within-sibship SNP distance equation,
which can be sensitive to ancestry-dependent residual variances.

Read ``h2`` and ``fitted_se`` for ``snp_sum`` in ``fitted_components.tsv``.
In ``estimates.tsv``, check ``numerical_se`` for that row against the
sampling SE. The fitted SE uses the genomic covariance and needs no
pedigree deletions. The default of 128 random vectors controls numerical
precision. ``--common-bins`` selects a named sum when partitioning the SNP
panel. A single unpartitioned panel needs no additional label.

For comparison with :doc:`family_ld`, match people, phenotype units and
the retained background panel. On a unit-variance residual use
``--phenotype-variances 1`` with the direct-effect summaries. The
``v1`` slope is an approximate comparator. The default marker scales
differ (empirical offspring dosage SD in family LD and allele-variance
weights with a centered kernel in GRDR). ``seg_h2_1`` multiplies the
slope by ``seg_factor`` on this scale. Report that quantity separately.
The genome-wide family LD SE uses its own delete-autosome jackknife.

Repeat with the corresponding phased, directly measured variants, the
child's parental-origin intervals and an IBD design to get paired estimates.

.. code-block:: bash

   snipar-rdr snp-rhe --vcf chr1.vcf.gz chr2.vcf.gz \
     --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --origins origins.tsv --map chromosomes.map --mask mask.tsv \
     --phenotypes phenotype.tsv --pheno height --covariates age male \
     --design design.sqlite --grm diploid.npz --also-snp-only \
     --common-bins common --probes 128 --seed 814 \
     --ibd-anchor joint12-native \
     --component-se-probes 128 --out pilot_joint

This two-chromosome example requires the IBD calls, mask, origins and genetic
map for exactly those chromosomes. Restrict every input together for a pilot.
Use the full autosomal panel for genome-wide estimates. A reduced panel changes
which variants or segments can explain the trait. The existing genotype quality
filters and ``--study-ld``, ``--family-ld``, ``--maf-ld``, ``--maf-breaks``, ``--reference-weights`` and
``--phase-vcf`` or ``--phase-bgen`` options have the same meaning as in ``snp-grm``. Name the
disjoint groups to sum with ``--rare-bins`` and ``--common-bins``. For a
heterogeneous cohort in which residual variance could track marker distances,
use ``--between-only`` for the marker equations. The joint analysis retains
the within-sibship IBD contribution. See :doc:`rdr_snp` for adjustment of
marker distances and residual variance in the exact analysis. With raw
genotypes, either ``--study-ld`` or ``--family-ld`` adds one annotation scan.
The ``marker_scans`` count of three for fitted SEs includes annotation and
both fit scans. For VCF input with a successful cache this means one pass
over the VCF records and two reads from scratch. Saved matrix input needs
no annotation scan.

Read the pilot
--------------

* ``manifest.json`` records the variants and available parental transmissions.
  ``fit.json`` records the roster size, response, conditioning, seed, probe
  groups and covariance matrices. In a joint run, the default
  ``--ibd-anchor joint12-native`` carries the phenotype's pooled GRDR
  score into the marker fit, including the :ref:`converged nine
  <rdr_converged_nine>` when available. Its quadratic form is checked against the
  pooled estimate. Use ``--ibd-anchor joint12`` to reproduce the fixed
  pilot score in earlier comparisons.
* ``estimates.tsv`` includes a signed estimate, a working sampling SE and
  ``numerical_se`` for each reported quantity. For an array, read ``common_snp``
  conditional on residual IBD, ``snp_only`` from the reduced model, and
  ``total`` from the joint model. The fitted components sum to the total.
* ``working_covariance.tsv`` includes estimation of the phenotype denominator
  under the Gaussian sibling working covariance. These pilot intervals can
  be poorly calibrated for individual marker bins. The fitted genomic SEs
  below are useful for component inference. Confirm unstable estimates
  using the full matrix calculation with ``snp-fit``.
* By default, read ``fitted_components.tsv``,
  ``fitted_covariance.tsv`` and ``fitted_correlation.tsv``. These include the
  joint total when IBD is present. ``trace_mcse`` estimates numerical
  uncertainty of the reported sampling SE conditional on the fitted model.
  With ``--fitted-score-weights``, an additional table compares weights
  for overidentified equations. Its coefficients have additional
  numerical uncertainty. Check them with independent seeds.
* ``numerical_covariance.tsv`` describes the integration error conditional
  on the observed data. The software recomputes small systems leaving out
  groups of independent probe vectors. Every participant remains in every
  system. The numerical SE estimates the random variation between seeds.
  It does not measure sampling variability or protect against model bias.

For example, a numerical SE of 0.003 and a sampling SE of 0.060 give a ratio
of 0.05. If the errors were independent and centered, this integration error
would add about 0.25% to the variance. Use an independent seed to check
stability and increase ``--probes`` if necessary. Use at least 16 probes.
A warning at 0.1 is a practical diagnostic. An unstable or
nearly singular response merits comparison with the exact equations even
if no warning appears. If the measured sample has at most 1,024 people and
the number of probes is at least the sample size, the CLI automatically
uses an exact basis for that set of products. Increasing the number of probes fourfold should
roughly halve the numerical SE in a well-conditioned fit.

What is randomized?
-------------------

For a marker bin let :math:`K=XX^T/m` and :math:`Q=ZZ^T/m`, where :math:`X`
and :math:`Z` contain the standardized genotype and observed transmission of
each measured offspring. Let :math:`M` set all entries within families and
between excluded family pairs to zero. Write :math:`P` for the covariate
residual projector and :math:`L=W^{-1/2}` for the working family whitening
matrix. The between-family equation has kernel
:math:`A=W^{-1} M(Q) W^{-1}`. Because the mask covers complete family
blocks, whitening preserves its zero entries. The response to any covariance
kernel :math:`K_b` can therefore be computed from

.. math::

   \mathrm{tr}(A P K_b P)
   = \langle L M(Q) L, L M(P K_b P) L\rangle_F
   \simeq \frac{1}{B}\sum_{j=1}^B
        [L M(Q) L r_j]^T [L M(P K_b P) L r_j].

The columns :math:`r_j` have independent signs. The identity in expectation
uses :math:`E(r_jr_j^T)=I`. Using the same columns for all bins preserves
their shared numerical variation. Multiplication by :math:`K` uses
:math:`X(X^T v)/m` on successive marker blocks. Rare carrier products
include the centering correction. The algorithm uses the actual observed
transmission, including fractions arising from sibling means.

Exact calculations include observed phenotype products, covariate actions,
the normalization of each kernel, all family-block entries, sibling marker
distances, nuisance equations and the IBD score applied to its own kernel.
For the IBD score applied to a marker kernel, the family-block trace is added
back exactly. For pairs of between-family scores the working overlap uses
the same random vectors and exact low-rank covariate corrections. The
individual trace estimators are unbiased over probes. A solution that
inverts a random response matrix can have finite-probe bias.

Fitted covariance in two scans
------------------------------

A second set of vectors estimates the inner products of the projected
genetic, residual and sibship kernels, keeping all family blocks exact.
The projected phenotype products are exact. These quantities give the
nonnegative least squares covariance fit. Let V be the fitted covariance
on the standardized phenotype scale and let each B denote a combination
of projected scores including the common denominator correction.

The first pass also applies every kernel and score to independent sign
vectors v. After the fit, linear combinations give Vv and each Bv. The
second pass supplies the two further multiplications in

.. math::

    2 E_v[(V B_i v)^T (B_j V v)] = 2 \mathrm{tr}(B_i V B_j V).

Both genotype scans must see identical marker features and order. The code checks
the counts and a checksum. With stored input it reuses the same read-only
matrices. It uses ``--component-se-probes`` (default 128)
to size this independent calculation and ``--component-se-seed`` to seed
it and the covariance fit. Repeat with both seeds changed to include
uncertainty in fitting V. This method estimates Gaussian sampling SEs
conditional on the chosen model and score combinations. It does not use
pedigree deletions. A fit near a boundary can be sensitive to numerical
error.

Planning resources
------------------

One stored K and Q pair needs :math:`8N^2` bytes per bin for N genotyped
offspring (9.8 GB for 35,000). The fit uses memory-mapped files, checks
symmetry and finite entries on the measured roster and multiplies bounded
row slabs by the probe vectors. After construction this work depends on
the measured sample size, bins and probes, independently of SNP count.

With genotype input the marker work is approximately proportional to the number of people times
the number of markers times the number of probes, plus the exact family
products. The main marker accumulators contain two arrays per bin with one
row per measured offspring and one column per probe, plus covariate columns.
In the two-scan fit each bin also retains actions on the additional probe
sets. For the second scan we check for linear dependencies among the requested
score combinations. A pivoted QR decomposition identifies a subset with
the same span. We reconstruct the other products on every probe. For
example, with independent between-family equations for the bins and one
IBD score, the two marker-only sums can often be recovered from the joint
rare, common and total products. If the reconstruction is unstable the
software computes all the products.
These products are accumulated in double precision. ``snipar-rdr plan``
estimates the size of the marker accumulators in both modes.
Reducing ``--block-size`` saves
memory in the genotype reader. The randomized joint run keeps diploid IBD
in compressed sparse row format. It rereads the nonzero signed scores from
the design to apply the IBD equation to vectors. This saves one dense
offspring matrix (9.73 GB for 34,878 measured offspring). The response of
the IBD equation to its own matrix, its working variance, covariate
corrections and within-family entries are evaluated exactly. Each further
application costs a read of the signed pair table, so use local storage.
The sibling-contrast eigensystem and complete-trio equations still use
dense matrices. The cost of diploid IBD depends on the observed number of
nonzero entries, which can be large at short segment thresholds.

The trace calculation builds on `Wu and Sankararaman (2018)
<https://doi.org/10.1093/bioinformatics/bty253>`_. The family exclusions,
transmission scores and projected response are specific to GRDR.
