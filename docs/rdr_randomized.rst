.. _rdr_randomized:

Marker estimation without stored SNP matrices
==============================================

For 0/1 outcomes the program uses the same :doc:`liability conversion <rdr_binary>`
as the stored-matrix analysis. Sibling entries needed for the conversion
are available exactly. Each probe group repeats the conversion when
estimating numerical uncertainty. See ``liability_numerical_se`` and
``liability_numerical_covariance.tsv`` as well as ``liability_se``.

Use ``snipar-rdr snp-rhe`` to check a marker analysis quickly on a defined
phenotype roster. The default reads the genotype blocks once. With
``--fitted-component-se`` a second scan gives sampling intervals using the
fitted genomic covariance. Both fits keep the marker matrices implicit. For many
traits, reusable matrices can be faster. See :doc:`rdr_snp` for the exact
response calculation and its additional adjustment options.

Start with a common array
-------------------------

The command accepts PLINK BED, VCF or :ref:`phased BGEN <rdr_phased_bgen>`.
For BGEN, replace ``--bfile array`` with ``--bgen 'panel/chr@.bgen'``.
Here ``array`` is a PLINK BED prefix. Keep all the genotyped siblings in the
pedigree, including those with missing phenotypes. Use the measured
offspring's ID, trait and covariates in the phenotype file. A single observed
parent supplies a centered transmission where its child copy is known.
Without parental phase information a lone duo supplies no marker deviation.

.. code-block:: bash

   snipar-rdr snp-rhe --bfile array --pedigree pedigree.tsv \
     --phenotypes phenotype.tsv --trait height --covariates age male \
     --common-bins common --probes 128 --seed 814 --out pilot_array

Repeat with the corresponding phased, directly measured variants, the
child's parental-origin intervals and an IBD design to get paired estimates.

.. code-block:: bash

   snipar-rdr snp-rhe --vcf chr1.vcf.gz chr2.vcf.gz \
     --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --origins origins.tsv --map chromosomes.map --mask mask.tsv \
     --phenotypes phenotype.tsv --trait height --covariates age male \
     --design design.sqlite --grm diploid.npz --also-snp-only \
     --common-bins common --probes 128 --seed 814 \
     --ibd-anchor joint12-native --fitted-component-se \
     --component-se-probes 128 --out pilot_joint

This two-chromosome example requires the IBD calls, mask, origins and genetic
map for exactly those chromosomes. Restrict every input together for a pilot.
Use the full autosomal panel for genome-wide estimates. A reduced panel changes
which variants or segments can explain the trait. The existing genotype quality
filters and ``--maf-ld``, ``--maf-breaks``, ``--reference-weights`` and
``--phase-vcf`` or ``--phase-bgen`` options have the same meaning as in ``snp-grm``. Name the
disjoint groups to sum with ``--rare-bins`` and ``--common-bins``. For a
heterogeneous cohort in which residual variance could track marker distances,
use ``--between-only`` for the marker equations. The joint analysis retains
the within-sibship IBD contribution. See :doc:`rdr_snp` for adjustment of
marker distances and residual variance in the exact analysis.

Read the pilot
--------------

* ``manifest.json`` records the variants and available parental transmissions.
  ``fit.json`` records the roster size, response, conditioning, seed, probe
  groups and covariance matrices. In a joint run, the default
  ``--ibd-anchor joint12-native`` carries the phenotype's original GRDR
  score into the marker fit. Its quadratic form is checked against the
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
* With ``--fitted-component-se``, read ``fitted_components.tsv``,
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

The first scan also applies every kernel and score to independent sign
vectors v. After the fit, linear combinations give Vv and each Bv. Reopening
the same input files once permits the two further multiplications in

.. math::

    2 E_v[(V B_i v)^T (B_j V v)] = 2 \mathrm{tr}(B_i V B_j V).

Both scans must see identical marker features and order. The code checks
the counts and a checksum. It uses ``--component-se-probes`` (default 128)
to size this independent calculation and ``--component-se-seed`` to seed
it and the covariance fit. Repeat with both seeds changed to include
uncertainty in fitting V. This method estimates Gaussian sampling SEs
conditional on the chosen model and score combinations. It does not use
pedigree deletions. A fit near a boundary can be sensitive to numerical
error.

Planning resources
------------------

The marker work is approximately proportional to the number of people times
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
