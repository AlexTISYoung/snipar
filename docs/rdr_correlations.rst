.. _rdr_correlations:

Segregation genetic covariance and correlation
==============================================

If a child inherits more alleles increasing height than would be expected
from their parents, do the same transmissions tend to increase their body
mass index? To study this question, fit the two marker variances and their
covariance on the same measured offspring. Use ``snipar-rdr snp-rg`` with a
stored :doc:`marker panel <rdr_snp>`. For an analysis starting from robust
GWAS summary statistics, see the separate :doc:`family_ld` method.

For pairs involving a 0/1 trait, see :doc:`rdr_binary`. Set
``--population-prevalences`` when appropriate. Use
``snp-rg-report --liability`` to pool converted signed coefficients
under a separate analysis code.

Run a small example
-------------------

Start from the :download:`simulated family LD example <examples/family_ld_example.zip>`.
Download the :download:`run script <examples/rdr_pair_tutorial.sh>` into
the same directory as the zip file. From an environment with the current
SNIPar installed, run the following.

.. code-block:: bash

   unzip family_ld_example.zip
   cd family_ld_example
   bash ../rdr_pair_tutorial.sh

The script prepares a wide phenotype table, separates two disjoint sets of
360 simulated sibships, analyzes each locally and then combines the study
estimates. Within each set two siblings per family have both measurements.
The example uses 864 chromosome-20 SNPs. It uses an inclusion threshold of
zero to reproduce this small preselected panel. Set study-specific quality
and frequency thresholds in a real study.

The local commands in each directory are

.. literalinclude:: examples/rdr_pair_tutorial.sh
   :language: bash
   :start-after: # LOCAL
   :end-before: # END LOCAL

Both fits use exact traces on 720 people. Check these approximate results
in ``grdr/cohort_a/fit/correlations.tsv`` and the corresponding file for B.

.. list-table::
   :header-rows: 1
   :widths: 24 19 18 21 18

   * - Sample
     - Covariance
     - SE
     - Correlation
     - SE
   * - A
     - 0.609
     - 0.104
     - 0.818
     - 0.092
   * - B
     - 0.271
     - 0.106
     - 0.414
     - 0.131
   * - GLS
     - 0.451
     - 0.074
     - 0.658
     - 0.076

The last row is from ``grdr/combined/pooled.tsv``. The test of a common
vector gives Q of about 8.86 on 3 degrees of freedom (P = 0.031).
Inspect the separate results before interpreting the combined estimate.
These numbers show how to read the output. One short chromosome in two
small samples does not establish accuracy or relative power.

For comparison the script uses the *existing* robust family GWAS files in
each directory with a family LD reference from that sample. The LD method
fits a regression with intercept, using the association statistics, their
SEs and transfer of direct effects between markers. GRDR fits the
individual-level covariance using the observed transmission matrix. Even
on the same SNPs the estimates can differ. If a deleted block gives a
nonpositive variance the family LD ratio SE can be missing. Look at the
three signed estimates in ``ld.json``.

Plan the analysis
-----------------

Use a tab-separated phenotype file with an ``id`` column, a column per trait
and columns for the shared covariates. The program adds an intercept.
Use ``NA`` for missing values. Code the two traits consistently across
studies. Check that all phenotype and covariate columns are numeric.
Retain genotyped siblings with missing measurements in the *pedigree*
because their alleles can be informative.

.. code-block:: bash

   snipar-rdr screen --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --phenotypes traits.tsv --covariates age sex --min-n 5000 --out screen
   snipar-rdr plan --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --phenotypes traits.tsv --traits education bmi --covariates age sex \
     --trait-pairs --sib-correlation 0.30 --effective-markers 55000 \
     --rg-model 0.082 0.202 -0.08 -0.12 --out planning.json

``--trait-pairs`` counts measurements in the intersection for each pair
of traits. The optional ``--rg-model`` takes the two assumed marker
variance fractions, genetic correlation and phenotype correlation, in
that order. They must imply a valid residual covariance. The same model
is used for all requested pairs. Make separate plans for different
assumptions. The marker count here is illustrative. Use an effective
count reflecting the null precision of the marker score in the study.
A count of typed SNPs is generally much too large.

In ``trait_pairs`` inspect the roster counts and ``projections``. The
console prints the scenario with complete parental origin. It can be
optimistic when only a fraction of one-parent transmissions are available.
The calculation matches the null between-family information to a model of
independent Gaussian rows. Its finite-signal correction uses the specified
genetic and phenotypic covariance. It ignores within-pair distance scores,
treats the phenotype scales as known and assumes homogeneous marker
effects. ``weak_denominator`` means at least one assumed variance is
less than 1.96 projected SEs from zero. The linearized SE can still be
computed in this case, although the observed correlation can be undefined.

Fit all pairs or select them
-----------------------------

Build the matrix bundle once, using the same pedigree and genotype calls
for all traits. In a phased analysis, include each available typed-parent
transmission as described in :doc:`rdr_snp`. An unphased PLINK panel alone
cannot orient a singleton duo.

.. code-block:: bash

   snipar-rdr snp-grm --bfile chip --pedigree pedigree.tsv \
     --min-maf 0.05 --min-call-rate 0.99 --out chip.matrices
   snipar-rdr snp-rg --matrices chip.matrices --phenotypes traits.tsv \
     --traits education bmi cognition height --covariates age sex \
     --checkpoint-dir local/restart --out marker_pairs

* Omit ``--traits`` to analyze all columns except ``id`` and the
  named covariates. Remove numeric metadata first, or specify the traits.
* To run all screened pairs, replace the trait list with
  ``--pairs screen/pairs.tsv``. The site example in
  ``examples/rdr_meta/run_panel.py`` also fits both single-trait analyses
  sequentially and runs the correlation analysis once. Use each trait's
  own eligible roster for its primary heritability. The two variance
  estimates in a correlation refer to the common roster.
* Use ``--pairs pairs.tsv`` in place of ``--traits`` to analyze just the
  requested pairs. Use a tab-separated header ``trait1`` and ``trait2``,
  followed by one pair per line. Each unordered pair can occur once.
* The default uses all complete observations of the pair and covariates.
  Identical participant sets share the response matrix, projected marker
  operations and trace calculations. A separate covariance is fitted for
  each pair. With all measurements complete, 14 traits give 91 estimates
  in one pass through the estimating equations.
* ``--complete-cases`` uses only people measured on all selected traits.
  This can be much faster, but changes the population when a measure is
  available only in a subgroup. The matrix of estimates can be indefinite
  under either choice. Across pairs even the diagonal estimates can change.
* A pair with insufficient observations or a constant adjusted phenotype
  is recorded in ``omitted.tsv``. Use ``--strict`` to stop instead.
  Collinearity and unidentified models are errors.
* Use a new ``--out`` directory. For a long job, ``--checkpoint-dir``
  saves completed roster results locally. To resume after interruption,
  repeat the command. One streaming checksum pass reads all input files,
  including the matrices. A change to an input, analysis option or GRDR
  source prevents reuse. You can lower the two workspace budgets.
  Keep restart files in the analysis environment. The program never
  copies them into the result directory.

For heterogeneous residuals, a sibling's genetic distance to another
sibling can be associated with the residual variance of the family.
Use ``--between-only`` to omit the within-sibship **marker distances**.
The genotypes of siblings still enter between-family scores. If an IBD
equation is included, it retains the sibling IBD comparison. An alternative
is to include pre-transmission family-background variables in both
``--covariates`` and ``--variance-covariates``. These must be constant in
a measured sibship. With group indicators omit a reference level.

Understand the three products
------------------------------

For genetic deviations :math:`d_a` from the conditional parental expectation
on trait :math:`a`, the diploid genetic covariance is

.. math::

    G_{ab}=2\,E_f\{\operatorname{Cov}(d_a,d_b\mid\text{parental genomes})\}.
    \qquad r_{\rm seg}=G_{12}/\sqrt{G_{11}G_{22}}.

One child has half this segregation covariance. The factor of two cancels
from the correlation. The :doc:`family LD analysis <family_ld>` uses the
one-child scale for its ``seg_variance`` fields. A marker equation estimates
the projection on the specified genetic kernel. Its correlation equals the
segregation correlation if all three genetic coefficients are recovered up
to a common positive factor. Different tagging of trait-specific variants,
LD-dependent effects or effects varying among families can break this
condition. Assortative mating can also make the correlation of population
genetic values differ from the segregation correlation.

For a common symmetric score matrix :math:`A`, the three fitted genetic
products are the upper triangle of :math:`Y^T A Y`. The same matrix
must act on both traits. For example, fitting a phenotype-specific score
separately to their sum and difference can yield inconsistent products.
The marker equations use fixed working weights to set :math:`A`.
For SEs the program fits a separate positive semidefinite two-trait
covariance for each kernel. The estimated genetic coefficients themselves
can be negative. Both pairings in the Gaussian fourth moment and the
sampling covariance of the adjusted phenotype variances enter the SEs.

If both the diploid IBD matrix and the design are available, supply them
together. To estimate the marker contribution conditional on IBD, run

.. code-block:: bash

   snipar-rdr snp-rg --matrices chip.matrices --phenotypes traits.tsv \
     --traits education bmi --covariates age sex \
     --design design.sqlite --grm diploid.npz --target snp_sum --out joint_pairs

The IBD equation here uses the common fixed pilot. The single-trait
``snp-fit`` default uses a phenotype-specific IBD equation. The following
choices determine which contrast of the fitted coefficients is returned.

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Target
     - Interpretation
   * - ``snp_sum``
     - All marker bins, conditional on residual IBD when supplied.
   * - ``snp:BIN``
     - One named marker bin, conditional on every other included kernel.
   * - ``total``
     - All marker coefficients plus residual IBD. Requires an IBD equation.
   * - ``residual_ibd``
     - The IBD coefficient remaining after fitting the marker components.
   * - ``marker_only``
     - Matched reduced marker equations. Requires both types of input and
       retains IBD in the working covariance for SEs.
   * - ``ibd_only``
     - Matched fixed IBD equation using the full covariance for SEs.
       Requires both inputs. Use ``joint12`` for the primary single-trait fit.

Read the output
---------------

* ``correlations.tsv`` contains the number of people, families and measured
  sibling pairs. ``v1, g12, v2`` use the original trait units.
  ``vp1, vp2`` are the adjusted phenotypic variances. ``rp`` is the
  correlation of the adjusted phenotypes.
* ``h2_1, c12, h2_2`` are the signed estimates on the two adjusted SD
  scales. For example, ``c12 = g12 / sqrt(vp1 * vp2)``.
  The SEs and ``cov_h1_c, cov_h1_h2, cov_c_h2`` give the full 3 by 3
  sampling covariance for this pair. They do not describe dependence
  between different trait pairs.
* ``rg`` and ``se_rg`` are the ratio and local delta-method SE. The
  ratio is blank for a nonpositive genetic variance. The program retains
  estimates outside the unit interval. Check ``weak``, ``status`` and
  the signed covariance before interpreting any ratio.
* ``delta_low, delta_high`` are the unbounded normal interval.
  ``joint_low, joint_high`` project a Bonferroni rectangle for the three
  genetic products onto the correlation. This more conservative set
  can span the entire range even when the delta interval is narrow.
  ``empty_joint_set`` means the simultaneous rectangle did not include
  a feasible model. These intervals are pointwise over trait pairs.
* ``qc.json`` lists the analysis choices, kernel responses, weights and
  roster calculations. It contains no individual-level rows.
  Check for nearly dependent kernels and examine omissions.

The point estimates solve the specified equations. The trace calculation
affects their SEs. By default, rosters with up to 256 participants use
exact traces. Larger rosters use 256 shared probes. A fixed
``--trace-probes`` value overrides this choice. Compare ``half_se_c12``
and ``half_se_rg`` with the SEs using all probes. Increase the probe count
and repeat with an independent ``--seed`` if they differ materially.
``--trace-probes 0`` evaluates the traces using a tiled identity basis.
This can take substantially longer. ``--tile-mib`` and ``--probe-buffer-mib``
override separate workspaces sized automatically from memory and family size,
usually up to 512 MiB each. They exclude
the stored arrays, the optional IBD fit, fixed effects and operating system
overheads.

Prepare a site report
----------------------

Each study can run the
`local study scripts <https://github.com/AlexTISYoung/snipar/tree/development/audit-performance/examples/rdr_meta>`_
or use this command after reviewing the estimates. Define a tab-separated
mapping with columns ``local`` and ``trait``. Provide the local phenotype
column and an agreed public code on each row.

.. code-block:: bash

   printf 'local\ttrait\neducation\tEA\nbmi\tBMI\n' > codes.tsv
   snipar-rdr snp-rg-report --fit joint_pairs --names codes.tsv \
     --cohort STUDY --analysis chip-ibd-v1 --scope genome --out review

Use ``--plan counts.json --scope inventory`` in place of ``--fit joint_pairs
--scope genome`` after running ``plan --trait-pairs``. This writes an
inventory including counts by parental status and the two null marker
information calculations. A pilot using one chromosome takes
``--scope pilot``. The optional ``--min-n`` stops if a pair has fewer
participants than the specified minimum. It cannot check other disclosure
rules, such as small counts by parental status.

Only approved public codes, signed estimates, their sampling covariances,
the number measured and selected analysis settings belong in the
genome-wide review directory. Retain diagnostics, individual data and
restart files locally. The procedure writes two files for local review.
It does not transfer files.

Combine independent studies
-----------------------------

For each cohort use only its own families. Check the absence of overlap,
trait coding, age range, measurement units, phenotype adjustments,
variant definitions, marker bin scales and population interpretation.
Study-level files need local disclosure review. The example command
uses only the estimates and sampling covariance for a trait pair.

.. literalinclude:: examples/rdr_pair_tutorial.sh
   :language: bash
   :start-after: # META
   :end-before: # END META

``sites.tsv`` has exactly two columns named ``cohort`` and ``results``.
Paths to result directories can be relative to the manifest. Each directory
contains ``correlations.tsv`` and ``qc.json``. Use either reviewed genome-wide
reports with a common protocol code, or full local results within an
authorized environment as in this synthetic example. Cohort labels must be unique.
Trait names are matched literally. Reverse order is handled by permuting
both the estimate and the covariance. The software checks kernel names
and target options. Agreement of these labels alone cannot establish a
common estimand or rule out overlap.

The default generalized least squares method assumes the same standardized
coefficient vector. It combines the signed triples with inverse sampling
covariance matrices and calculates the ratio once. A study with a
nonpositive variance still contributes its triple. Using inverse-variance
weights on the study ratios themselves can bias the result because each
ratio and its estimated precision depend on the same noisy variances.

* ``pooled.tsv`` gives the pooled coefficients, covariance, ratio, interval,
  number of contributing studies, nonpositive estimates and a test of a
  common three-coefficient vector. Q has approximately three degrees of
  freedom per additional study under that model.
* ``weights.tsv`` gives each 3 by 3 study weight matrix. The matrices for
  a pair sum to the identity. ``--min-cohorts`` defaults to two. Pairs
  with fewer studies appear in ``omitted.tsv``.
* ``--weighting participants`` estimates the ratio of participant-weighted
  standardized moments. This is a different population target when
  coefficients vary across studies. The Q test still assesses homogeneity.
  If trait definitions or marker targets are incompatible, report the
  study estimates separately.
