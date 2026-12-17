.. _rdr_sharing:

Comparing sharing within and between families
=============================================

Two siblings may be more alike when they inherit more of the same DNA.
A second estimate asks whether children from *different* families are more
alike when their randomly transmitted alleles match. A constant additive
effect predicts the same slope on the same scale if both comparisons tag the
same causal variation. Use the paired comparison below to check that prediction.

Run the comparison
------------------

Run the :doc:`simulated pedigree example <rdr_ibd_tutorial>`. The script fits
the main model once and reads the sharing comparison back from its output.
For a quantitative trait, the ordinary fit also compares measured sibling
differences across families when this supplies a distinct equation. The extra
equation enters the between-family estimate and its paired comparison. The
common heritability estimate keeps the usual joint12 weights.

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite --phenotypes phenotypes.tsv \
       --pheno trait_y --covariates age --out ibd_fit

   # Read the comparison again without reopening the genotype or phenotype files.
   snipar-rdr sharing-test --ibd ibd_fit --out replay

Open ``ibd_fit.sharing.tsv``. Positive ``difference`` means that the slope from
sharing within sibships is larger. Check both estimates, their precision, and
the interval for the difference. Estimates can be negative or exceed one.
A cohort with only one source keeps the corresponding estimate and SE.
``available`` says whether the *difference* could be estimated.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Output
     - Contents
   * - ``*.estimates.tsv``
     - Use the ``joint12`` row as the estimate under a common parameter. Its
       mixed scores carry information that a pair of pure estimates can miss.
   * - ``*.sharing.tsv``
     - Within and between estimates, their SEs and sampling covariance, the
       signed difference, interval, null SE, Z statistic and two-sided P value.
   * - ``*.components.tsv``
     - Per-score estimates and working SEs, the common estimate's weights and
       both sets of weights for the comparison. A score used only here has
       zero weight in the original pooled fit.
   * - ``*.component_covariance.tsv``
     - Labelled covariance matrix of the component estimates, on the observed
       scale. For prespecified coefficients ``a`` the variance is ``a' C a``.
   * - ``*.qc.json``
     - ``sharing_test`` stores the calculation, including the phenotype
       variance term. ``component_summary`` stores the full working covariance.

Earlier analyses
~~~~~~~~~~~~~~~~

Try ``sharing-test`` with the saved prefix first. A current QC file or an
older fit that saved the complete ``--ibd-working-weights`` traces suffices.
Replaying a test preserves the original pooled estimate. To obtain the
current :ref:`combined estimate <rdr_converged_nine>` from a previous
five-component sibling fit, a converged nine run or an older fit that
gave ``trio_trio_adjusted`` a nonzero weight, repeat ``joint12`` with
the saved design and phenotypes.
You can reuse the original segment calls.
A table of point estimates and marginal SEs alone does not determine the SE
of the difference. For an older standard fit, use the original design and
phenotypes. Supply ``--trio-grms`` if you used it in the original analysis.

.. code-block:: bash

   snipar-rdr sharing-test --ibd old_fit --design design.sqlite \
       --phenotypes phenotypes.tsv --out recovered

The recovery command checks the sample counts, residual variance, sibling
correlation and available pure component estimates. It streams the cached
family pairs once. There is no new segment calling, genome-wide sibling
contrast REML fit or pedigree deletion. Keep ``recovered.sharing.json`` locally.
Use ``report --ibd old_fit --sharing recovered.sharing.json`` with the other
usual report options. The digest must match the original QC file. Recovery
cannot reconstruct an unrecorded liability conversion or the interactions
in :doc:`rdr_axc`.

Which scores enter?
-------------------

.. _rdr_sibling_test:

Siblings with neither parent genotyped
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For an ordinary :ref:`quantitative sibling-only analysis <rdr_sibling_only>`,
open ``*.components.tsv``. Each weight column answers a different question.

.. list-table::
   :header-rows: 1
   :widths: 28 36 36

   * - Weight column
     - Scores
     - What they estimate
   * - ``joint12_weight``
     - ``within_sum`` (7) and ``contrast_reml`` (9)
     - Heritability under a common parameter
   * - ``within_weight``
     - ``within`` (6), ``within_sum`` (7) and ``sibship_fisher`` (8)
     - Heritability from variation in sharing within sibships
   * - ``between_weight``
     - ``sib_sib`` (5) and, when distinct, ``measured_siblings``
     - Heritability from transmission sharing between families

The test compares the last two estimates. Sibling-contrast REML uses
sharing both within and between families, so it enters only the common
estimate. When all genotyped siblings have phenotypes, ``sib_sib`` already
compares the same sibling deviations as ``measured_siblings``. The
software counts this information once. With missing phenotypes the
:ref:`additional comparison <rdr_sibling_differences>` can be distinct.

For the same sample, ``joint12 --one-step`` changes the common estimate
to use up to five scores. It keeps the within and between calculations
and their covariance unchanged. See the :ref:`example with saved output
<rdr_sibling_example>`.

Mixed families
~~~~~~~~~~~~~~

The within-sibship estimate pools the squared sibling difference, the
squared sum and the whole-sibship covariance score. The second estimate pools
the available combinations of families with zero, one or two genotyped
parents. With all three types there are six combinations. For two complete
families we adjust for parental and child–parent sharing *on eligible
pairs of distinct families*. The score can appear as ``trio_trio_adjusted``
or ``trio_trio_disjoint`` depending on the design. Only one enters the
between-family estimate. In a current default fit, check the corresponding
row of ``*.components.tsv``. Its ``joint12_weight`` is zero even when
``between_weight`` is nonzero. Keep the default ``--trio-score adjusted``
to retain this comparison when there is information to estimate it.
The :ref:`comparison of sibling differences <rdr_sibling_differences>`
can add a seventh equation.

With ``--converged-nine``, ``within`` can have a nonzero ``within_weight``
even though its ``joint12_weight`` is zero. The squared sibling sum remains
in both pools. The partial trio regression (``trio_rdr``) is available for
comparison but is outside the nine. The trio covariance model and genomic
sibling-contrast REML both enter the nine and can use sharing within and
between families. Only the pure scores enter the equality test.
Subtracting a sibling estimate from ``joint12`` would compare a part with
an overlapping whole.

Calculating the difference
~~~~~~~~~~~~~~~~~~~~~~~~~~

Weights are estimated separately in the two groups under the same working
covariance. Each set sums to one. Write :math:`h_W^2` and :math:`h_B^2` for
the two estimates. The standard error in ``working_se`` uses

.. math::

   \operatorname{Var}(\hat h_W^2-\hat h_B^2)=
   s_W^2+s_B^2-2s_{WB}.

Both estimates use the same residual phenotype variance. Its first-order
contribution cancels under equality, so the test uses ``null_se``. The
unrestricted SE is used for the interval. In a binary analysis, the
``liability_`` columns apply the two specific responses to changes in IBD
and propagate their covariance. Use ``liability_model`` to identify the
empirical sibship correction or the working covariance fallback. As in
:doc:`rdr_binary`, the response factors are treated as fixed. If they
cannot be estimated the observed-scale results remain available.

In binary analyses, families with more close relatives between them
can contribute more joint cases than independence would predict. The
default paired liability test estimates the leading contribution of
these joint cases to the between-family variance. For each distinct
family pair of individuals, let :math:`a_{ij}` multiply the standardized
phenotype product once in the between-family estimate before the liability
conversion. With standardized residuals :math:`z_i`, the added term on
the observed scale is

.. math::

   \sum_{i<j} a_{ij}^2 (z_i^2-1)(z_j^2-1).

Only pairs in different families enter. The software divides the term by
the squared between-family response for the liability scale. This uses
the original pair coefficients before covariate projection. It is an
approximation to one fourth-moment term and can be negative. It does
not model all correlations among different pairs. The point estimates
and the full ``joint12`` interval are unchanged.

* ``empirical_sibship_pairs`` uses the within-sibship empirical fourth
  moments and this term. The file includes the variance increment and
  the earlier sibship-only SEs and P value for comparison.
* ``empirical_sibship`` retains the within-sibship calculation alone when
  there is no between-family score or the adjustment would make the
  covariance invalid. Earlier files can also use this method.
* ``working`` uses the working calculation, including for the optional
  fitted IBD weighting analysis. The empirical increment is not added
  to a fitted genome-wide covariance.

The liability response is a local derivative. Appreciable relatedness
between families, variable risk and recruitment by family history can
also change the expected slopes. Check the case count, the phenotype
scale and the sampling model before interpreting a difference.

A difference can arise from dominance, a genetic effect modified by a
family environment, or differences in the populations, weighting and
accuracy of IBD calls. It cannot identify any of these mechanisms on its
own. For a measured family exposure or a parental score, see :doc:`rdr_axc`.

.. _rdr_sibling_differences:

Comparing sibling differences across families
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Suppose two siblings were both measured for height. Subtract their heights.
Do the same for a second pair. When the two taller children and the two shorter children share more DNA
in total than the two tall–short comparisons, the contribution is positive. Reversing the order of either pair changes the signs
of both differences in the regression and gives the same estimate.

This comparison uses products **between** families. A height difference
removes the part shared by the siblings. When sibling heights are highly
correlated, this can give a precise comparison even if we also know the
parents' genotypes.

For quantitative traits with sibship working weights, look for
``measured_siblings`` in ``between_scores`` and
``model=sibship_measured_siblings``. The default calculation uses the
same pass through the pair data. The result file includes the original
comparison. To write the earlier version separately from the saved traces,
or to add the equation to a pre-existing fit, use distinct output prefixes.

.. code-block:: bash

   # Current results already contain all the traces for both comparisons.
   snipar-rdr sharing-test --ibd ibd_fit --no-sibling-differences --out original

   # An older quantitative fit requires the original files once.
   snipar-rdr sharing-test --ibd old_fit --design design.sqlite \
       --phenotypes phenotypes.tsv --sibling-differences --out extra

For older fits, supply ``--trio-grms`` if the original analysis used it.
To retain the earlier comparison in a new analysis, give
``--no-sibling-differences`` to ``joint12``. Binary outcomes retain the
existing test because the liability response and fourth moments require
a separate calculation. Fitted IBD weights also retain the original test.
A separate quantitative replay with ``--sibling-differences`` uses the
sibship working covariance for both versions. For that replay compare
``difference`` with ``original_difference`` in the same file.

.. list-table::
   :header-rows: 1
   :widths: 36 64

   * - Column
     - Interpretation
   * - ``difference``, ``working_se``, ``p_two_sided``
     - Within minus the extended between-family estimate, its paired SE
       and the test of equality.
   * - ``measured_siblings_h2``, ``measured_siblings_weight``
     - The slope from comparing sibling differences and its weight
       among the between-family equations.
   * - ``original_between_h2``, ``original_difference``, ``original_working_se``
     - The comparison before adding this equation, with the same
       phenotypes, pilot and covariance model.
   * - ``difference_change``, ``difference_change_se``
     - Extended minus original difference and the SE of the change.
       The within-sibship estimate cancels.

Use ``report --ibd old_fit --sharing extra.sharing.json`` with the usual
report options to release an explicitly labelled alternative after local
review. This retains the same common estimate. For meta-analysis, specify
the comparison in advance and use one version per cohort. Keep both
analyses out of the same manifest if they reuse participants.

**How the comparison works.** For sibling pairs 1, 2 and 3, 4, define

.. math::

   d_R = R_{13} - R_{14} - R_{23} + R_{24}.

Regress :math:`(e_1-e_2)(e_3-e_4)` on :math:`d_R` through the origin
and divide by the same residual variance as the other equations.
The reference genotype subtracted from each child's genotype is the
same for all siblings in a family. It cancels from the double difference.
For larger families let :math:`C` subtract the mean of the measured
siblings, including the focal child. On an eligible pair of families,
the centered signed sharing :math:`C Q C` equals :math:`C R C`.
The command uses the original signed entries, including the signed
complete-family entries before adjustment. No new IBD calls or separate
genome-wide matrix are required. The existing component slopes alone
cannot recover the extra equation.

The additional calculation streams the same ordered pairs and accounts
for overlap among all equations. It requires informative sharing between
at least two measured sibships. In a sample of complete sibling pairs
without parents or other genotyped siblings the equation duplicates the
ordinary sibling–sibling comparison. The automatic calculation retains the
original comparison if the extra equation is uninformative, duplicates
another equation or has unreliable numerical covariance. Check
``working_component_diagnostics.sibling_differences`` in the QC file
for the reason when a requested extra score could not be used.

Why is its weight zero in the common estimate?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With two measured children per family, form the difference divided by
the square root of two. In the covariance of these differences the
diagonal measures sharing within the family. Each off-diagonal entry
contains the double difference in IBD above. The sibling-contrast REML
fit uses both. With no omitted family pairs or covariates apart from an
intercept, its first scoring update at zero additive variance is exactly
a weighted mean of the squared-difference slope and the new slope.
The weights are proportional to the sums of squares of the centered
diagonal and off-diagonal entries of the contrast relatedness matrix.

At convergence REML can weight these directions differently. The extra
slope can still help the **separate** between-family comparison because
that comparison excludes the REML fit. The full covariance is available
for checking other prespecified combinations. Treating the extra estimate
as independent would count the same transmissions twice.

How much information does the equation add?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

We generated new transmissions to the same 9,518 offspring 32 times.
For each transmission we used the same 32 quantitative phenotypes in
all four fits and recomputed every set of weights. The numbers are the
percentage gain in inverse sampling variance on adding the comparison
of measured sibling differences. Intervals describe Monte Carlo error
in the gain. The first two columns address a common heritability. The
last column addresses a difference between two heritabilities.

.. list-table:: Gain in information from comparing measured sibling differences
   :class: estimator-options
   :header-rows: 1
   :widths: 22 26 26 26

   * - Model
     - Common, without contrast REML
     - Common, with contrast REML
     - Within minus between
   * - Additive
     - 0.9% (−0.9 to 2.7)
     - 0.5% (−0.7 to 1.7)
     - 4.3% (1.6 to 7.0)
   * - District effect
     - 4.3% (0.9 to 7.9)
     - 0.3% (−1.1 to 1.7)
     - 22.0% (15.0 to 29.4)
   * - Genetic nurture
     - 9.5% (4.1 to 15.2)
     - 0.3% (−1.3 to 1.9)
     - 55.3% (44.1 to 67.4)

The last column compares six with seven between-family equations,
keeping the within-family equations fixed. In these three models the
two-sided test rejected equality in 5.4%, 5.8% and 6.0% of draws at a
nominal 5% level. This is a working test and calibration can vary.

We also drew 144 phenotypes per transmission for each of two architectures
with additive heritability 0.40. With 5,316 common causal variants the
within-minus-between estimate averaged −0.006. With 5,316 unmeasured
rare variants on the same founder chromosomes it averaged −0.008.
The paired change was −0.002 (95% Monte Carlo interval −0.014 to 0.010).
Rejection rates were 4.6% and 4.8%. An effect arising after an ancestral
haplotype has split into several lines of descent can be shared by
siblings and absent in a distant relative sharing the same haplotype.
Frequency alone does not determine that pattern of sharing.

.. _rdr_ibd_meta:

Combining independent studies
-----------------------------

Use the same phenotype and protocol code in each study. Match definitions,
age ranges, adjustment, IBD thresholds and scale. For indicators, check
the ascertainment and prevalence assumptions first. Resolve overlapping
participants or related samples before pooling. No command links records
or relatives across cohorts.

At each cohort run ``report`` with ``--scope genome`` for the completed
genome-wide fit. Keep local IDs, raw QC, logs and matrices on site. Review
the aggregate JSON and any small cells under the site's release rules. Add
``--include-liability`` for a second, explicitly labelled scale when available.

.. code-block:: bash

   snipar-rdr report --plan plan.json --pheno trait_y --scope genome \
       --cohort STUDY_A --analysis trait-v1 --ibd ibd_fit --out a.json

The coordinating analyst builds a tab-separated manifest with ``cohort``
and ``report`` columns. Relative paths start in the manifest directory.
``pilot`` and ``inventory`` reports cannot be used as genome-wide results.

.. code-block:: bash

   printf 'cohort\treport\nSTUDY_A\ta.json\nSTUDY_B\tb.json\n' > sites.tsv
   snipar-rdr ibd-meta --sites sites.tsv --out combined
   # For reviewed, comparable liability estimates:
   snipar-rdr ibd-meta --sites binary_sites.tsv --scale liability --out combined_binary

Use ``--panel`` to analyze several public outcome codes in one manifest.
Each analysis has one row per independent cohort. ``*.ibd_meta.tsv`` gives
the following estimates with intervals, cohort counts and Cochran's Q.

* ``common`` pools each cohort's full ``joint12`` estimate once under the
  assumption of a common parameter.
* ``within`` and ``between`` are two inverse-variance meta-analyses, each using
  all cohorts that can supply that estimate.
* ``paired_difference`` first differences within each cohort providing both
  estimates, then pools those differences by inverse null variance.
  The interval uses the unrestricted variances with these same weights.
  This test allows a different baseline heritability in every cohort.

Cochran’s Q asks whether the estimates in a row are consistent across
cohorts. For the paired row the common difference can be nonzero. Q
therefore uses the unrestricted variances and their corresponding weighted
mean (``q_center``), even when the equality test uses null variances.

``*.ibd_meta_weights.tsv`` gives all cohort weights.
``*.ibd_meta_matched.tsv`` places the two estimates side by side using
identical weights for exactly the same cohorts. Each row also includes the
sampling covariance and the paired test. The file has just a header if no
cohort supplies both sources.
``*.ibd_meta.json`` gives the covariance of the two marginal meta-estimates
and both estimates on the *same* cohort weights under ``matched``. Only
the latter difference reproduces ``paired_difference`` in general. Report
the separate estimates even when the test is inconclusive.

Published estimates
~~~~~~~~~~~~~~~~~~~

A study supplying only a sibling estimate can contribute to ``within`` and
``common``. A published complete-trio result can supply ``between`` if it
excludes all within-family comparisons and has a comparable target. Use
``common`` alone for a pooled result of uncertain decomposition. Ensure
the publication has no overlap with any contributing sample.

Try this self-contained example with **synthetic** values.

.. code-block:: bash

   printf 'cohort\tanalysis\tscale\twithin_h2\twithin_se\tbetween_h2\tbetween_se\tsampling_covariance\tcommon_h2\tcommon_se\n' > independent.tsv
   printf 'X\ttest-v1\tobserved\t0.30\t0.20\t0.10\t0.10\t0.01\t0.20\t0.10\n' >> independent.tsv
   printf 'Y\ttest-v1\tobserved\t0.90\t0.10\t0.70\t0.20\t-0.01\t0.80\t0.10\n' >> independent.tsv
   snipar-rdr ibd-meta --estimates independent.tsv --out check

The common estimate is 0.50. Pooling each source separately gives 0.78
within and 0.22 between because the more precise cohort switches. Each
cohort's paired difference is 0.20. The matched table gives 0.48 within and
0.28 between, also a difference of 0.20. It weights studies X and Y by
0.70 and 0.30 on both sides.
For external estimates the paired variance defaults to the supplied SEs and
covariance. An optional ``null_se`` column supplies a separate testing SE.
Use ``NA`` for unavailable values. For two sources lacking a common result
the program constructs one by generalized least squares. You can use both
``--sites`` and ``--estimates`` in the same command for independent samples.
