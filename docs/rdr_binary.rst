.. _rdr_binary:

PC adjustment and binary outcomes in GRDR
=========================================

Use ``0`` for controls, ``1`` for cases and ``.`` for missing values. Recode
``1/2``, ``-9`` and other local codes first. ``joint12``, ``joint``, ``snp-fit``,
``snp-rhe`` and ``snp-rg`` recognize a 0/1 column and retain the observed-scale fit.
They also report estimates on a residual liability scale when identified.
A quantitative trait needs no prevalence. Externally calculated residuals
do not contain the case definition and risk model needed for conversion.

Choose the prevalence
---------------------

* **Cohort sampled without regard to case status.** Omit the option.
  For each analysis the program uses the case fraction on its final
  roster, including a new fraction on each trait-pair intersection.
* **Individual sampling by case status.** Use ``--population-prevalence 0.12``
  for one trait. The prevalence must correspond to the same definition,
  time window, age range and target population. The model assumes a common
  ratio of sampling probabilities for cases and controls, independent
  inclusion of relatives conditional on status, and the same marginal
  sampling odds after applying family eligibility criteria.
* **Several outcomes.** Give ``--population-prevalences prevalences.tsv`` to
  the fit or the panel driver. Use the exact phenotype column names. The
  file may cover more traits than the current fit. Unlisted binary traits
  use their analysis case fraction. The panel driver checks names against
  the screen. Inspect ``prevalence_source`` before pooling results.
* **Recruitment through an affected relative, unknown selection, or an
  indicator of interest in its own right.** Use ``--no-liability`` to retain
  the observed analysis alone. Providing a prevalence cannot correct
  family-based selection or bias in the segregation comparison.

Write a tab-separated file with one row per named binary trait. A value
of ``0.12`` means 12%. Values must be strictly between zero and one.

.. code-block:: bash

   printf 'trait\tprevalence\na\t0.12\nb\t0.18\n' > prevalences.tsv

The two prevalence options and ``--no-liability`` are mutually exclusive. The fitted relationship
matrices, measured roster, observed estimates and original standard errors
are unchanged by the choice of prevalence.

Reproduce a two-outcome example
-------------------------------

Run the :doc:`array and IBD tutorial <rdr_joint_tutorial>` first. Place the
:download:`binary tutorial script <examples/grdr_binary_tutorial.sh>` beside
the array tutorial script, then start from the parent directory of the demo.

.. code-block:: bash

   cd grdr_snp_ibd_demo
   bash ../grdr_binary_tutorial.sh

The example uses 288 simulated participants and creates ``binary_demo/``.
It adds an artificial covariate named ``pc1`` to illustrate the commands
and generates two indicators. With the supplied seed there are 83 cases
of ``a`` and 78 of ``b``. The external prevalences illustrate the option.
The simulated cohort was unselected, so the sample fraction is the
appropriate choice here.

.. literalinclude:: examples/grdr_binary_tutorial.sh
   :language: bash
   :start-after: # 2. Screen each trait and each intersection, then predict risks in held-out families.
   :end-before: # 5.

.. list-table:: GRDR using segment IBD for trait a
   :header-rows: 1
   :widths: 28 16 18 20 18

   * - Assumption
     - Prevalence
     - Observed h²
     - Liability h²
     - Liability SE
   * - Unselected
     - 83/288
     - 0.241
     - 0.431
     - 1.036
   * - Supplied
     - 0.12
     - 0.241
     - 0.328
     - 0.789

Both runs use the :ref:`same mixed-family estimates <rdr_converged_nine>`
on the observed scale. The large SE is expected in this tiny example. The script verifies that
the observed estimates agree, that both prevalence values are assigned
by name and that the three trait pairs are analyzed.

Prepare an all-ancestry panel
------------------------------

For a cohort analysis, start with raw outcomes. In mixed-ancestry samples
use common ancestry axes across the cohort. Where possible, use PCs of
the parental background, for example the mean of the two parental PCs
calculated with the same loadings. Record how missing parental PCs were
handled. Offspring PCs and predictors using sibling averages can contain
some of the transmissions under study. Holding out relatives when fitting
a phenotype model does not remove this dependence.

.. code-block:: bash

   raw=(--pedigree pedigree.tsv --genotyped genotyped.tsv --phenotypes traits.tsv)
   snipar-rdr screen "${raw[@]}" --covariates age sex pc1 pc2 \
     --min-n 5000 --min-pair-n 5000 --min-cases 1000 --out screen
   snipar-rdr standardize "${raw[@]}" --screen screen --pcs pc1 pc2 --out adjusted
   snipar-rdr joint12 --design design.sqlite --phenotypes adjusted/phenotypes.tsv \
     --pheno a --population-prevalence 0.12 --out results_a

The thresholds here are study choices. A person counts once, whether
they have relatives in one or several categories. Review ``traits.tsv`` and
``intersections.tsv``. Each binary trait must have controls and meet the
case minimum among participants measured on **both** traits for a pair.
The software default for ``--min-cases`` is zero. Confirm the final counts
after filtering for phased transmissions.

``standardize`` takes the mean covariates from the screen, including the
PC columns. In turn, each of five groups of whole pedigree blocks is held
out of model fitting.

* For a quantitative trait, regress the trait on the mean covariates and
  fit the residual variance with a log link using the specified PCs.
  Divide the held-out residual by its predicted standard deviation.
* For a binary outcome, predict the case probability :math:`\pi_i` using
  logistic regression. The corresponding variance is
  :math:`\pi_i(1-\pi_i)`. A case contributes
  :math:`(1-\pi_i)/\sqrt{\pi_i(1-\pi_i)}`. The same case gets more weight
  in a stratum with lower fitted risk.
* To study centering without rescaling, repeat ``standardize`` with
  ``--center-only`` in a different output directory. These are different
  phenotype scales when the conditional variance varies.

Review ``adjusted/diagnostics.tsv`` for sparse risk strata, extreme
standardized observations and poor calibration. Check the risk and
residual distributions across the ancestry range. Orthogonalize or
remove redundant covariates and check for separation if the logistic fit
fails. A raw indicator analyzed directly with ``--covariates`` retains
linear residuals and uses a separate logistic fit for the conversion.
This approximation needs a good linear fit to the conditional means.

Keep ``adjusted/phenotypes.tsv`` and ``adjusted/adjustment.json`` together.
The manifest identifies binary columns and verifies the file digest. The
program recovers case status from the sign of a residual and the predicted
risk from its magnitude. For example, for a case with Pearson residual
:math:`z` the risk is :math:`1/(1+z^2)`. These files contain sensitive
participant information. Keep them local and do not supply the original
covariates a second time. The
`cohort driver <https://github.com/AlexTISYoung/snipar/tree/development/audit-performance/examples/rdr_meta>`_
accepts ``--adjusted adjusted`` in place of ``--phenotypes traits.tsv``.

Read the results
----------------

* **IBD.** In ``.estimates.tsv`` read the ``joint12`` row. The original
  ``h2`` is on the scale of the analyzed phenotype. Check
  ``sample_fraction``, ``population_prevalence``, ``prevalence_source``,
  ``liability_h2``, ``liability_se`` and the two ``liability_*_95`` limits.
  The standard calculation replaces the within-sibship contribution
  to the working variance by the squared deviations of each sibship's
  quadratic statistic. ``liability_se_method`` identifies this correction
  or the fallback working SE. A blank conversion warrants review of the
  sibling product, derivative and warning in ``.qc.json``.
* **Marker components.** By default, ``snp-fit`` writes
  ``.fitted_components.tsv`` and ``.fitted_liability_covariance.tsv``.
  A joint fit includes uncertainty for the total. The program transforms
  the component vector and its covariance together so the converted
  components sum to the converted total. ``.liability_covariance.tsv``
  corresponds to the ordinary ``.estimates.tsv``. The randomized
  ``snp-rhe`` command also reports ``liability_numerical_se`` for
  integration error. Extra fitted-weight sensitivity estimates remain
  on the input scale.
* **Genetic correlations.** For ``snp-rg --between-only`` using one
  marker panel without IBD, the two marginal scale changes cancel in
  the ratio. The signed variance and covariance estimates still change.
  Check ``liability_h2_1``, ``liability_c12``, ``liability_h2_2`` and their
  sampling covariance before pooling. A single genetic direction with
  sibling information uses a separate cross-trait derivative. Multiple
  components with different sibling responses can preclude a scalar
  conversion. Check ``liability_method``. Two marginal prevalences alone
  cannot specify arbitrary selection on both phenotypes.
* **Local reports.** ``report --include-liability`` adds the converted
  IBD and, if fitted, matched standard-weight marker results.
  ``snp-rg-report --liability`` writes converted moments for the binary
  traits and records their public codes. Use a distinct analysis code.
  ``snp-rg-meta`` checks the scale of shared traits. Review all aggregates
  under the applicable disclosure rules before release.

Why siblings change the conversion
-----------------------------------

Suppose case status is determined by whether a standard normal liability
exceeds a threshold. With one threshold :math:`t=\Phi^{-1}(1-K)`, population
prevalence :math:`K` and sample case fraction :math:`P`, the usual
`weak-relationship conversion <https://doi.org/10.1016/j.ajhg.2011.02.002>`_
multiplies the observed slope by

.. math::

   \frac{K^2(1-K)^2}{P(1-P)\phi(t)^2}.

This uses the change in joint case probability near zero liability
correlation. Two siblings already have positively correlated liabilities
in many applications. The derivative there can be quite different.
For example, with 13.5% prevalence in an unselected sample and sibling
liability correlation 0.20, the derivative at the sibling correlation
is 25% larger. Applying the weak-relationship conversion to that slope
alone would overestimate the liability coefficient by about 25%.

The software estimates the sibling liability correlation by matching
the mean product of the two adjusted outcomes. With sampling by case
status it weights all four possible case and control combinations and
normalizes their probabilities. For coefficients estimated from IBD,
the local conversion is

.. math::

   \widehat h^2_L =
      \frac{\widehat h^2_{\rm obs}}{D_b + (D_s-D_b)u}.

Here :math:`D_b` and :math:`D_s` are the derivatives for weakly related
people and siblings. The quantity :math:`u` is the response of the
fitted estimate to an increment in the slope on sibling sharing alone.
It includes contributions from the sibling contrasts. The column
``weak_relationship_h2`` uses :math:`D_b` alone for comparison.

The conversion is a first-order approximation. It requires suitable
risk models and representative sharing within the two types of comparison.
The SEs condition on the fitted risks, prevalence and response. Marker
and cross-trait SEs use transformed working covariances and lack the
IBD-specific empirical correction. Do not truncate imprecise estimates
to the interval from zero to one. Check the implications of ascertainment
and the definition of the trait before comparing studies.
