Genome-wide IBD working covariance
==================================

For a quantitative trait, ``snipar-rdr joint12 --ibd-working-se`` adds a fitted-IBD standard error for the pooled estimate and, when requested, the origin-weighted estimate. It retains the original score weights and standard working interval. Request ``--jackknife-groups N`` to add a grouped sensitivity analysis. The method takes the observed diploid IBD matrix, including the individual HBD diagonals and the same sibling IBD observations used by the analysis.

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite --grm diploid.npz \
       --phenotypes traits.tsv --pheno height --covariates age sex \
       --ibd-working-se --out height

With an origin-enabled design, add ``--origin-resolved`` to obtain the corresponding result for ``joint12_origin``. The estimates file reports ``working_se``, ``ibd_working_se`` and ``ibd_working_se_mcse``. The last quantity measures numerical uncertainty from evaluating the trace. The QC file records the fitted covariance components, probe count, seed and trace uncertainty.

The working covariance
----------------------

Let :math:`K` be genome-wide observed diploid IBD, :math:`F` the incidence matrix of the observed sibships, and :math:`I` the identity. The fitted trait covariance is

.. math::

   V = aK+bFF^\top+eI.

The coefficients are constrained to be nonnegative. Given the orthogonal fixed-effect residual projection :math:`P`, the program fits the residualized sample outer product by least squares to :math:`PKP`, :math:`PFF^\top P` and :math:`P`. It evaluates the three trace normal equations using sparse plus low-rank matrices. In an all-singleton sample, the residual term absorbs the diagonal shared-family column. The fitted :math:`a` describes the covariance used for uncertainty estimation, and the direct genetic variance estimate continues to come from observed segregation. Cross-family geographic or parental environmental covariance may project onto :math:`K`. The estimated SE depends on how accurately this covariance model describes the particular phenotype.

Section 3.4 of the `original RDR supplement <https://alextisyoung.github.io/assets/pdf/RDR_supp.pdf>`_ estimates a kinship-plus-residual covariance to propagate least-squares RDR uncertainty. The additional shared-family term permits residual sibling covariance. A variance component on this boundary can have substantial sampling error.

The quadratic calculation
-------------------------

Let :math:`A` be the fitted linear combination of score operators. It includes the local Fisher influence of signed sibling-contrast REML. With :math:`n` retained offspring, the phenotype denominator is :math:`\widehat V_P=y^\top P y/n`. If :math:`\hat h` denotes the fitted heritability, the delta-method influence operator and variance are

.. math::

   B=P(A-\hat h I/n)P,\qquad
   \widehat{\mathrm{Var}}(\hat h)=
      2\,\mathrm{tr}(B\hat V B\hat V)/\widehat V_P^2.

This uses Gaussian fourth moments conditional on the observed genetic design. It incorporates the correlations among the component scores and between the numerator and the measured denominator. It conditions on the fitted working covariance, the estimated combination weights and the local likelihood curvature. With converged component points and pilot Fisher operators, the working SE retains the specified pilot linearization. Genetic nurture, district effects or heterogeneous residual variances can require covariance terms beyond the fitted three. Pedigree-block deletion provides a separate check.

For at most 384 participants the program computes the trace exactly. Larger samples use 128 independent Rademacher probes by default. For each probe :math:`z` it evaluates :math:`(\hat V Bz)^\top B\hat V z`. The probe average is unbiased for the trace at the fitted inputs. The reported numerical SE follows by the delta method for the square root. Increase ``--ibd-se-probes`` for a tighter numerical result or pass zero for a deterministic, blocked exact trace. ``--ibd-se-seed`` sets the reproducible probe stream.

Using the fitted covariance to select the weights
-------------------------------------------------

The :ref:`mixed-family default <rdr_converged_nine>` updates the
whole-sibship and complete-trio likelihoods once and calculates
weights under a sibship working covariance. With ``--ibd-working-weights``,
both the covariance model and the likelihood updates change. To compare
covariance models at the same set of up to eleven scores, use
``--converged-kernels`` for the sibship-weighted comparison.

Pass ``--ibd-working-weights`` to fit three likelihood components to convergence
where available (whole sibships, complete trios and sibling contrasts), obtain
their expected-Fisher score operators at the fitted coefficients, and weight
these and the available segregation moment estimates jointly. The flag also
computes a working SE under the fitted covariance for each reported portfolio.

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite --grm diploid.npz \
       --phenotypes traits.tsv --pheno height --covariates age sex \
       --ibd-working-weights --jackknife-groups 12 --out height_ibd_weights

Genome-wide IBD matrices can contain many nonzero entries. On these inputs,
``--dense-ibd-budget-mib M`` allows dense matrix multiplication for eligible
score traces and a single fitted sibling-contrast operator. Set ``M`` to the
MiB available for these additional arrays. Refit threads in the same process
share this allowance. The default is a quarter of the available numerical
workspace, capped at 2,048 MiB. Zero disables it. If the allowance or available
memory is insufficient, the analysis uses the original calculation. Both paths
use the requested trace probes, seed and pedigree deletions.

Write :math:`A_j` for the projected numerator operator of component :math:`j`,
:math:`A_P=P/n` for the phenotype-variance operator and :math:`d_j` for the
response of the numerator to one unit of direct additive variance. The pooled
component slopes have :math:`d_j=1`. The parental-origin scores retain their
measured, potentially signed responses. At the same pilot heritability
:math:`h_0` used by the corresponding legacy portfolio, define

.. math::

   B_j=A_j-h_0 d_j A_P,\qquad
   C_{ij}=2\,\mathrm{tr}(B_i\hat V B_j\hat V)/\widehat V_P^2.

The weights minimize :math:`w^\top C w` subject to :math:`w^\top d=1`.
The fit uses the full covariance of the scores, including the three likelihoods
and their overlap with sibling and between-family comparisons. It removes
directions below a relative eigenvalue cutoff of :math:`10^{-9}` after
standardizing the covariance to a correlation matrix. The working SE uses
the combined heritability in place of the pilot. The singleton-duo/trio
portfolio retains its prespecified reduced set of scores. In a singleton-only
sample the working family variance is absorbed by the residual. Every
pedigree-block deletion re-estimates the trait covariance, the likelihood
components, their kernels, and the weights. The primary jackknife requires
the same component portfolio in every refit.

The covariance fit is nonnegative covariance regression. A converged likelihood
coefficient contributes an expected-Fisher score normalized to unit response
to that coefficient and zero response to its nuisance coefficients. It is
a local estimating-equation approximation under the component model. The
Gaussian working SE treats the estimated weights, covariance and kernels as
fixed. Conditional model efficiency need not translate into lower sampling
error with a geographically structured trait or finite-sample estimation of
the nuisance parameters.

The traces involving only :math:`FF^\top` and :math:`I` are exact. For
efficiency it first projects the IBD matrix onto the span of these two
kernels using their fixed-effect-residualized trace Gram matrix. For terms
involving the remaining IBD variation it uses shared Rademacher probes across the
entire bank, or a blocked coordinate basis for an exact calculation.
The QC entry ``working_component_diagnostics.ibd_working_weights`` gives the
fitted covariance, numerical rank, normalization and per-portfolio precision.
Its ``trace_labels`` and ``trace_gram`` give the unscaled numerator and
denominator traces :math:`\mathrm{tr}(A_i\hat V A_j\hat V)` used in the fit.
For probed traces, ``half_probe_h2_difference`` gives the difference in the
heritability estimate when weights are computed separately on the first and
second halves. ``numerical_se_mcse`` quantifies simulation error in the
working SE at the selected weights. Inspect both relative to the accuracy
required. A poorly resolved direction can produce an indefinite estimated
score covariance. Increasing ``--ibd-se-probes`` or passing zero refines the
calculation. Small rosters (at most 384) use exact traces automatically.
The probe setting controls the joint trace calculation. The component fits
still require the sibling-contrast eigendecomposition and the complete-trio
covariance solves, and every jackknife group repeats those operations.

Named HE and converged REML comparisons
---------------------------------------

With observational IBD supplied through ``--grm``, add
``--ibd-working-weights --he-reml-comparisons`` to ``snipar-rdr joint12``
to report the following methods in addition to the joint estimator. For example, a fitted analysis can also use up to two
concurrent pedigree deletions and a shared 512 MiB allowance for dense traces::

    snipar-rdr joint12 --design design.sqlite --grm observed-grm.npz \
        --phenotypes traits.tsv --pheno height --covariates age sex \
        --ibd-working-weights --he-reml-comparisons --jackknife-groups 12 \
        --jackknife-workers 2 --dense-ibd-budget-mib 512 --out height_he

Each deletion recomputes its own scores and weights. The optional extra-array
allowance is shared across the worker threads. A refit uses its original
trace calculation whenever another refit holds the available allowance.

.. list-table::
   :header-rows: 1

   * - Method suffix
     - Components
   * - ``sibling``, ``sibling_trio``
     - Converged whole-sibship REML alone or combined with converged complete-trio REML.
   * - ``sibling_one_parent``, ``sibling_trio_one_parent``
     - The corresponding REML components plus separate sib–duo, duo–duo and duo–trio transmission HE scores.
   * - ``sibling_all_between``, ``sibling_trio_all_between``
     - The corresponding REML components plus all six between-family transmission HE scores.

The optional historical ``_all_between`` comparison explicitly requests
the six original raw equations, including unadjusted trio–trio sharing.
This subset can amplify parental covariance. It is retained for reproduction
of the original weight experiment only. Use the ``joint12`` row for the
primary analysis. It retains the complete-trio RDR components and reserves
the adjusted comparison between distinct complete families for the
:doc:`sharing test <rdr_sharing>` even with fitted working weights.

The estimate table prefixes these names with ``he_reml_``. Each row uses the
same eligible phenotype variance and covariates as the main joint estimator.
The direct between-family scores use their observed genetic first stages, with
the duo–trio denominator chosen by ``--duo-trio-denominator``. The fit reuses
the component estimates, influence kernels at the REML optima and joint traces
computed for the full score bank. The signed working weights minimize the
subset's estimated variance at the same within-sibling pilot. The working SE
accounts for the shared phenotype variance and is evaluated at the resulting
estimate. Every family-block deletion recomputes the components, common
denominator, working covariance and working weights on the retained roster.

Use ``--he-reml-fixed-weights FILE`` with ``--ibd-working-weights`` to add
comparisons with externally supplied weights (suffix ``_fixed``). For example,
a JSON file for just the three one-parent channels and whole-sibship REML is::

   {"denominator":"qr","weights":{"sibling_one_parent":{
     "sibling_reml":0.85,"sib_duo":0.10,"duo_duo":0.07,"duo_trio":-0.02}}}

Supply every component of each chosen method exactly once. The complete-trio
component is ``trio_reml``. The other between-family channels are
``sib_sib``, ``sib_trio`` and ``trio_trio``. Coefficients must be finite
and sum to one within an absolute tolerance of 1e-12. The declared denominator
(``qr`` or ``q2``) must match the fit. The full roster and each deletion use
the submitted coefficients. Prespecify these weights using independent
information when that independence is part of the analysis design. The grouped
SE treats submitted coefficients as fixed.

The QC entry ``working_component_diagnostics.he_reml_comparisons`` records the
submitted manifest SHA-256 and weights, working diagnostics and the weights
from each deletion. Native QC names the converged sibling and trio components
``sibship_fisher`` and ``rdr_fisher``. A named method requires all its scores,
including any declared zero-weight component. The QC entry records missing
scores or numerical failures on the full fit. If an otherwise successful
deletion lacks a named comparison, its weight and estimate are null at that
group and the corresponding grouped SE and interval are blank. The primary
joint fit retains its own coverage checks.

Matched gene drops on 9,518 offspring
-------------------------------------

This earlier comparison used the historical 12-component estimator.
For the current comparison of nine and eleven components, see
:ref:`convergence and choice of components <rdr_component_options>`.

We retained the same pedigree, districts, phenotype and genotype mask in 32 sex-specific gene drops. Each genome was paired with the same 32 trait panels. For each scenario the two estimators use 1,024 matched outcomes, pooled parental origins and the observed duo–trio first stage. The empirical comparison includes estimation of the working weights from each phenotype. Intervals account for the reuse of genomes and trait panels.

.. list-table:: Sampling precision relative to the earlier pooled estimator
   :header-rows: 1

   * - Trait
     - SD, earlier pooled fit
     - SD, fitted weights
     - Information gain (95% Monte Carlo interval)
   * - Additive
     - 0.1652
     - 0.1640
     - +1.44% (+0.55%, +2.34%)
   * - Regional environment
     - 0.1320
     - 0.1323
     - -0.54% (-3.19%, +2.20%)
   * - Genetic nurture
     - 0.0937
     - 0.0939
     - -0.43% (-2.41%, +1.59%)
   * - Environmental null
     - 0.1799
     - 0.1785
     - +1.52% (-0.05%, +3.12%)

Information gain is the variance of the earlier pooled estimate divided by the variance of the fitted-weight estimate, expressed as a percentage change. In the regional scenario the fitted working 95% interval covered the nominal target on 91.9% of outcomes. The corresponding coverage for the earlier pooled fit was 95.4%. The regional data-generating model includes district covariance beyond the fitted three terms.

Holding the converged score kernels fixed, switching from sibship weights to fitted IBD weights gained 0.39% information for the additive trait (95% Monte Carlo interval -0.06% to +0.85%). The gain from both changes was equivalent to about 130 additional offspring (40 to 220) under the locally estimated information growth for this family mix. We use the default pooled fit as the primary analysis for traits of unknown architecture and the fitted-weight option for a matched sensitivity analysis.

Fixed-effect projection of the pooled score covariance
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The streaming fit uses low-rank projection. Explicit score matrices use
it automatically for at least 512 measured offspring or for origin-specific
scores. ``--compressed-working-gram`` or ``--no-compressed-working-gram``
pins this choice for explicit matrices. The low-rank method computes the
three pooled working covariance matrices using the thin fixed-effect basis.
The calculation applies each raw score to that basis and to its sibship
sums, then accounts for the fitted fixed effects in the small resulting
matrices. It includes the phenotype variance in each covariance matrix.
Each pedigree deletion gets its own basis, scores and covariances.
The same option on ``snp-fit`` applies to the native IBD score in a joint
SNP and segment-IBD fit. Both calculations use the original score definitions.

Reusing an IBD covariance check across pedigree deletions
----------------------------------------------------------------

For a fitted covariance or its working standard error, add
``--ibd-psd-budget-mib M`` to ``joint12`` to allocate up to ``M`` MiB for one
dense Cholesky array. The command attempts to certify a lower eigenvalue
bound on the measured offspring's observed IBD matrix. A positive bound
also covers each principal submatrix when pedigrees are deleted. The IBD,
sibship and residual covariance coefficients must all be nonnegative
for the certificate to cover their sum. QC records the successful bound
and roster size or the use of the original spectral check. With fitted weights and
requested deletions, the program automatically considers certification
for dense IBD inputs, allowing up to 512 MiB. A budget of zero retains
the per-fit spectral check. Sparse matrix storage and
the rest of the statistical fit require additional memory.
