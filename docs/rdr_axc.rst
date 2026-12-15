.. _rdr_axc:

Does a family exposure modify genetic effects?
===============================================

A larger IBD slope among siblings can have several explanations. Here we
test one of them, an interaction between additive genetic effects and a
shared family characteristic, abbreviated A × C. This is an **experimental**
analysis for a quantitative phenotype. It needs the phenotype, the cached
IBD design and a family exposure. The estimates in ``*.sharing.tsv`` alone
cannot establish an interaction.

A measured exposure
-------------------

For example, let :math:`C` take values −1 and +1 in two equally frequent family
environments, assigned independently of transmission. Suppose the genetic
effect is the sum of a baseline effect and an effect that reverses sign
between environments. Pairs in the same environment receive a positive
contribution from this second effect. Pairs in different environments
receive a negative one. Among siblings, the contribution is always positive.

Use a whitespace-delimited table with a header. Match ``family_id`` to
the nuclear family in the design, or use ``id`` or ``IID`` for an offspring.
All recorded values in one family must agree. Use ``NA`` for missing values.
Here is the start of a possible file.

.. code-block:: text

   family_id   exposure
   c0f0        -1
   c0f1         1
   c0f2         1

The :doc:`worked example <rdr_ibd_tutorial>` creates a full file with a
random continuous exposure. After changing to the example directory run

.. code-block:: bash

   snipar-rdr axc --design design.sqlite --phenotypes phenotypes.tsv \
       --pheno trait_y --covariates age --moderators families.tsv \
       --moderator exposure --out exposed

The same moderator options on ``joint12`` run the interaction analysis
after the ordinary fit. There is one extra pass over the cached comparisons
per moderator. ``--moderator exposure score`` fits separate models on their
own complete samples. Report those sample sizes and adjust for multiple
tests if screening multiple hypotheses.

Reading the estimates
---------------------

Write :math:`A_0` and :math:`A_1` for an individual's baseline genetic value
and the change in that value per unit of the exposure. The genetic value is
:math:`A_0+C A_1`. For two families the coefficient on child IBD is

.. math::

   V_0+V_{01}(C_f+C_g)+V_1 C_f C_g.

Read ``*.axc.tsv``. The coefficients are divided by the residual phenotype
variance on the analysis sample. ``trait_variance_units`` restores the
original variance scale. Neither the individual coefficients nor their
sum is necessarily the population heritability.

* ``baseline`` is :math:`V_0` at the chosen exposure reference.
* ``intercept_slope_covariance`` is :math:`V_{01}`. It gives half the linear
  change in genetic variance at the reference.
* ``slope_variance`` is :math:`V_1`, the variance of the change per unit.
  It is a variance fraction attributable to the interaction when the true
  exposure has mean zero, variance one and is independent of the genetic
  effects on the stated scale.
* ``sibling_excess`` allows a constant extra slope for siblings.
  This is included only in ``with_siblings``. At a fixed value :math:`c` the
  sibling slope is :math:`V_0+2cV_{01}+c^2 V_1+\delta`.

Start with ``between``. Its three equations multiply signed transmission
sharing by 1, the sum of the two family instruments and their product.
They are scaled by the corresponding products with actual child IBD.
The ``with_siblings`` fit adds equations based on squared differences
of measured full siblings, with the inbreeding correction. For a measured
exposure it removes the fitted intercept, linear and quadratic terms from
the sibling regressors. Thus the interaction may gain information from
how the sibling slope changes across environments. A binary exposure
has only two distinct levels. When its square is constant, a constant
sibling excess absorbs that part of the slope.

The reference defaults to the mean across included families. Set
``--moderator-center 0`` for a predefined origin. Use the same units and
reference across studies. The mean adjustment includes the supplied
covariates and the valid instrument and its square. A child phenotype or
an environment chosen in response to the transmitted genotype can violate
the segregation assumptions. Measurement error, ancestry-dependent tagging
or a changing residual scale can also yield an apparent interaction.

An imputed midparent score
--------------------------

Use one target, for example the average of the two parental polygenic
scores, on a common scale. For a file from :doc:`pgs` with ``FID IID``
and either ``parental`` (sum) or ``paternal maternal``, the shortcut divides
the sum by two and matches offspring by ``IID``. The score is treated as
potentially imputed. Check the score coding, calibration and units before
using this shortcut. Robust offspring deviations are not parental scores.

.. code-block:: bash

   snipar-rdr axc --design design.sqlite --phenotypes phenotypes.tsv \
       --pheno trait_y --covariates age --parental-pgs family.pgs.txt \
       --moderator-center 0 --out pgs_interaction

To supply conditional moments explicitly, use ``--moderators``. Here ``P``
is the posterior mean of the midparent score and ``P_var`` its conditional
variance in squared midparent units. A fully observed score has variance
zero. For a measured, pre-transmission score in every family omit
``--imputed`` and the variance column.

.. code-block:: text

   family_id   P      P_var
   c0f0        0.40   0.18
   c0f1       -0.23   0.09
   c0f2        0.75   0.00

.. code-block:: bash

   snipar-rdr axc --design design.sqlite --phenotypes phenotypes.tsv \
       --pheno trait_y --covariates age --moderators parental.tsv \
       --moderator P --imputed P --moderator-center 0 --out parental

Let :math:`O` include the family genotypes and sharing information used
in a comparison. If :math:`m_f=E(C_f\mid O)`, then for every function of
the observations :math:`E\{a(O)(C_f-m_f)\}=0`. This is stronger than a
zero mean imputation error. It gives the linear term and the two products

.. math::

   E(C_f C_g\mid O) &= m_fm_g+\operatorname{Cov}(C_f,C_g\mid O),\\
   E(C_f^2\mid O) &= m_f^2+\operatorname{Var}(C_f\mid O).

The first product applies to distinct families and the second to siblings.
Do not divide the imputed values by their observed SD to compensate for
shrinkage. It changes the unit of exposure. A standard parental PGS file
usually supplies no posterior variances. The between-family analysis can
still run if the conditional error covariance across families is zero.
An imputed family needs ``P_var`` to contribute its own sibling equation.

For correlated imputation errors, supply ``--posterior-covariance pairs.tsv``
with columns ``family_id1 family_id2 P``, one unordered pair per row. Unlisted
covariances are assumed zero. For the shortcut use ``midparent_var`` and
``midparent`` as the variance and covariance column names. The file reader
checks pairwise bounds. The supplied joint distribution and its calibration
are the analyst's responsibility.

A posterior mean can be a valid *regressor* while being an invalid
*instrument*. With neither parent genotyped, the default assumes a prediction
unchanged by relabelling the genotyped siblings, including unmeasured
references. With both parents genotyped the parental score is fixed.

Using the observed parent in a duo
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Suppose the father was genotyped. His score was fixed before he passed on
one of his two copies. The prediction for the mother may depend on which
copy he transmitted. The default can use half the father's score deviation
to weight the comparison while retaining the imputed midparent score as
the predictor of genetic covariance. This removes the need to assume the
imputation was independent of the father's transmission.

With ``--parental-pgs``, keep ``FATHER_ID MOTHER_ID paternal maternal`` in
the output from ``pgs.py``. The ID for an imputed parent must be ``NA``.
The script checks parental availability against the IBD design. The
pre-transmission proxy is the sum of deviations of the *observed* parents'
scores from the specified reference divided by two. When a duo has only
a parental sum or lacks the two typing flags, its moderator instrument
defaults to zero. The family still contributes to baseline sharing and to
the response. An analysis with only duos and no such instrument cannot
identify the interaction.

For a custom table, ``P_proxy`` supplies a centered, pre-transmission proxy.
For example, with reference zero, an observed paternal score of 0.8
contributes 0.4 to the midparent score even when its posterior mean is 0.5.

.. code-block:: text

   family_id   P       P_var   P_proxy
   sib1        0.15    0.12    0
   duo1        0.50    0.08    0.40
   trio1      -0.30    0      -0.30

Use only proxies that preserve centering of transmission given the parents.
In particular, a proxy computed from the offspring's own genotype may
violate this condition. ``P_instrument`` overrides the between-family
instrument in *all* families. ``--duo-independent`` instead lets the
imputed mean weight the between-family equation in duos if independence
from the typed parent's meiosis is justified. Neither option by itself
licenses weighting sibling sharing by an imputed mean.

When is the sibling equation informative?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Sibling IBD can affect how well the parents are imputed. With ``P_var``
but no independent proxy the software uses one unweighted sibling
equation. This estimates a free, constant sibling excess and leaves the
three between-family point estimates unchanged. With a proxy, its linear
and quadratic terms can weight the sibling equation. The response still
uses the posterior mean and posterior second moment. Without posterior
variances the PGS shortcut can use the sibling pairs with two explicitly
observed parents. Check ``sibling_pairs_used``, ``sibling_moments`` and
``parental_proxy`` in the analysis JSON. All eligible families still
enter the comparison between families.

These models assume that the response coefficients apply across the
families compared. They cannot correct a misspecified imputation model
or distinguish all causes of excess sharing within sibships.

Inference and limitations
-------------------------

``axc_p`` tests both interaction coefficients jointly using a two-sided,
two-degree-of-freedom Wald statistic. The signed estimates are unconstrained.
A false ``genetic_covariance_psd`` indicates that the point estimates cannot
form a genetic covariance matrix. Interpret them with their joint errors.
``*.axc_covariance.tsv`` gives the complete parameter covariance on both
scales. ``*.axc.json`` also retains the moment vector, first stage, score
covariance, coefficients, denominator terms, conditioning and sample counts.

These are working SEs. Products involving the same two nuclear families are
combined before computing their variance, as are repeated sibling pairs
in the same family. The calculation treats different family-pair scores
as uncorrelated. It does not cover general dependence among extended
relatives, uncertainty in estimated posterior moments or weak instruments.
A nearly singular stage or missing exposure variation can prevent a fit.
A significant result needs replication with a prespecified exposure and
an appropriate covariance model for the study.
