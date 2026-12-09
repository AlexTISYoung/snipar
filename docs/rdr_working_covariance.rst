Genome-wide IBD working standard errors
=======================================

For a quantitative trait, ``snipar-rdr joint12 --ibd-working-se`` adds a model-based standard error for the pooled estimate and, when requested, the origin-weighted estimate. It retains the original score weights and grouped-jackknife calculation. The method takes the observed diploid IBD matrix, including the individual HBD diagonals and the same sibling IBD observations used by the analysis.

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite --grm diploid.npz \
       --phenotypes traits.tsv --trait height --covariates age sex \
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
