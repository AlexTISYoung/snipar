An array and segment IBD in the same families
=============================================

If a causal variant is absent from an array, SNPs on the array may still
predict it. What changes when we fit the measured SNPs and the IBD
segments together? This example compares the two analyses on exactly
the same offspring.

Run the example
---------------

Download the :download:`array and IBD script <examples/grdr_snp_ibd_tutorial.sh>`.
Run it in a SNIPar environment with Bash, Python and ``snipar-rdr``
available. It creates a new directory and compares the three fits.

.. code-block:: bash

   bash grdr_snp_ibd_tutorial.sh
   cd grdr_snp_ibd_demo

The simulation draws alleles on shared haplotypes. It writes 120 common
SNPs to ``chip.vcf`` and withholds another 120 variants with simulated
frequencies between 2% and 10%. Both sets have the same expected sum of
squared standardized effects. Their realized contributions can differ.

1. Match the two sources of sharing
-----------------------------------

.. literalinclude:: examples/grdr_snp_ibd_tutorial.sh
   :language: bash
   :start-after: # 2. Build IBD segregation cache and diploid IBD GRM
   :end-before: # 3.

``design.sqlite`` records the family comparisons. ``diploid.npz`` gives
the matching diploid IBD matrix. Both use the same mask and HBD data.
The segment calculation needs ``origins_cm.tsv`` in centimorgans. The
marker calculation below uses ``origins_bp.tsv`` in base pairs on the
VCF build. Keep the two coordinate systems distinct.

2. Compare SNP-only and joint estimates
---------------------------------------

.. literalinclude:: examples/grdr_snp_ibd_tutorial.sh
   :language: bash
   :start-after: # 3. Build family-centered SNP matrices and fit Joint SNP + Residual IBD model
   :end-before: # 4.

The native IBD equation uses the same :ref:`mixed-family pooling rule
<rdr_converged_nine>` as ``joint12`` on these offspring.
Read ``joint_fit.fitted_components.tsv``. With the supplied seed, the
rounded results are

.. list-table::
   :header-rows: 1
   :widths: 33 15 15 37

   * - Parameter
     - Estimate
     - SE
     - Interpretation
   * - ``snp_only``
     - 0.292
     - 0.181
     - Array fitted alone
   * - ``common_snp``
     - 0.273
     - 0.184
     - Array conditional on IBD
   * - ``residual_ibd``
     - 0.495
     - 0.540
     - Remaining coefficient on IBD
   * - ``total``
     - 0.767
     - 0.533
     - Sum of the two joint coefficients

The fitted total uses the coefficients before rounding,
:math:`0.27294 + 0.49450 = 0.76744`. The SNP-only estimate is
already a separate fit. The residual IBD coefficient can include
imperfect tagging and model error. It cannot by itself identify the
variance of all withheld variants.

Open ``joint_fit.fitted_covariance.tsv``. If the two joint estimates
have sampling covariance :math:`c`, the standard error of the sum is
:math:`\sqrt{0.184^2+0.540^2+2c}`. The file also accounts for the
overlap with the array-only estimate. The change in the array
coefficient was approximately −0.019 (SE 0.022).

3. Repeat from the VCF without storing SNP matrices
---------------------------------------------------

.. literalinclude:: examples/grdr_snp_ibd_tutorial.sh
   :language: bash
   :start-after: # 4. Run matrix-free randomized marker estimator (snp-rhe) directly on chip.vcf + IBD design
   :end-before: # 5.

Alternatively, reuse the K and Q matrices prepared above. This calculates
the same randomized point estimates and fitted SEs without reopening the
VCF or the origin file. The joint fit still needs its IBD design and GRM.

.. literalinclude:: examples/grdr_snp_ibd_tutorial.sh
   :language: bash
   :start-after: # 5. Repeat the randomized fit using the matrices from step 3
   :end-before: python -

The script checks agreement between ``rhe_saved/fitted_components.tsv``
and the streamed results, allowing for rounding in the stored matrices.
Compare ``rhe_fit/fitted_components.tsv`` with the first fit. The
randomized calculation gave 0.770 (SE 0.530) for the total here.
The difference between numerical algorithms on one simulated trait
does not measure bias or interval coverage. Use the
:doc:`randomized method guide <rdr_randomized>` for numerical checks.

The :doc:`marker guide <rdr_snp>` extends this example to frequency
and LD bins. For two or more phenotypes, reuse the array matrices in
:doc:`rdr_correlations`.
