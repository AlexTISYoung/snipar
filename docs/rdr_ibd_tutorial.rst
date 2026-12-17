An IBD analysis of simulated families
======================================

A pair of siblings has inherited different mixtures of their parents'
chromosomes. If one sibling has no phenotype, their genotype can still
help us recognize the other sibling's transmission. This example follows
both types of contribution into a single estimate of heritability.

Run the example
---------------

With SNIPar installed, download the
:download:`IBD example script <examples/grdr_ibd_tutorial.sh>`. It uses
Python and the installed ``snipar-rdr`` command. No cohort files or external
IBD caller are needed. Run it from a directory in which you can create a
new subdirectory.

.. code-block:: bash

   bash grdr_ibd_tutorial.sh
   cd grdr_ibd_demo

The script runs every step below. To repeat it, give the script a new
directory name. The example supplies perfect founder sharing on a single
simulated chromosome. It tests the analysis after segment calling.
For a cohort starting with phased BGEN or VCF, first
:ref:`prepare SNIPar sibling states and hap-IBD segments <rdr_ibd_inputs>`.

1. Count informative relatives
------------------------------

The pedigree contains 36 independent groups, each with six nuclear
families. Open ``plan.json`` and look for the counts for ``trait_y``.

.. literalinclude:: examples/grdr_ibd_tutorial.sh
   :language: bash
   :start-after: # 2. Screen candidate outcomes and inspect study family counts
   :end-before: # 3.

There are 360 measured offspring. Of these, 144 have neither parent
genotyped, 108 have one and 108 have both. The 144 measured sibling pairs
provide 144 independent within-family contrasts. In each family with
three genotyped children, one has no phenotype. That child enters the
genotype mean but contributes no phenotype product.

2. Construct and check the IBD design
-------------------------------------

.. literalinclude:: examples/grdr_ibd_tutorial.sh
   :language: bash
   :start-after: # 3. Build the IBD design with HBD and partial origins
   :end-before: # 5.

``segments.tsv`` records shared haplotypes. ``origins.tsv`` identifies
the transmitted copy of a genotyped parent on supported intervals.
The mask, origins, HBD and segments all use centimorgans. Here the two
parents share no founder copies within a family, so ``hbd.tsv`` has only
a header. In a cohort, supply the results of an actual HBD analysis.

The file ``balance.tsv`` compares transmission sharing with parental
sharing in complete families. Check this file before interpreting an
estimate. A small mean imbalance alone cannot validate segment calling.

3. Fit the trait and inspect uncertainty
----------------------------------------

.. literalinclude:: examples/grdr_ibd_tutorial.sh
   :language: bash
   :start-after: # 5. Fit the pooled estimate and its working standard error
   :end-before: # 6.

Read the ``joint12`` row of ``ibd_fit.estimates.tsv``. For the supplied
seed, the estimated heritability is about 0.051 (working SE 0.393).
A wide interval is expected here. The simulation is deliberately small.

In ``ibd_fit.qc.json``, check that ``joint12_estimator`` is ``one_step``
and ``joint12_component_count`` is 11. Then look at ``weights.joint12``. A sibling comparison
and a between-family comparison can involve the same child. The weights
allow for that overlap. Inspect the actual algorithm in
``working_component_diagnostics.pair_evaluation.contrast_solver``.
The 144 contrasts in this example use the exact solver.

The command name stays the same across releases. In this example,
``weights.joint12`` has 11 entries, including ``trio_rdr`` and ``rdr_fisher``.
The regression between distinct complete families is reserved for the
comparison in step 5.

4. Prepare a local summary
---------------------------

.. literalinclude:: examples/grdr_ibd_tutorial.sh
   :language: bash
   :start-after: # 6. Prepare a summary for review under local disclosure rules
   :end-before: python -

``review_summary.json`` describes a pilot analysis. The command writes
a local file. Apply your study's disclosure rules before sharing results.

5. Compare the two sources of inheritance
------------------------------------------

.. literalinclude:: examples/grdr_ibd_tutorial.sh
   :language: bash
   :start-after: # 7. Replay the paired comparison, then test a measured family exposure.
   :end-before: python -

Open ``ibd_fit.sharing.tsv``. The sibling estimate is 0.322 (SE 0.536).
The between-family estimate is −0.151 (SE 0.563). Both use the same
outcome and some of the same children. Subtract twice their sampling
covariance (−0.000504) from the sum of their sampling variances.
Taking the square root gives the SE of 0.779 for the difference of
0.473. The test of equality gives *P* = 0.543.

The first ``sharing-test`` command recovers this row from the saved fit.
The second omits the comparison of :ref:`sibling differences across
families <rdr_sibling_differences>`. In ``original.sharing.tsv`` the
sibling estimate is still 0.322. The between-family estimate becomes
0.436 (SE 0.638), giving a difference of −0.114 (SE 0.833).
The extra equation received weight 0.380 in the default between-family
estimate. Adding it changed the difference by 0.587 (paired SE 0.301).

The common estimate in ``ibd_fit.estimates.tsv`` is unchanged. It already
uses the likelihood of sibling contrasts, which contains both sources of
sharing. This example uses a single simulated chromosome.

The last command uses a simulated exposure shared by the siblings.
Read the two-parameter test in ``exposed.axc.json``. Here the exposure has
no effect by construction. This experimental analysis asks whether genetic
effects vary with that particular exposure. The paired test above asks the
broader question of whether the two estimates differ. See
:doc:`rdr_axc` for the assumptions for imputed parental scores.

.. _rdr_sibling_example:

Optional check with siblings alone
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In this simulation, the children in families ``f0`` and ``f5`` have
neither parent genotyped. To see how the choice of estimate depends on
the measured sample, run these commands from ``grdr_ibd_demo``. The
filter uses the ID convention in this example only.

.. code-block:: bash

   awk 'NR == 1 || $1 ~ /f[05]k/' phenotypes.tsv > siblings.tsv
   snipar-rdr joint12 --design design.sqlite --phenotypes siblings.tsv \
       --pheno trait_y --covariates age --out siblings_auto
   snipar-rdr joint12 --design design.sqlite --phenotypes siblings.tsv \
       --pheno trait_y --covariates age --one-step --out siblings_one

Both runs use 144 measured offspring in 72 sibships. In
``siblings_auto.qc.json``, ``joint12_estimator`` is ``sibling_only``.
Read ``siblings_auto.components.tsv`` across each row.

* ``joint12_weight`` gives about 0.057 to the squared sum and 0.943 to
  sibling-contrast REML. Their combined estimate is −0.031 (SE 0.649).
* ``within_weight`` combines the squared difference, the squared sum and
  the whole-sibship covariance score. ``between_weight`` combines
  ``sib_sib`` and ``measured_siblings``. These two scores differ because
  the third child in each ``f5`` family has a genotype but no phenotype.

The explicit ``--one-step`` fit combines five scores and gives −0.004
(SE 0.638). The two ``*.sharing.tsv`` files give the same within-minus-
between difference of 0.700 (SE 1.624). This small example illustrates
which scores enter each estimate. See :ref:`the larger simulations
<rdr_sibling_only>` for the precision comparison.

6. Combine results across studies
----------------------------------

This pilot covers only one chromosome. Use two invented genome-wide
studies to see how differences in precision affect the meta-analysis.

.. literalinclude:: examples/grdr_ibd_tutorial.sh
   :language: bash
   :start-after: # 8. A separate illustration using two independent, invented studies.
   :end-before: python -

Inspect ``check.ibd_meta.tsv``. The common estimate is 0.50 (SE 0.071).
The separate estimates are 0.78 (SE 0.089) and 0.22 (SE 0.089).
Each study gives a difference of 0.20. The paired analysis therefore
gives 0.20 (SE 0.145), even though the two separate meta-estimates
differ by 0.56. Open ``check.ibd_meta_matched.tsv`` to see how this
works. With the same weights of 0.70 for X and 0.30 for Y on each
side, the estimates are 0.48 and 0.28. Check all four sets of weights
in ``check.ibd_meta_weights.tsv``. For reviewed cohort reports and
multiple outcomes see :doc:`rdr_sharing`.

See the :doc:`IBD method guide <rdr>` for the input columns, the
definition of each comparison and the whole-genome workflow. To see what
an array adds, continue to :doc:`rdr_joint_tutorial`.
