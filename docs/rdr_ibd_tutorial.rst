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
seed, the estimated heritability is about 0.086 (working SE 0.390).
A wide interval is expected here. The simulation is deliberately small.

In ``ibd_fit.qc.json``, look at ``weights.joint12``. A sibling comparison
and a between-family comparison can involve the same child. The weights
allow for that overlap. Inspect the actual algorithm in
``working_component_diagnostics.pair_evaluation.contrast_solver``.
The 144 contrasts in this example use the exact solver.

4. Prepare a local summary
---------------------------

.. literalinclude:: examples/grdr_ibd_tutorial.sh
   :language: bash
   :start-after: # 6. Prepare a summary for review under local disclosure rules
   :end-before: python -

``review_summary.json`` describes a pilot analysis. The command writes
a local file. Apply your study's disclosure rules before sharing results.

See the :doc:`IBD method guide <rdr>` for the input columns, the
definition of each comparison and the whole-genome workflow. To see what
an array adds, continue to :doc:`rdr_joint_tutorial`.
