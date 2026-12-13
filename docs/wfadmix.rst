Inherited ancestry within families
==================================

Use ``snipar-admix`` for quantitative traits in disjoint nuclear families.
It estimates the association with inheriting more ancestry from one
inferred source in place of a baseline source, holding the remaining
fractions fixed. It can also score a fixed PC axis in parents and children.
It requires no imputed parental ancestry.

Run the example
---------------

Install SNIPar from this branch and run the commands in an empty directory.
All people and genotypes in this example are simulated.

.. code-block:: bash

   snipar-admix workbench demo --out toy
   p=toy/prepared
   snipar-admix score --families "$p/families.tsv" --vcf "$p/phased.vcf" \
     --map "$p/map.tsv" --calls toy/truth.tsv --sources A B --out analysis
   snipar-admix fit --scores analysis/scores.tsv --axes A --baseline B \
     --out analysis/estimates.json

The 48 families contribute 88 children. With true ancestry and inferred
origin, the pooled estimate is 9.463 simulated cm for a change of 1.0 in
fraction A in place of B. Multiply the coefficient, SE and interval limits
by 0.1 for a 10 percentage point change. The result is 0.946 cm with a
95% interval of 0.379 to 1.513. In a source checkout, change to
``examples/wfadmix`` and run ``bash scripts/demo.sh`` to compare this
with FLARE calls, two PC axes and deliberately switched haplotypes.

Prepare the analysis
--------------------

* ``workbench prepare`` uses a screened sample list, relationship table,
  SNP manifest, genetic map and phased biallelic VCF. Families must be
  disjoint and siblings must share both parents. An untyped parent has an
  empty ID. Set the role to ``unknown`` if the genotyped parent's identity is
  known without a supported maternal or paternal label.
* ``lai convert --input calls.anc.vcf.gz --phased phased.vcf --out calls.tsv.gz``
  checks the phase against the input VCF. Use the same build, markers,
  allele order, samples, haplotypes and source definitions throughout.
  Supply external calls with columns ``chrom pos sample hap1 hap2 conf1 conf2``
  as tab-separated text in marker order. Explicitly request ``--allow-hard``
  on conversion when only hard calls are available.
* ``score`` uses genotype transmission anchors and a two-state switch model.
  To use the :ref:`joint sibling probabilities <ibd_typed_parents>`, add
  ``--joint 'family@.ibd.posterior.hdf5'`` and keep the paired origin files.
  The adapter checks the original phased genotypes. It uses the anchor
  model at sites lacking a unique joint fit. Review ``diagnostics.json``
  and coverage columns before fitting.
* ``fit`` estimates all requested slopes together, with family-clustered
  uncertainty. Pass every source except the omitted baseline in ``--axes``.
  For more than two sources, e.g. ``--axes A C --baseline B``, coefficients
  follow the order of the requested axes. Numeric child covariates can
  be passed in the family file and specified using ``--covariates``.
* ``pc`` projects fixed loadings in diploid and haploid units and optionally
  fits a separate parent-outcome model. Use ``--map`` or the orientation
  file from the matching phased analysis. See :doc:`pgs` for conventional
  score analysis and the reference-centering distinction in the example.
* ``simulate --families 200 --reps 10 --scenarios baseline null --out trial``
  gives a quick code check. Use more repetitions to study coverage.
  The ``mcps`` command uses a separately supplied supplementary workbook
  and the optional ``admix-benchmark`` dependency.

What contributes information?
------------------------------

Trios supply the child's fraction conditional on both parental fractions.
For a duo, use half the transmitted haplotype fraction conditional on the
observed parent. For siblings lacking usable parental transmissions,
subtract the sibship means from both phenotype and ancestry. Each family
contributes once to the pooled fit. The comparison fits overlap and must
not be meta-analyzed as independent. This implementation uses a shared
linear slope with stratum-specific nuisance controls and a family sandwich.
It differs from the mixed models used for SNPs in SNIPar.

Under heterogeneous effects the informative transmissions weight families
unequally. Recruitment, sibling effects, phase errors and mismatched source
panels can change the slope. A within-family association does not quantify
an inherent difference between people or populations.

The `source example and methods <https://github.com/AlexTISYoung/snipar/tree/development/audit-performance/examples/wfadmix>`_
include the Workbench protocol, the model equations, simulation results,
local ancestry benchmarks and the parental transmission checks.
