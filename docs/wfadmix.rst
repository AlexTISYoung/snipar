Inherited ancestry within families
==================================

Use ``snipar-admix`` for quantitative traits in disjoint nuclear families.
It estimates the association with inheriting more ancestry from one
inferred source in place of a baseline source, holding the remaining
fractions fixed. It can also score a fixed PC axis in parents and children.
It requires no imputed parental ancestry.

Development release · 13 December 2026
--------------------------------------

Download the :download:`one-page release note <../examples/wfadmix/docs/WFAdmix-release-note.pdf>`
or the :download:`illustrated guide <../examples/wfadmix/docs/WFAdmix-guide.pdf>`.
The guide follows statistically phased VCFs through pedigree phasing and
local ancestry inference to joint estimates. The worked chromosome 22
example draws public 1000 Genomes haplotypes for 150 simulated families.
The guide also includes a sparse GRM analysis, a 20-generation mating
experiment and an All of Us v9 protocol. No participant analysis was run.

.. image:: ../examples/wfadmix/docs/WFAdmix-workflow.svg
   :alt: Learn shared components and phase by pedigree, infer copy-specific ancestry, then fit transmission contrasts.
   :width: 100%

Start without source labels
---------------------------

After installing this development checkout, run these commands from its root.

.. code-block:: bash

   cd examples/wfadmix
   bash scripts/workbench_pipeline.sh demo runs/demo
   snipar-admix learn demo --out runs/learned
   cat runs/learned/audit.json

The first command after changing directories tests the batch driver. The
second fits one model on 180 unrelated synthetic genomes and projects 120
families. It recovers three components for this seed. Another simulation
selected four despite three generating sources. Check source stability on
independent samples and marker panels. One supported source leaves no
contrast. Keep single-source people in a mixed sample and check rank.

The driver uses ``phase`` to order child copies before ``learn project``.
Use ``score --phase-dir`` with the corrected VCF to retain the original
assignment uncertainty. See the guide for the native joint posterior
option, a fixed FLARE comparison and the required file schemas.

Compare calls and estimates
---------------------------

* From the example directory, follow the :download:`chromosome experiment
  <../examples/wfadmix/docs/chromosome.md>` to obtain public inputs and
  run ``snipar-admix chromosome simulate`` and ``chromosome run``.
  Use ``learn-panel`` to export candidate donors after discovery.
* Compare FLARE, RFMix and :download:`Gnomix <../examples/wfadmix/docs/gnomix.md>`
  on the same families. For Gnomix run with rephasing disabled and use
  ``lai gnomix`` on its paired MSP and FB files with the producer's run
  manifest and exact query VCF. The Gnomix comparison is a separate
  chromosome example. The Workbench driver supports the native frequency
  model and a fixed FLARE model. The native frequency baseline fragmented
  dense chromosome 22 haplotypes even when K was selected correctly.
* For two sources, use ``pgs-export`` on integrated scores when the roles
  of typed parents are verified. Pass the resulting scores and phenotype
  file to :doc:`pgs` with ``--robust``. Leave both scaling flags off.
  See the :download:`native comparison <../examples/wfadmix/docs/pgs_bridge.md>`.
  For K > 2 fit the K − 1 axes jointly, with one omitted component.
* ``snipar-admix equilibrium`` simulates up to 20 generations including
  the final children. Inspect continuous tract lengths, variances and
  window comparisons. The joint assortment example passed only nine
  of 26 stability checks.

Run the known-tract example
---------------------------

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
fraction A in place of B. Its SE is 2.819 and its 95% interval is 3.791 to
15.134 cm. Report every ancestry effect per full 100 percentage point
substitution. In a source checkout, change to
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
When relatives cross family boundaries, ``snipar-admix grm`` adds a sparse
relationship kernel alongside the family and residual variance components.
Use the same score file and supply ``--grm`` with one coefficient of
relationship per pair of children. See the guide for model checks and
the alternative connected-component intervals.

Under heterogeneous effects the informative transmissions weight families
unequally. Recruitment, sibling effects, phase errors and mismatched source
panels can change the slope. A within-family association does not quantify
an inherent difference between people or populations.

The `source example and methods <https://github.com/AlexTISYoung/snipar/tree/development/audit-performance/examples/wfadmix>`_
include the Workbench protocol, the model equations, simulation results,
local ancestry benchmarks and the parental transmission checks.
