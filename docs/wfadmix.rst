Ancestry and PC transmission scores with pgs.py
===============================================

A genotyped mother can transmit a chromosome with more ancestry from one
source than her two copies carry on average. The child's overall ancestry
and the mother's overall ancestry alone cannot tell us which segments she
transmitted. With phased genotypes and local ancestry calls,
``pgs.py --transmission score`` measures this transmission directly.
For a PC defined by fixed marker loadings, use ``pgs.py --transmission pc``.

Choose the input for your analysis
----------------------------------

* **Local ancestry.** Supply a phased VCF, a map and calls in the same
  haplotype order. Use ``score`` to produce ``scores.tsv`` and check
  ``diagnostics.json`` before analysing phenotypes.
* **Projected PCs.** Supply a phased VCF and loadings trained in independent
  families. A map or saved orientation identifies the transmitted copies.
  Local ancestry calls are unnecessary. The ``pc`` command writes
  ``scores.tsv`` and ``pc.json``.
* **Existing individual scores.** For GRDR you can provide global ancestry
  fractions or projected PCs by IID directly. Sibling differences and
  complete trios can identify contrasts from these inputs. To use a
  singleton duo for the ancestry slope, supply the observed parent's
  transmitted score as well.

For a quantitative trait, ``pgs.py --transmission fit`` estimates the
within-family effects of the requested axes jointly. To estimate
heritability, pass the corresponding score table directly to
``snipar-rdr joint12`` using ``--ancestry-proportions`` or ``--pc-scores``.
GRDR estimates the slopes on its own analysis sample. The separate
``fit`` step is optional. See :ref:`ancestry adjustment in GRDR <rdr_ancestry>`.

Use ``pgs.py --transmission --help`` to list the commands and
``pgs.py --transmission score --help`` for a command's arguments.
For conventional allele weights, see :doc:`pgs`.

Worked examples
---------------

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

After installing SNIPar, run these commands from the checkout root.
The example runner, synthetic data generators and benchmarks are in
``examples/wfadmix``. Run ``python run.py --help`` from that directory
to see the available experiments.

.. code-block:: bash

   cd examples/wfadmix
   bash scripts/workbench_pipeline.sh demo runs/demo
   python run.py learn demo --out runs/learned
   cat runs/learned/audit.json

The shell script tests the batch driver. The example runner fits one model on 180 unrelated synthetic genomes and projects 120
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
  run ``python run.py chromosome simulate`` and ``python run.py chromosome run``.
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
* ``python run.py equilibrium`` simulates up to 20 generations including
  the final children. Inspect continuous tract lengths, variances and
  window comparisons. The joint assortment example passed only nine
  of 26 stability checks.

Run the known-tract example
---------------------------

Run from ``examples/wfadmix`` with fresh output directories.
All people and genotypes in this example are simulated.

.. code-block:: bash

   python run.py workbench demo --out toy
   p=toy/prepared
   pgs.py --transmission score --king toy/king.kin0 --agesex toy/agesex.txt \
     --vcf "$p/phased.vcf" --map "$p/map.tsv" --calls toy/truth.tsv \
     --sources A B --out analysis
   pgs.py --transmission fit --scores analysis/scores.tsv --axes A --baseline B \
     --phenofile toy/phenotype.txt --scale_phen --out analysis/estimates.json

Replace ``--king toy/king.kin0 --agesex toy/agesex.txt`` with
``--pedigree toy/pedigree.txt`` to use the known pedigree.
The 48 families contribute 88 children. With true ancestry and inferred
origin the pooled estimate is 2.428 phenotype SD for A replacing B.
Its SE is 0.723 and its 95% interval spans 0.973 to 3.884. The synthetic
trait has a deliberately large effect. Its units are per 100 percentage
points. Change to ``examples/wfadmix`` and run ``bash scripts/demo.sh``
to compare calls, PC scores and deliberately switched haplotypes.

Prepare the analysis
--------------------

* ``phase``, ``score`` and ``pc`` use the same observed pedigree reader as
  :doc:`pgs`. Provide ``--pedigree`` (FID IID FATHER_ID MOTHER_ID) or
  ``--king`` (ID1 ID2 InfType) with ``--agesex`` (IID age sex, M/F).
  Use 0 for an unknown parent. Use stable distinct IDs for untyped
  parents to identify full siblings. FID alone cannot establish sibship.
  The VCF determines which parents have genotypes. With ``--keep``, list
  one proband IID per line. Parents remain available even when unlisted.
  Choose disjoint nuclear families, retaining each person only once.
* ``workbench prepare`` and ``workbench pipeline plan`` support the same
  pedigree choices. The v9 driver additionally screens relationships and
  can retain an identified parent of unknown role in its internal roster.
  Supply ``--families`` only to replay an existing roster. No custom family
  table is required for standard SNIPar inputs.
* For fresh calls use ``pgs.py --transmission phase`` with the same relationship
  options as ``score``. Run ancestry inference on its output
  ``phased.vcf``. Supply this VCF and ``--phase-dir`` to ``score`` with
  unchanged pedigree and map. Do not apply saved orientations to calls
  on a different copy order. The demo above uses pre-existing truth calls
  on the unmodified input VCF.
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
  follow the order of the requested axes. Use ``--phenofile`` with ``--pheno`` or ``--phen_index``,
  ``--missing_char``, ``--covar`` and ``--scale_phen`` as in the PGS
  workflow. Scaling divides by the SD of matched offspring outcomes
  before exposure QC. Reuse the same score file across outcomes. See
  :download:`the input and concordance audit <../examples/wfadmix/docs/native.md>`.
* ``pc`` projects fixed loadings in diploid and haploid units and optionally
  fits a separate parent-outcome model. Use ``--map`` or the orientation
  file from the matching phased analysis. See :doc:`pgs` for conventional
  scores. The :download:`PC worked example <../examples/wfadmix/docs/pc.md>`
  shows how to check centering with ``python run.py compare-pgs`` and how to
  compare the two score tables without changing the input files.

What contributes information?
------------------------------

Trios supply the child's fraction conditional on both parental fractions.
For a duo, use half the transmitted haplotype fraction conditional on the
observed parent. For siblings lacking usable parental transmissions,
subtract the sibship means from both phenotype and ancestry. Each family
contributes once to the pooled fit. The comparison fits overlap and must
not be meta-analyzed as independent. This implementation uses a shared
linear slope with stratum-specific nuisance controls and a family sandwich.
When relatives cross family boundaries, ``pgs.py --transmission fit --grm pairs.seg`` adds a sparse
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


Interpretation checks
---------------------

From ``examples/wfadmix``, run a short check with

.. code-block:: bash

   python run.py simulate --families 200 --reps 10 --scenarios baseline null --out trial

Use more repetitions for a coverage study. The ``python run.py mcps``
benchmark uses a separately supplied supplementary workbook and the optional
``admix-benchmark`` dependency.

See :download:`three simulation audits <../examples/wfadmix/audits/README.md>`.
A PC can vary within a family when the focal source fraction is constant.
Pass ``--ancestry analysis/scores.tsv --source A`` to ``pc`` to inspect
paired raw contrasts by design. Small realized contrasts are descriptive,
not eligibility criteria. Calibrate any ancestry threshold on held-out
families before looking at outcomes. Selection of the first mixed couples
can change the mean genetic gap among the haplotypes that segregate.
