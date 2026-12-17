.. _rdr_joint12:

Heritability from observed segregation in relatives
===================================================

Use ``snipar-rdr joint12`` to estimate direct additive variance
from IBD in genotyped siblings, parent–offspring duos and
complete trios. The phenotype belongs to the offspring. An observed parent or
sibling can contribute segregation information without having a phenotype.
The analysis requires a common genetic map and phased IBD tracts. The
one-parent contribution also needs intervals on which the child's transmitted
copy from the typed parent can be oriented.

For quantitative and binary traits, see :doc:`rdr_binary` for ancestry
PC adjustment, automatic liability conversion and population prevalence.
For an outcome retaining population differences, see
:ref:`inherited ancestry and population heritability <rdr_ancestry>`.
For common arrays or frequency- and LD-binned WGS, see the
:ref:`SNP-only and joint SNP–IBD analysis <rdr_snp>`.

Analysis workflow and choosing an estimator
-------------------------------------------

.. _grdr_workflow_overview:

.. figure:: figures/grdr_pipeline_overview.svg
   :alt: Starting from phased BGEN or VCF, SNIPar full-sibling states enter snipar-rdr design through --sibling-states. After duoHMM, hap-IBD supplies --segments and --hbd. Use design.sqlite with phenotypes in joint12.
   :width: 100%

   **GRDR from phased genotypes.** :ref:`Prepare sibling and haplotype IBD calls <rdr_ibd_inputs>`
   once per cohort. Both enter the same :ref:`design command <rdr_design_fit>`.
   Reuse the design for each trait, including when different relatives
   have phenotypes. The lower panel shows the separate marker analyses.

.. figure:: figures/grdr_decision_tree.svg
   :alt: Decision guide mapping family structures and genetic targets to snipar-rdr subcommands
   :width: 100%

   **Choosing an analysis.** Choose the genetic quantity and family design. The software selects a numerical method for the measured sample.

.. list-table:: Preferred GRDR estimator by observation design
   :header-rows: 1
   :widths: 30 34 36

   * - Cohort family design
     - Recommended primary command
     - Notes & paired evidence
   * - Mixed 0-, 1-, and 2-parent nuclear families (unknown trait architecture)
     - ``snipar-rdr joint12`` (default ``--trio-score adjusted``)
     - Uses the measured family composition to select trio convergence or separate parental-origin weights. Other mixtures use the one-step pool with iterated sibling-contrast REML. The software selects the solvers automatically. Use ``--ibd-working-weights`` with ``--grm`` for a separate covariance analysis.
   * - Pure full-sibling pairs/sibships (neither parent genotyped)
     - ``snipar-rdr joint12`` with sibling means
     - For quantitative traits, combine the squared-sum regression and sibling-contrast REML. Keep the separate within- and between-family estimates for the test. See :ref:`sibling-only samples <rdr_sibling_only>`.
   * - Singleton parent–offspring duos + complete trios (one child per family)
     - ``snipar-rdr joint12`` (automatic selection)
     - Uses the reduced design (``duo_duo``, ``duo_trio``, ``rdr_fisher``/``trio_rdr``) to avoid near cancellation of correlated estimates.
   * - Complete trios with one child per family
     - ``snipar-rdr joint12`` with a complete-trio design
     - Use the four-component RDR likelihood. In the single-child simulation with parental effects, convergence improved information by 9.8% over one step.
   * - Typed SNP array or WGS bins + segment IBD
     - ``snipar-rdr snp-grm`` + ``snp-fit --design ... --grm ...`` (or ``snp-rhe`` with genotypes or ``--matrices``)
     - Fit measured variant and residual IBD coefficients. Fitted genomic SEs are the default. The residual coefficient can reflect imperfect tagging or model mismatch.
   * - Trait pairs in independent cohorts
     - ``snipar-rdr snp-rg`` → ``snp-rg-report`` → ``snp-rg-meta``
     - Pools signed ``(h2_1, c_12, h2_2)`` vectors via 3×3 GLS across cohorts prior to taking the correlation ratio.

For the full set of commands and output checks, see the
:doc:`simulated IBD tutorial <rdr_ibd_tutorial>`.

.. figure:: figures/grdr_segregation_and_joint12.svg
   :alt: The mixed-family fit combines three within-sibship estimates, two complete-trio estimates, five between-family transmission regressions and sibling-contrast REML.
   :width: 100%

   **How GRDR combines information in a mixed sample.** We divide the available estimates of direct additive variance by the same phenotype variance :math:`\widehat{V}_P` and combine them by generalized least squares.

Summary of ``snipar-rdr`` subcommands
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Each command takes an output file, prefix or new directory. Check the
second column before reusing a path.

.. list-table:: Master ``snipar-rdr`` subcommand reference
   :header-rows: 1
   :widths: 18 16 14 52

   * - Subcommand
     - ``--out`` type
     - Needs ``--grm``?
     - Purpose
   * - ``screen``
     - New directory
     - No
     - Screen candidate traits and trait pairs for eligible family sample sizes and null information.
   * - ``plan``
     - Single file (``.json``)
     - No
     - Count S/D/T family rosters, forecast precision and estimate SNP matrix disk/RAM budgets.
   * - ``design``
     - Single file (``.sqlite``)
     - No
     - Build reusable phenotype-independent SQLite cache of observed IBD moments with ``--hbd``.
   * - ``pack``
     - Single file (``.sqlite``)
     - No
     - Convert a legacy schema-1 SQLite design into lossless 25-byte CRC32 ``pair_blocks`` (schema 2).
   * - ``add-hbd``
     - Single file (``.sqlite``)
     - No
     - Attach observed HBD tracts to an existing design copy to enable self-relatedness-adjusted sibling predictors.
   * - ``balance``
     - Single file (``.tsv``)
     - No
     - Phenotype-free diagnostic checking signed transmission sharing against parental relatedness in complete trios.
   * - ``mask-parents``
     - File prefix
     - No
     - Audit segregation calibration by masking one or both typed parents in complete trios.
   * - ``reml-grm``
     - Single file (``.npz``)
     - Produces it
     - Stream haplotype IBD segments and HBD into a sparse CSR diploid relatedness matrix.
   * - ``joint12``
     - File prefix
     - Optional
     - **Primary IBD GRDR estimator.** For a current design with HBD, the default fit reads the design directly. Fitted IBD weighting or SEs require ``--grm``.
   * - ``reml-prepare``
     - New directory
     - Yes
     - Precompute contrast and missing-parent-nullspace REML operators on a shared phenotype mask.
   * - ``reml``
     - Single file (``.json``)
     - Yes
     - Fit standalone family or complete-trio restricted maximum likelihood to convergence.
   * - ``report``
     - Single file (``.json``)
     - No
     - Validate matching roster/variance provenance across IBD and marker fits and prepare a cohort summary for local disclosure review.
   * - ``snp-grm``
     - New directory
     - No
     - Build standardized diploid ``K.npy`` and family-centered ``Q.npy`` kernels (1-bin array or multi-bin WGS manifest).
   * - ``snp-fit``
     - File prefix
     - For joint IBD
     - Fit exact tiled marker-only or joint marker + residual IBD heritability with fitted genomic SEs by default.
   * - ``snp-rhe``
     - New directory
     - For joint IBD
     - Use :ref:`saved SNP matrices <rdr_randomized_matrices>` or stream genotypes twice for fitted genomic SEs (once with ``--working-se``).
   * - ``snp-rg``
     - New directory
     - For joint IBD
     - Estimate bivariate segregation genetic covariance and correlation across trait pairs batched by missingness mask.
   * - ``snp-rg-report``
     - New directory
     - No
     - Package local bivariate inventory or signed ``(h2_1, c_12, h2_2)`` triples and 3×3 covariances for review.
   * - ``snp-rg-meta``
     - New directory
     - No
     - Pool signed 3×3 covariance triples across independent cohorts by GLS prior to forming ``r_g``.
   * - ``fit`` / ``joint``
     - File prefix
     - Optional
     - Legacy diagnostic fits. The historical ``joint`` row can combine up to 11 equations.

Memory for complete trios
~~~~~~~~~~~~~~~~~~~~~~~~~~

The two trio regressions store sparse sharing while including zero-sharing
pairs in the intercept. The covariance calculation has a separate memory
cost. Suppose, for example, that none of the offspring or parental genomes
in one group of trios shares a segment with any in another group. The
program can factor the two blocks separately while estimating one set of
variance components and fixed effects across the two groups.

The default ``--trio-solver auto`` checks the union of all three
covariance matrices. When splitting saves substantial space, the matrix
storage scales with :math:`\sum_b m_b^2` for blocks of size :math:`m_b`.
Otherwise the program uses a dense matrix and reuses factorizations in
the converged fit. ``--trio-solver reference`` requests the original
single-block calculation. Inspect ``working_component_diagnostics.trio_solver``
in the QC file for the method used and, for the automatic sparse check,
the largest connected block.

If all :math:`m` measured trios are connected, the three input matrices
alone can take :math:`24m^2` bytes, about 56 GiB at 50,000 offspring.
Factorization and score products take additional space. The program
checks the estimated workspace before making these arrays. In ``plan``
inspect ``storage_bytes`` for the dense contrast and connected-trio
scenarios. The numbers are working estimates. They exclude loaded
inputs and other process memory. Changing the sibling solver cannot
reduce the cost of the trio covariance.

What the estimate measures
--------------------------

The same two full siblings can share slightly more or less than half their
genomes because of random transmission. A regression of the siblings'
phenotype similarity on this variation identifies additive genetic variance.
For a pair of distinct families, we ask whether the two offspring that received
the more similar genetic material have more similar phenotypes. A typed
parent supplies a comparison with their other homolog. Genotyped siblings
supply a comparison with their sibship average. With both parents typed,
the original RDR covariance separates the child's IBD from the corresponding
midparent and child–midparent sharing. None of these quantities requires a
genome for an untyped parent.

For full siblings who share one typed parent, orient each child's two copies on
the local phase block. For child *i*, the typed-side deviation is its transmitted
haplotype minus the average of the typed parent's two haplotypes. The other
child copy can be assigned to the untyped side. Subtract the mean of those
copies over all genotyped full siblings, including the focal child and any
sibling without a phenotype. Add the two deviations before computing signed
IBD across families. For a pair, the untyped-side contribution for the first child
is half the difference between the two untyped-side transmissions. It is zero
for a singleton. Both parental roles follow the same calculation.

Under the default partial-coverage policy the split applies where every
genotyped full sibling has a supported origin assignment. Elsewhere the code
centers each child's diploid genome on the observed sibling mean. All measured
sibling pairs also enter the separate within-sibship components. New designs
record the number of these one-parent sibships, their genotyped children and
the child-weighted fraction of the callable map using the split under
``one_parent_sibship_split`` in SQLite ``metadata``.

.. _rdr_converged_nine:

Which estimates does joint12 combine?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Read the joint12 row.** For an ordinary quantitative IBD analysis the
program counts offspring with a phenotype and complete covariates for
this trait. It selects the fit before calculating heritability or its SE.
The denominator is all such offspring in the design, including those
without a usable parental phase call. The same estimator is used for
any requested deletion fits.

* **Siblings with no genotyped parents.** If every measured offspring
  belongs to a sibship with neither parent genotyped, combine the
  squared-sum regression and sibling-contrast REML. The QC label is
  ``sibling_only``. See :ref:`how the two estimates work together <rdr_sibling_only>`.
  A family with a genotyped parent still counts as such if phase is missing.
* **At least 90% with both parents genotyped.** Fit the complete-trio
  RDR likelihood to convergence. Use its fitted score kernel in the joint
  covariance, refit the numerical weights and retain the other applicable
  components. The whole-sibship likelihood still takes one step. For
  example, with 9,000 singleton trios and 1,000 singleton duos, the pool
  includes the converged trio estimate, DD and DT. With 100% complete
  trios and measured siblings, sibling sharing still contributes.
  The QC label is ``trio_converged``.
* **At least 90% effective duos.** Use separate parental-origin weights
  if the measured DD or DT pairs have at least two resolved directions
  in one pair type. Read ``joint12_estimator = origin_resolved``.
  The selected ``joint12`` row matches ``joint12_origin``. The pooled
  comparator is ``joint12_pooled`` when estimable. A family that fell back to sibling
  contrasts because parental origin was unavailable does not count as
  an effective duo.
* **Other mixtures.** Use the one-step pool below, labelled ``one_step``.

Sibling-contrast REML runs to convergence whenever estimable in all four cases.

The thresholds are practical choices. In a 90% singleton-trio simulation
with direct heritability 0.40, retaining duos with the converged trio
estimate gave 9.29% more information than the trio estimate alone
(95% Monte Carlo interval 2.84–16.15%). The separate weights gained
0.73% in 10,000 balanced singleton duos (0.33–1.13%) and 0.18% in a
mixed sample of 9,518 offspring (−0.13 to 0.48%). These experiments
do not locate a sharp crossover.

**Preparing the design.** At design time the phenotype is unknown.
``design`` automatically stores origin columns at 90% effective duos
among all eligible genotyped offspring. If a phenotype is concentrated
in duo families, use ``design --origin-resolved`` to store the columns
even below that threshold. Use ``design --no-origin-resolved`` to
omit them. With siblings, supply a current sibling IBD cache (for
example, build the design with ``--hbd``) or a matching ``--grm``.
Check ``origin_cache_policy`` in design QC and ``composition_policy`` in
fit QC for the counts and reason. Missing inputs, insufficient workspace
for the additional calculations or an unidentified or nonconverged trio
fit can lead to the one-step fallback.

**Reproducing earlier analyses.** Use ``joint12 --one-step`` to keep
the previous pool for any family composition. Use an explicit
``joint12 --origin-resolved`` for a matched comparison with pooled
``joint12`` and separate ``joint12_origin`` output. Explicit estimator
choices, binary outcomes, ancestry contrasts, recovered-copy designs,
moderation and joint SNP–IBD analyses retain their own fitting rules.

The ordinary mixed-family pool has up to eleven estimates.

* **Two complete-trio estimates** use partial regression (``trio_rdr``)
  and a covariance update (``rdr_fisher``), allowing for parental and
  child–parent sharing.
* **Three within-sibship estimates** use the squared phenotype difference
  (``within``), the squared sum (``within_sum``) and a covariance update
  using all measured siblings together (``sibship_fisher``).
* **Five transmission regressions** compare offspring from different
  families when at least one family lacks a parental genotype. The
  possible pairs are sib–sib, sib–duo, sib–trio, duo–duo and duo–trio.
* **Sibling-contrast REML** (``contrast_reml``) uses the covariance of
  sibling differences within and across families.

**Check the fit for each phenotype.** In the QC JSON, ``joint12_estimator``
identifies the fit, ``joint12_component_count`` gives the number in the pool
and ``weights.joint12`` lists their weights. The same design can give
different choices across traits if different people have phenotypes.
Samples of single-child duos and trios have a separate reduced combination.

For comparison, ``--converged-nine`` iterates both covariance fits,
updates their score kernels and weights, and drops the partial trio
regression and squared sibling difference from the pool. It requires a
mixed sample with informative sibships and complete trios. Check for
``converged9`` in QC. If the fit falls back to one step, check the warning
and ``working_component_diagnostics.converged9_fallback`` when present.
``--converged-kernels`` retains both regressions at convergence.

To switch between these fits, use the saved design, observation mask,
covariates and any matched diploid matrix with a new output prefix.
Compatible one-step eleven-component results can be reused directly.
See :ref:`paired comparisons and options <rdr_component_options>`.

For the separate :doc:`test of equality <rdr_sharing>`, the quantitative
fit also uses measured sibling differences between eligible families.
This extra slope can appear in ``*.components.tsv`` with a zero
``joint12_weight``. The sibling-contrast likelihood already uses
between-family information from these differences. Use
``--no-sibling-differences`` to reproduce the earlier test.

.. _rdr_sibling_only:

Sibling-only samples
~~~~~~~~~~~~~~~~~~~~

Suppose two siblings have both been measured for height. The squared
sum of their adjusted heights tells us how the variance of the family
mean depends on their IBD sharing. Their height difference removes
effects common to the family. Sibling-contrast REML uses variation
in these differences and their covariance across related families.
For larger sibships it uses all independent contrasts.

Run ``snipar-rdr joint12`` as usual. For a quantitative trait with only
sibling families, look for these entries in the fit QC.

* ``joint12_estimator`` is ``sibling_only`` and ``joint12_component_count`` is 2.
* ``weights.joint12`` contains ``within_sum`` (component 7) and
  ``contrast_reml`` (9). The software estimates their weights jointly.
  The SE includes their sampling covariance and the uncertainty in
  their common phenotype variance.

The squared-difference regression (``within``, 6) still supplies the
pilot for weighting. The :ref:`within-versus-between test <rdr_sibling_test>`
uses additional scores. A zero ``joint12_weight`` in
``*.components.tsv`` can therefore be expected. See the
:ref:`worked example <rdr_sibling_example>` for all three sets of weights.

**Check how many siblings have phenotypes.** A measured child whose
siblings are all missing the trait can contribute to the adjustment for
covariates, the phenotype variance and the between-family regression
(``sib_sib``, 5). The family supplies neither a measured sibling sum
nor a phenotype contrast. If many families have just one measured
child, also run ``joint12 --one-step`` with a different output prefix.
This reproduces the earlier combination of up to five sibling estimates.
If either 7 or 9 is unavailable, automatic selection falls back to the
estimable one-step pool. Check ``composition_policy.reason`` and
``working_component_diagnostics.sibling_fallback`` in QC.

**Evidence for the choice.** We compared the two combinations on the
same simulated phenotypes. All genotyped siblings were measured and
94% of sibships contained two children. Across seven models, the
change in information using 7 and 9 in place of all five was −0.40%
(95% Monte Carlo interval −2.22% to +1.45%) in 8,545 siblings and
+1.70% (−0.51% to +3.96%) in an independent sample of 10,000.
Information here is the inverse sampling variance of heritability.
The estimates had similar precision in these designs. A sample with
many large sibships may behave differently.

Single-child duos and trios
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A cohort of parent–child duos and complete trios with exactly one genotyped
offspring per home requires a different choice of scores. In two complete
trios the transmission instrument equals child IBD minus the symmetric
child–midparent term plus midparent IBD. Its residual after adjustment for the
two parental terms repeats the partial RDR predictor. In a 5,000-duo,
5,000-trio simulation, unconstrained weights on those nearly redundant scores
amplified parental nuisance covariance.

For this design, the primary ``joint12`` row automatically uses the duo–duo and
duo–trio transmission slopes with the adjusted complete-trio likelihood
score. If the likelihood score is unidentified the adjusted partial RDR slope
can enter instead. Each working covariance and each phenotype variance is
recomputed for the selected components. ``joint12_four`` additionally retains
the partial RDR score when estimable; ``joint12_raw`` reproduces the original
all-score fit. The QC JSON records the strategy and each method's weights
and working pilot. The singleton classification uses the full genotyped roster.
Sibships with a typed sibling whose phenotype is missing still count as
sibships. On an all-singleton, parent-informative roster the
SQLite cache suffices and ``--grm`` may be omitted.

In 32 matched drops with 10,000 complete single-child trios and 16
trait panels per drop, adding partial regression to the converged trio
fit cost 9.33% information on average across four models (95% Monte
Carlo interval 5.41–13.09% loss). The sibship working covariance is the
identity for these families and gave the regression almost all the weight.
Using the generating covariance in the weight calculation gave a gain
of 0.0014% (−0.045 to 0.048%). This comparison concerns the second
estimate from the same complete trios. It does not test removing
siblings or duos.

A single realization of inheritance can be misleading. With regional
environment and true heritability 0.40 the reduced estimate averaged 0.573
over 768 outcomes on one set of genomes. On redrawing meioses 16 times with
pedigree and districts fixed, the paired regional-minus-additive difference
averaged 0.027 (95% simulation interval −0.040 to 0.093). The larger shift
of 0.106 for the isolated duo–trio equation fell to 0.0037 (−0.028 to 0.036)
in 128 independent gene drops.

Choosing the complete-trio scores
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For mixed rosters keep the default ``--trio-score adjusted``. The
complete-trio covariance model already uses comparisons across complete
families. It can also use siblings with both parents genotyped. The
partial RDR regression remains available in the ``rdr`` comparison. Fitting another regression restricted to distinct
complete families gave little extra precision in a simulation with 9,518
offspring and additive heritability 0.40. The gain in inverse sampling
variance was 0.39% (95% simulation interval −1.05% to 1.84%).

The :doc:`within-versus-between test <rdr_sharing>` needs a comparison that
excludes siblings. For this test the program regresses child sharing on a
constant, midparent sharing and the sum of both directed child–midparent
relationships using only eligible pairs from distinct complete families.
It includes pairs with zero child sharing and excludes shared family members
and direct ancestral links. The slope of the phenotype product on the
residual contributes to the between-family estimate. Its ``joint12_weight``
in ``*.components.tsv`` is zero.

Check ``joint12_strategy`` and ``weights.joint12`` in the QC JSON for the
pooled fit. The entries under ``working_component_diagnostics`` describe
the adjusted complete-family comparison or explain why it was unavailable.

* ``--trio-score omit`` skips this comparison even in the test. It leaves
  the default pooled estimate unchanged.
* ``--trio-score raw`` restores the historical mixed-family score for
  reproducibility. Nearly cancelling weights on raw and adjusted comparisons
  can amplify chance associations with parental sharing. The one-child
  design retains its reduced primary row.
  There the historical ``joint`` and ``joint12_raw`` rows are comparisons
  only. Do not select a score by the size of the resulting estimate.
* In a study consisting entirely of single-child trios, use converged
  RDR–REML. With mostly trios and a few single-child duos, use
  ``--converged-components`` to retain the duo information. In 10,000
  single-child families with simulated parental effects, convergence
  increased information by 9.8% (95% simulation interval 4.6–15.2%) for trios
  alone. The increase was negligible when the starting covariance matched
  the trait. In a general mixed sample start with pooled ``joint12``.

.. _preparing-two-reusable-genotype-caches:
.. _rdr_ibd_inputs:

Preparing IBD calls from phased genotypes
-----------------------------------------

Start with phased BGEN or VCF genotypes and a pedigree identifying
the genotyped relatives. The GRCh38 map is bundled. Two siblings can share
one copy of an interval. To measure their relatedness we need the number
of shared copies. To compare their transmissions with another family we
also need to know **which haplotypes** share that interval.

The `All of Us v9 walkthrough
<https://github.com/AlexTISYoung/snipar/tree/development/audit-performance/examples/rdr_aou>`_
uses a phased VCF for each chromosome. For a cohort with phased BGEN,
put the ``.bgen`` filename in the second column of the same four-column
manifest (``chrom vcf map scaffold``). Use ``default`` in the map column
or omit that column to export the bundled GRCh38 map with a warning.
Use a separate SNP scaffold or ``all`` for an already filtered panel.
The map anchors alone are unsuitable as a genotype scaffold.
``call_chromosome.sh`` streams the selected people and scaffold sites
to VCF, preserving copy order. The two branches in the :ref:`diagram
<grdr_workflow_overview>` use the same filtered genotypes. This conversion
is for the external VCF tools. Standalone ``family.py --ibd`` and
:ref:`marker GRDR <rdr_phased_bgen>` read phased BGEN directly.

For one autosome, from the repository root with the external tools in
the walkthrough installed and ``HAP_IBD_JAR`` set, run::

   bash examples/rdr_aou/call_chromosome.sh manifest.tsv chr1 \
       genotyped.tsv pedigree.tsv shards

The manifest chromosome, map and scaffold must use the same label.
The script accepts BGEN labels such as ``1`` or ``01`` for ``chr1``.
Use the same genome build throughout. The example assumes the first
BGEN allele is the reference allele. Check this against the reference
panel before using the files with a separate scaffold.

1. **SNIPar for full siblings.** ``sibling_ibd.py`` runs phased
   ``ibd.py --auto-hbd --posterior`` on the released haplotypes. SNIPar
   uses genotyped parents for its own phasing. It :ref:`checks for
   evidence of related parental copies <choose_sibling_model>`. After
   determining the common mask it integrates the sibling relationship
   and both inbreeding coefficients over that mask. The joined file
   ``sibling_states.tsv.gz`` contains one row per pair and chromosome.
2. **hap-IBD for haplotype sharing.** First run duoHMM on observed
   parent–offspring pairs. Run hap-IBD on the corrected VCF to call
   shared segments between individuals and homozygosity by descent
   (HBD) within individuals. ``workbench_inputs.py chromosome`` converts
   the two outputs to cM and identifies the child's copy inherited from
   each observed parent using the same corrected haplotype order.
   The joined files are ``segments.tsv.gz``, ``hbd.tsv.gz`` and ``origins.tsv``.

Use ``join_chromosomes.py`` to combine chromosomes. Keep the same map and
callable intervals (``mask.tsv``) for both branches. Then
:ref:`pass both sets of calls to snipar-rdr design <rdr_design_fit>`.
This step does not require imputed parental genotypes.

**Why keep intervals as well as overall sharing?** SNIPar already
reports :ref:`posterior mean sharing <family_posterior_output>` for each
pair, weighted by cM and by Mb. Consider two 10 cM intervals, one IBD2
and the other IBD0. The pair shares half its copies over the full 20 cM.
If only the first interval passes the common mask, sharing on that mask
is 1. If only the second passes, it is 0. The pair average alone cannot
distinguish those cases. GRDR also needs the locations of HBD. Even
with identical coverage and no HBD, an average of hard state calls can
differ from the posterior mean.

**Which source supplies each entry?** In the default
``SIBLING_HBD=auto`` mode, the :ref:`SNIPar posteriors <sibling_hbd_design>`
supply the sibling relationships and the inbreeding coefficients for
the covered siblings. Hap-IBD supplies sharing between families and HBD
for other individuals. For a GRM use ``reml-grm --sibling-design`` with
the matching design so that both outputs use the same values.

Set ``SIBLING_HBD=1`` to fit the full family model everywhere. The earlier
``SIBLING_HBD=0`` workflow uses ordinary IBD0, IBD1 and IBD2 intervals
and counts hap-IBD matches where either sibling has HBD. You can
:ref:`repeat only the sibling step <rerun_sibling_hbd>` on saved shards.

To calibrate a small panel set ``IBD_REFERENCE`` to the
:ref:`AF and LD file <ibd_reference_panel>`. Phased inference defaults to
:ref:`bundled paternal and maternal deCODE crossover maps <ibd_sex_maps>`.
Use ``PATERNAL_MAP`` and ``MATERNAL_MAP`` together for custom curves. Use
``SIBLING_SEX_AVERAGED=1`` to use the common map for both parents.

.. _rdr_native_files:

Reusing SNIPar inputs
~~~~~~~~~~~~~~~~~~~~~

Use the same pedigree as observed family GWAS. The first four fields are
``FID IID FATHER_ID MOTHER_ID``, in that order. The header is optional.
Keep every genotyped full sibling, including those without phenotypes.
IDs must be unique across families. For example::

   FID IID FATHER_ID MOTHER_ID
   A   c1  dad       mom
   A   c2  dad       mom
   A   dad 0         0
   A   mom 0         0
   B   c3  dad       other_mom

Here c1 and c2 share a sibship. Their parents are recorded as founders
and do not form another sibship. The paternal half-sibling c3 belongs to
another nuclear family. The link through dad places both families in the
same pedigree block. GRDR forms sibships by FID and parental IDs. If both
parents are unknown, give a common FID only to verified full siblings.
Keep known parent IDs even when a parent lacks genotypes. Use 0 for an
unknown parent.

No block column is needed. GRDR connects records by FID and known
parent links for optional pedigree deletions and cross-fitting. The
fitted genomic SE for a marker analysis uses no pedigree deletions.
An existing GRDR pedigree with a header, **mother first** and explicit
``block_id`` values remains valid. Use that format to supply additional
dependence groups. Omit ``block_id`` to derive the blocks automatically.
Rebuild matched SNP and IBD caches together if the
family or block labels change.

Use ``--phenotypes FILE --pheno height`` to select a numeric column.
The file option also accepts ``--phenofile``, as in ``pgs.py``.
Whitespace-delimited ``FID IID`` or ``IID`` headers and legacy ``id`` TSVs
are supported. The older ``--trait`` and ``--phen`` spellings work.
For several columns use ``--pheno height weight`` or ``--traits height weight``
in ``screen``, ``plan`` and ``snp-rg``. Supply inline adjustment columns
with ``--covariates age sex`` or a separate ``--covar FILE`` with the same
IID convention. All external columns are used unless a subset is named.
GRDR uses complete phenotype and covariate rows for the selected fit.
Check the final roster if a GWAS imputed missing covariates.

``--keep`` selects measured offspring by IID, one per line. It leaves
parent genotypes and unmeasured siblings available for transmission
inference. ``--genotyped`` names everyone with genotypes in the family
design, including parents. It accepts a headerless IID list or a table
with ``IID`` or ``id``. Only the segment workflow needs this separate roster
when the genotype sample IDs are unavailable.

Input files for the IBD analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following table shows the legacy TSV layout. For the pedigree, roster
and phenotype alternatives see :ref:`rdr_native_files`. Files may be gzipped. Haplotype
copies are numbered 0 and 1. All interval boundaries below are in cM.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - File
     - Columns
   * - pedigree.tsv
     - family_id, child_id, mother_id, father_id, block_id
   * - genotyped.tsv
     - id, including every typed offspring, parent and sibling in the design
   * - sibling_states.tsv.gz
     - id1, id2, chrom, start_cm, end_cm, state. With native HBD use the output from ``sibling-hbd`` instead.
   * - segments.tsv.gz
     - id1, hap1, id2, hap2, chrom, start_cm, end_cm
   * - mask.tsv
     - chrom, start_cm, end_cm
   * - hbd.tsv.gz
     - id, chrom, start_cm, end_cm
   * - origins.tsv
     - child_id, parent_id, chrom, start_cm, end_cm, hap
   * - phenotype.tsv
     - id, a numeric phenotype and any numeric covariates

For the explicit five-column layout, give full siblings the same nuclear
family ID and connected families the same block ID. A parent identifier in the pedigree
identifies an observed genome only when it also appears in the genotyped
roster. Keep supported zero-sharing regions in the callable mask and keep
close-relative tracts. A header-only HBD file represents zero observed HBD on
a mask for which the caller actually evaluated autozygosity.

Screen a panel of traits
~~~~~~~~~~~~~~~~~~~~~~~~~

For a cohort-wide inventory put all candidate numeric traits and common
covariates in one tab-separated file with an ``id`` column. Start with all
eligible traits, irrespective of their expected effect sizes.

.. code-block:: bash

   snipar-rdr screen --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --phenotypes traits.tsv --covariates age male pc1 pc2 \
     --min-n 5000 --min-pair-n 5000 --min-cases 1000 --effective-markers 55000 \
     --ibd-information-per-million 0.1 --out screen

Use ``--traits height bmi`` for a subset or ``--no-pairs`` to avoid quadratic
growth in the number of trait pairs. Repeat the screen for sets of traits
requiring different covariates. The thresholds are study choices. They do
not block individual analyses. Use a period for a missing value. The value
-9 in a phenotype is numerical. Convert sentinel values before screening.

* ``traits.tsv`` gives a row for every trait. Each person counts once after
  excluding those without that phenotype or a required covariate. A reference
  parent with no informative transmission of their own is not counted.
  Unmeasured siblings can improve the reference. Zero-one outcomes have
  case and control counts. ``--min-cases`` checks the minimum for each
  binary trait and again within each pair intersection. It defaults to zero.
* ``eligible_traits.txt`` lists varying traits that pass the individual threshold.
  ``pairs.tsv`` can be used directly by ``snp-rg --pairs``.
  ``intersections.tsv`` gives the corresponding counts and planning quantities
  for the people observed on both traits. Recheck the joint distribution,
  residual variation, age window and final eligibility locally.
* ``screen.json`` records the settings and genotyped roster dimensions.
  Use the largest measured trio count and number of independent sibling
  contrasts, which may occur on different rosters, to size dense arrays.
  The bytes reported size individual arrays and the raw pair payload.
  They exclude other workspaces, SQLite overhead and scratch files.

Use :doc:`the standardize workflow <rdr_binary>` to adjust the mean
and variance before using one set of outcomes in multiple analyses.

One-parent phase may be incomplete. These counts precede that check. For
a selected outcome also run ``plan`` with the chromosome mask and origins.
Inspect family and phenotype coverage again in the final analysis. Review
local output for disclosure risk, including small cells.

The default threshold is 5,000 eligible people per trait, with the same
threshold for each intersection unless changed. Neither the SNP marker
count nor the IBD rate is a universal constant. The two values in the
example are illustrative. The :doc:`correlation tutorial <rdr_correlations>`
uses a lower threshold for a small teaching sample.

Plan one trait or a specified comparison
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Before computing IBD, check the family counts and the expected sizes of
the major matrices. This command reads the pedigree and the phenotypes
without opening a genotype matrix. It writes aggregate counts only.

.. code-block:: bash

   snipar-rdr plan --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --phenotypes phenotype.tsv --traits height --covariates age male pc1 pc2 \
     --mask mask.tsv --origins origins.tsv --bins 8 \
     --sib-correlation 0.35 --sibling-ibd-sd 0.037 \
     --effective-markers 55000 --ibd-information-per-million 0.10 --out plan.json

In the output, S, D and T count measured offspring with zero, one and two
genotyped parents. A family with one observed parent may also have measured
siblings. Check ``after_origin_policy`` and
``measured_excluded_without_origin``. A lone duo without an oriented copy
is ineligible for the phased IBD score. The eligible pair counts are upper
bounds on the number of usable signed pairs.

The three numerical assumptions are illustrative. Replace them with
estimates from the same phenotype definition, map and marker panel.

* ``--sibling-ibd-sd`` sets the SD of realized genome-wide diploid sharing
  between full siblings, in units in which their mean is 0.5. The
  ``sibling_planning`` output gives the expected information from within
  observed sibships alone. With *N* independent sibling pairs the answer
  is :math:`(N-1)\sigma_R^2[(1-\rho)^{-2}+(1+\rho)^{-2}]/2`. The
  subtraction allows for fitting two variance intercepts. Larger families
  use their full exchangeable covariance. The calculation assumes
  independent families, normal residuals and uncorrelated pair deviations.
  It ignores mean-covariate projection and excludes comparisons between
  families. With one or zero pairs the program returns a null SE field.
* ``--sib-correlation`` supplies the assumed phenotype correlation at
  average sibling sharing for both calculations.
* ``--effective-markers`` permits
  a weak-effect calculation for SNP scores between independent families. This
  forecasts the sampling error for a single standardized marker component.
  The null calculations for IBD and SNPs cannot be added to predict the
  precision of their joint fit.

* ``--ibd-information-per-million`` adds a planning calculation for total
  heritability. It requires a sibling IBD SD in ``plan``. The working information
  is the within-sibship contribution plus the supplied rate times the sum
  of weighted distinct-family products divided by one million. Products use
  all eligible transmissions and subtract excluded family comparisons.
  The rate depends on ancestry, distant relatedness, phasing, ascertainment
  and the tract threshold. Estimate it on a matched pilot with a similar
  distribution of observed relatives, or show a range of scenarios. A
  chromosome pilot alone does not supply a genome-wide rate.

The storage entries in bytes size individual allocations and marker actions. For the
randomized fit set ``--probes`` to the intended width of each probe bank.
Allow headroom for genotype blocks, input arrays and simultaneous workspaces.

.. _rdr_design_fit:

Fit the primary IBD model
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   snipar-rdr design --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --sibling-states sibling_states.tsv.gz --segments segments.tsv.gz \
     --hbd hbd.tsv.gz --origins origins.tsv \
     --mask mask.tsv --out design.sqlite
   snipar-rdr joint12 --design design.sqlite \
     --phenotypes phenotype.tsv --pheno height --covariates age male pc1 pc2 \
     --out height_joint12

With ``--sibling-states``, every genotyped full-sibling pair must have
states covering the common mask, and ``--hbd`` must be supplied. A gap
is missing information, whereas IBD0 records observed zero sharing.
If there is no separate sibling call set, omit ``--sibling-states``.
The design will then derive sibling sharing from the haplotype segments,
as in :doc:`the simulated example <rdr_ibd_tutorial>`.

The design built above contains everything needed for the default pooled
calculation. Reuse it for each trait. The fit selects the measured offspring with complete
covariates and an eligible family design. The covariates enter both the
phenotype regression and the sibling-contrast likelihood. Omit
``--covariates`` for an intercept-only analysis.

Signed sharing can be nonzero even when two children inherited no segment
in common. The default reads signed pairs in family order and accumulates
the required products directly. It uses sibling sharing, autozygosity and
additional raw IBD pairs to form the sibling contrast covariance. It keeps
neither six full transmission matrices nor a separate diploid matrix in
memory. The exact sibling-contrast eigendecomposition and the complete-trio
fit can still require dense submatrices. The advantage of sparse input
depends on how many pairs have segments above the chosen threshold.

Reusing the same design
~~~~~~~~~~~~~~~~~~~~~~~

The design builder automatically packs pairs once the intermediate
pair table contains at least 65,536 rows. Use ``--pack-pairs`` to pack
smaller inputs or ``--no-pack-pairs`` for ordinary SQL rows. The packed
design stores the two roster indices, score class, signed sharing and child relatedness
in lossless binary blocks. The two sharing values keep double precision.
The program checks the block size, index ranges, checksum and pair count.
This avoids decoding a separate SQL row for each observation on every fit.

To convert a design once without recomputing IBD, use a new path.

.. code-block:: bash

   snipar-rdr pack --design design.sqlite --out compact.sqlite
   snipar-rdr joint12 --design compact.sqlite --grm diploid.npz \
     --phenotypes phenotype.tsv --pheno height --covariates age male pc1 pc2 \
     --out height_from_compact

Omit ``--grm`` when the original design already contains the sibling
contrast inputs. Conversion preserves the original design's available
information. Legacy unordered files can need a large temporary sort.
Set ``SQLITE_TMPDIR`` to protected local scratch and allow for both files
during conversion. A packed file is a new design version. Older releases
and custom scripts reading ``cross_pairs`` need the ordinary format.
Updated Python scripts can use ``snipar.rdr.load_design(path).chunks()``
to read either format. Both contain sensitive relationship data.

How the sibling calculation is chosen
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A measured sibling pair supplies one contrast, for example the
difference between their traits divided by :math:`\sqrt{2}`. Four
measured siblings supply three. The relevant dimension for choosing
the computation is the number of contrasts remaining after adjustment
for covariates that vary within sibships.

Run ``joint12`` without a solver flag. It streams the family pairs,
estimates the cost of the two calculations and uses the available
memory, including detected job limits. The choices below are numerical
rules of thumb. The optimum can depend on the machine.

* Small systems use exact eigendecomposition. If the contrast matrix
  is already diagonal in the sparse calculation and no fixed-effect
  direction remains, the program fits the diagonal likelihood directly.
* For larger systems, controlled Lanczos quadrature avoids computing
  every eigenvector. With the defaults of 16 steps and 64 probes, the
  usual switch is 1,024 residual contrasts for sparse sharing or 2,048
  for dense sharing. If memory is limited, the program can switch sooner.
  It uses an upper bound on pair counts for the sparse storage decision.
  A dense contrast matrix still requires quadratic storage.
* The likelihood uses all observed IBD, its first two centered spectral
  moments and the observed phenotype. The random vectors approximate
  higher-order log determinant terms and overlaps with other scores.
  The program recalculates the joint weights and SE.

In ``*.qc.json`` open ``working_component_diagnostics``. Under
``pair_evaluation.contrast_solver``, ``requested``, ``selected``,
``used`` and ``reason`` explain the choice. Under ``contrast_reml``,
a Lanczos fit records depth, probe count, seed and the two numerical
checks below.

* ``half_depth_change`` compares the estimate using half the steps with
  the full calculation. Its tolerance is 0.05 times the component's
  ``curvature_se``.
* ``split_probe_difference`` compares two sets of random vectors. Its
  tolerance is 0.2 times the same SE.

Automatic mode can double the depth, the number of probes or both once
if the corresponding check fails. If needed, it falls back to the exact
fit when the estimated workspace fits. A failed calculation stops with
an explanation if recovery would require too much memory. The checks
apply to the sibling component. They do not bound numerical error in
the pooled result.

In the exact fit, each independent contrast has variance
:math:`a\\lambda+e`, where :math:`\\lambda` is an eigenvalue of the
relatedness matrix after taking contrasts and removing covariates.
The solver estimates the two variances at the smallest and largest
eigenvalues. All other variances lie on the line joining them. This
calculation remains accurate when one is very small. The reported
slope and its SE are on the original additive scale. A negative slope
is allowed. A solution at zero variance in any direction still fails the
interior check.

For replication, pin ``--contrast-solver exact`` or use a fixed set
of Lanczos controls. For example, to check another seed use

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite \
     --phenotypes phenotype.tsv --pheno height --covariates age male pc1 pc2 \
     --contrast-solver lanczos --contrast-depth 24 --contrast-probes 128 \
     --contrast-seed 782 --out height_check

``--contrast-lanczos`` remains an alias for ``--contrast-solver lanczos``.
An explicitly requested Lanczos fit remains exact at or below 256
residual contrasts or the number of probes or steps, whichever is
largest. Above this threshold it stops on a failed numerical check.

For quantitative parental-origin fits with the sibship working model,
the program uses the same solver policy and evaluates each origin
matrix against the same set of probes. Its solver record is directly
under ``working_component_diagnostics.contrast_solver``. Origin fits
for binary outcomes, analyses using fitted IBD covariance, the marker
operator and explicit pooled validation runs use the exact method. When matching a separate ``joint12``
fit to ``snp-fit`` in ``report --markers``, use
``--one-step --contrast-solver exact`` for the standalone fit. The site script makes
this choice automatically when ``MARKER_PREFIX`` is set.

When to build a diploid IBD matrix
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A previous design without the contrast data can be rebuilt or used with
``--grm diploid.npz``. For a joint variant and segment analysis or genome-wide
IBD working covariance, build the diploid matrix on
the same map and segment calls. For example::

   snipar-rdr reml-grm --genotyped genotyped.tsv --segments segments.tsv.gz \
     --mask mask.tsv --hbd hbd.tsv.gz --sibling-design design.sqlite \
     --grm-buffer-mib 256 --out diploid.npz

With ``--sibling-design``, the file retains all design offspring, including
those without phenotypes. It uses their integrated sibling relationships.
Without a design, the command keeps all genotyped individuals. Use
``--all-genotyped`` explicitly with a sibling design if you later need
parents for ``reml-prepare``. That separate command prepares a full family
covariance likelihood. Neither it nor a full genotype roster matrix is
required for the default ``joint12`` fit.

The IBD archive uses compressed sparse rows. ``--grm-buffer-mib`` controls
the additional assembly buffer. A positive value uses temporary disk for
ordered rows. A zero value retains the original in-memory assembly. The cap
excludes the final matrix and other process memory. For a numerical check
of the pooled analysis run ``joint12`` with the same inputs and both
``--grm diploid.npz`` and ``--materialize-scores``. This uses more memory.
For an origin-resolved fit, a current design with sibling contrasts
contains the required IBD entries. The software constructs a sparse
matrix for measured sibling differences only. Full IBD working
covariance still requires the external matrix.

Checks on transmitted IBD
-------------------------

For complete trios the centered segment score can also be expanded into
child sharing minus the two directed child–midparent terms plus midparent
sharing. Under fair segregation between independent families this score
should average to zero and have zero expected product with each of these
three nuisance terms. Check the measured quantities without using a trait::

   snipar-rdr balance --design design.sqlite --by-family-size \
     --seed 4021 --max-families 1500 --out segregation_checks.tsv

The check takes one child in each selected complete family. It evaluates
the observed trio score and, where possible, scores after centering on the genotyped
siblings in one or both families. Repeat with another seed to check
sensitivity to this choice. The family limit bounds the dense matrices.
Use 0 only if the complete roster fits in memory. The original between-family
segments and the trio covariance entries can differ if parents are themselves
siblings with integrated sibling calls. The source field identifies the
representation. New designs can use ``--source segments`` or ``--source trio``.

A large discrepancy may reflect patterns of missing calls, a phase mismatch,
the length threshold, or a few closely connected pedigrees. Check the
individual terms and their first stage. Sign standard deviations assume
independent, complementary transmissions and are descriptive. They are
unsuitable as calibrated association tests in overlapping pedigrees.
For a sensitivity analysis, vary the cutoff for between-family IBD while
keeping within-family IBD fixed.

Reading the result
------------------

Read the ``joint12`` row in ``height_joint12.estimates.tsv``.
``additive_variance`` is on the residualized trait's squared scale.
``h2`` divides it by the mean squared, covariate-adjusted phenotype residual
over the eligible measured offspring. Signed estimates can lie outside [0, 1].
The ``joint`` row omits sibling-contrast REML. The ``existing`` row combines
the available sibling and complete-trio regressions and covariance scores.
Comparing either row with ``joint12`` can change several components at once.

``working_se`` is the default SE for pooled GRDR. It uses a local linearization
of the fitted likelihoods and the joint Gaussian working
covariance, including estimation of the common phenotype denominator.
``interval_method`` and ``interval_se`` identify the SE for ``lower_95`` and
``upper_95``. Working intervals use the normal multiplier. The default
``joint12`` run fits the full roster once.

Read :doc:`rdr_sharing` to compare sharing **within sibships** with
sharing **between families**. The standard fit writes ``*.sharing.tsv``,
``*.components.tsv`` and ``*.component_covariance.tsv``. Use
``snipar-rdr ibd-meta`` to pool the full and separate estimates from
independent cohorts. For a direct test with a family exposure or parental
score see :doc:`rdr_axc`.

The QC JSON reports ``working_information.available = false`` for
``sibling_only``. Its two-component pool omits some of the estimates in
the reference fit, so the usual breakdown of added information does
not apply. In a mixed sample, when the comparison is identified,
see ``working_information``. Its three groups are the between-family equations involving
one-parent families, the remaining between-family equations and the
sibling-contrast likelihood. Each increment averages its additional
precision across the possible orders. The denominator is the precision
of the sibling and trio equations retained in the pooled fit, evaluated
at the same pilot. See ``working_information.baseline_components`` for
that set. Summing the increments gives the model-based relative information
gain. This can
differ from the ratio of displayed SEs and from the share of the genetic
first stage contributed by a group.

Use ``--jackknife-groups N`` to also report ``jackknife_se``. Every deletion
refits covariates, the phenotype denominator, component weights and the
likelihood. Add ``--interval-se jackknife`` to use that SE and a Student
multiplier for the reported interval. The QC JSON records the group sizes
and replicate estimates. Grouped inference for the primary estimate
requires at least three available groups and successful fits in every
deletion.

In three sets of 512 quantitative traits drawn on the observed Generation
Scotland height genomes, the standard working SE for pooled GRDR was
within 5% of the empirical sampling SD and nominal 95% intervals covered
94–97%. The 96-group jackknife SE was 12–20% above the sampling SD.
Both calculations condition on the measured genotype design. Compare
them when phenotype distributions or family covariance differ from
the working model.

Use ``--save-jackknife-components`` to retain the component estimates, fitted
weights, measured roster size and adjusted phenotype variance for every
deletion in the QC JSON. Each entry in ``jackknife_component_fits`` identifies
its group. Failed fits record the error at that group. The assignment digest
identifies the partition of the measured offspring. These values permit
paired uncertainty calculations for independently specified combinations
without repeating the likelihood fits. Weights learned from the phenotype
must themselves be refitted when estimating their sampling uncertainty.

Deletion fits are off by default in ``joint12``. If requested, groups of
six or more can run concurrently with an automatic limit of eight
workers. Use ``--jackknife-workers N`` to set an explicit maximum. Each fit shares the loaded design and uses its own phenotype
roster and likelihood workspace. The worker count is capped by available
CPUs, native numerical-library thread counts, available memory and the peak
memory observed through the full fit. Set ``--jackknife-memory-gib G`` to
give this process a smaller memory allowance when several analyses share a
host. The program uses one worker if it cannot measure capacity.

On a long run, ``--fit-checkpoints DIR`` saves the full fit and each completed
pedigree deletion as soon as it finishes. Run the same command again after an
interruption to calculate the missing fits and assemble the usual estimates
and QC files. The checkpoint directory can serve several traits. The program
hashes each input file, analysis settings and RDR sources at startup and
records the Python, NumPy and SciPy versions. A different input digest,
fitting option, source digest or recorded version selects fresh checkpoints. Changing
the number of workers, output prefix or component-export setting permits
reuse. Keep the directory alongside the study results under the same access
restrictions. The files include the fitted component results and QC.

The exact sibling eigendecomposition requires quadratic storage and generally cubic
time in the number of measured sibling contrasts. Repeated deletions can require
additional eigendecompositions. Pilot the design and a complete fit on a
representative subset before allocating memory for a biobank-sized analysis.

.. _rdr_ancestry:

Estimating the contribution of inherited ancestry
-------------------------------------------------

Two siblings can inherit different amounts of ancestry from the same
parent. The optional calculation below uses these differences and
transmissions in trios and duos to ask how much of the genetic variance
could be associated with ancestry. It keeps the usual ``joint12`` estimate
of segregation heritability as the primary result.

**Start with a quantitative phenotype on its original scale.** Sex, age
and other ordinary covariates can enter the fit. Use a phenotype that
retains the differences along the axes being studied. The separate
:doc:`rdr_binary` workflow for standardization by family background
changes the target. Binary traits and panels already processed by
``snipar-rdr standardize`` are excluded from this calculation.

**Option 1. Global ancestry fractions.** Supply a table with one row per
person, an ``IID`` column and all sources on the 0 to 1 scale. An optional
``FID`` is ignored. The following two sibling rows illustrate the format.

.. code-block:: text

   IID    A      B      C
   kid1   0.50   0.30   0.20
   kid2   0.46   0.31   0.23

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite --phenotypes traits.tsv \
     --trait height --covariates age sex --ancestry-proportions global.tsv \
     --ancestry-baseline C --out height.global

Include parents as additional rows to use midparent contrasts. Current
designs supply complete-trio links. For older designs add
``--ancestry-pedigree pedigree.tsv`` with the same pedigree used by
``design``. This accepts SNIPar ``FID IID FATHER_ID MOTHER_ID`` or
the GRDR family, child and parent ID columns with optional block IDs.
For external covariates and a sample subset use ``--covar`` and ``--keep``.
Scores are required only for children retained in the fit. With no parental scores only
measured sibling differences inform the ancestry slope. All measured
offspring in the GRDR fit must have their own scores, even those without
a usable transmission. A missing or duplicate child fails the analysis.
Input files can be compressed with gzip.

**Option 2. Include parental transmissions.** Use the
:doc:`WFAdmix <wfadmix>` output from ``pgs.py --transmission score`` directly.
Check source labels, coverage and parental orientation before fitting.

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite --phenotypes traits.tsv \
     --trait height --covariates age sex \
     --ancestry-proportions ancestry/scores.tsv --ancestry-baseline C \
     --ancestry-pedigree pedigree.tsv --out height.transmitted

Rows are joined by ``child``. GRDR uses the phenotype file and checks that
the nuclear families agree. The optional pedigree checks parent IDs.
In a three-source analysis provide ``x_A x_B x_C`` and the same sources
for ``p1_``, ``p2_`` and ``t1_``. A missing vector has all fields blank.
Child and parent proportions sum to one. With only the mother genotyped
she is parent 1. Her transmitted contribution ``t1_`` sums to **one half**.
For example, if her transmitted haplotype has 46% A and her two copies
average 40%, the deviation is 0.23 − 0.40/2 = 0.03. The parent's score
and transmitted contribution must cover the same intervals.

* Two scored parents give a child minus midparent contrast.
* One scored parent with observed transmission gives the contrast above.
  Global child and parent fractions alone cannot identify it.
* Incomplete transmissions lead to sibling differences for that whole
  measured sibship. A singleton without a contrast still enters the GRDR
  analysis and the denominator. Inspect the counts under
  ``ancestry.children`` in the QC JSON.

With K sources the last is the reference unless named explicitly. All
other K − 1 contrasts enter jointly. For the two example rows the fitted
sibling difference is 0.04 times the A slope minus 0.01 times the B
slope. Each slope is per full replacement of C, so multiply by 0.01
for one percentage point. Changing the reference leaves the predictor
and the heritability adjustment unchanged.

.. _rdr_pc_scores:

**Option 3. Projected PCs.** :ref:`Score all selected PCs together
<pgs_pc_scores>` using per-allele coefficients from an independent sample.
Use the PLINK 2 ``.eigenvec.allele`` and ``.afreq`` files from the same
independent reference panel, or supply per-allele weights.
A single scoring command shares genotype reads and parental origin
inference across PCs. Supply the resulting files after one ``--pc-scores``
flag. GRDR fits the slopes jointly. PC projections are signed, so keep
every selected axis and omit ``--ancestry-baseline``.

.. code-block:: bash

   pgs.py study --robust --weights p.eigenvec.allele --plink-freq p.afreq \
     --beta_col PC1 PC2 \
     --pedigree pedigree.txt --vcf phased.vcf.gz

   snipar-rdr joint12 --design design.sqlite --phenotypes traits.tsv \
     --trait height --covariates age sex \
     --pc-scores study.PC1.pgs.txt study.PC2.pgs.txt --out height.pc

The distinct filenames identify the axes. GRDR matches rows by IID and checks
the pedigree across files. Keep all measured offspring on every axis.
The phenotype file supplies the outcomes. No separate regression in
``pgs.py`` is required.

The :ref:`shared score columns <pgs_file>` give the following contrasts.

* **Trio.** Subtract the mean of the parents' diploid scores from
  the child's score.
* **Duo.** Subtract half the observed parent's diploid score from
  that parent's transmitted haplotype score. For a mother, use
  ``shared_maternal_haplotype`` minus half of ``shared_maternal``.
  The haplotype is already on the single-copy scale.
* **Sibling comparison.** GRDR subtracts the mean of
  ``shared_proband`` among measured siblings in the analysis. The
  ordinary ``sibship`` column can include unphenotyped relatives.

By default ``--min-pc-coverage 0.98`` requires each retained child to
have at least 98% of nonzero-weight markers and at least 98% of the
weight mass on **each** axis. Missing input variants and mismatched
alleles also count against coverage. For example, retaining 99 of
100 markers fails if the lost marker carries 5% of the squared loading.
Inspect ``shared_n``, ``shared_total``, ``shared_mass`` and ``shared_metric``
in each input file. If coverage is inadequate the fit stops. Check
variant IDs, alleles and missingness, then rescore or use ``--keep``
to specify a consistent set of offspring for all comparisons. Review
``ancestry.pc_coverage`` in the output QC JSON.

Older robust files without shared scores produce a warning because
their marker coverage cannot be verified. Setting ``--min-pc-coverage``
explicitly requires verified scores for all axes. Regenerate older files
from genotypes for that check. You can also supply one existing table of signed axes
with an IID column or one previously generated WFAdmix PC score table.
Use ``--ancestry-proportions`` separately for ancestry fractions.

Interpreting the adjustment
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ordinary estimates file is unchanged. In ``PREFIX.ancestry.tsv``
the first five rows are fractions of the **original** residual phenotype
variance. Read ``raw`` for segregation heritability, ``residual_part`` for
the residual segregation component, ``restored`` for the fitted predictor
variance and ``adjusted`` for their sum. Use the paired SE of ``change``
to compare adjusted with raw. The remaining rows give slopes in trait
units and pedigree-clustered SEs. The QC entry ``ancestry`` contains both
covariance matrices, the uncorrected sum (``plugin``), the subtracted trace
(``noise``), transmission information and block leverage. Read
``paired_labels`` for covariance order. The raw row retains the primary
working SE. Its paired covariance uses the fitted ancestry predictor
in the mean, as do the SEs of the adjusted estimate and change.

GRDR uses the observed family deviations as instruments for the child's
own scores. It divides by their cross-product with the child scores.
Consequently a pooled slope involving duos can differ from a direct
regression on the deviations. The ancestry calculation holds the GRDR weights
and covariance kernels fixed at the primary fit. It follows the
:ref:`chosen IBD fit <rdr_converged_nine>`. A trace correction accounts for estimation
of the predictor and its overlap with the residual fit. The SE conditions
on the supplied axes and working covariance. Pedigree deletions, if
requested for the main analysis, do not enter these extra SEs.

Use streamed pooled ``joint12`` without fit checkpoints. The automatic
solver uses the exact sibling-contrast decomposition for this calculation.
The program applies the fitted kernel to a few columns at a time without
building a dense matrix of all participant pairs. Large sibling samples
still need memory for the exact decomposition.

Population heritability requires the residual genetic value to have equal
population and segregation variances and zero population covariance with
the predictor, or cancellation of the two discrepancies. Assortment,
selection and ancestry inference error can violate these conditions.
Inspect within-family information even when the ancestry axes agree
closely across people. Singular designs and contrasts determined by a
single pedigree cannot support this analysis.

.. _rdr_ancestry_groups:

How much variation lies between group means?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Two participants in the same group can have different PC predictions.
``restored`` includes this variation. To isolate variation in predicted
means across prespecified groups, add ``--ancestry-groups`` to either a
PC or an ancestry-proportion fit. Labels only define the summary.
They do not enter the slope regression, select participants or change
the heritability estimate.

Use a tab- or space-delimited file with ``id`` (or ``IID``) and ``group``
columns, optionally compressed with gzip. Include exactly one label per
measured participant retained in the fit and at least two represented
groups. Any additional people are ignored. Keep admixed participants.
An explicit label such as ``Unassigned`` defines a group of its own.
If there is no useful grouping, omit this option and retain the continuous
analysis.

.. code-block:: text

   id       group
   kid1     A
   kid2     B
   kid3     Admixed

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite --phenotypes traits.tsv \
     --trait height --covariates age sex \
     --pc-scores study.PC1.pgs.txt study.PC2.pgs.txt \
     --ancestry-groups groups.tsv --out height.pc

``height.pc.group_means.tsv`` contains one aggregate row. The same values
appear in ``ancestry.group_means`` in the QC JSON. For each group, average
the fitted predictions after adjustment for the specified covariates.
Weight each mean by its fraction of measured participants. For example,
if the two group means differ by 2 cm and their frequencies are 0.75 and
0.25, the variance is :math:`0.75 \times 0.25 \times 2^2 = 0.75`
square centimetres. Divide by the original covariate-adjusted height
variance to obtain ``plugin_fraction``.

Write :math:`B` for the participant-weighted covariance of the group
mean score vectors and :math:`V` for the pedigree-clustered sampling
covariance of the slopes. ``noise_fraction`` is
:math:`\mathrm{tr}(BV)/V_P`. Subtract it from the plug-in fraction to
obtain ``predicted_between_fraction``. This estimate can be negative.
The group diagnostic uses the slope covariance, whereas ``restored``
uses the GRDR working covariance. **Do not add this diagnostic to
adjusted.** The predictor already contributes to that estimate.

``conditional_lower95`` and ``conditional_upper95`` conservatively bound
the nonnegative fraction using the approximate joint 95% confidence
ellipsoid for the slopes, holding scores, labels and phenotype variance
fixed. Check slope information and pedigree leverage in the QC file.
The calculation describes the selected axes and groups. Interpreting
it as genetic variation between group means requires the effects
inferred from transmissions to apply to differences between groups.

Simulation results and a runnable example
-----------------------------------------

To use the sum of squared transmission IBD for the duo--trio component,
pass ``--duo-trio-denominator q2`` to ``snipar-rdr joint12``. Running the same
command with ``qr`` (the default) uses the measured cross-product of transmission
IBD and offspring IBD. Each command returns the full fit with its own component
weights and working SE. Group-deletion refits are optional. Both sums and their ratio on the
measured roster appear in ``duo_trio_first_stage`` in the QC JSON. Phenotyped
rosters without duo--trio comparisons give the same estimates under both choices.
For a signed transmission comparison Q and offspring sharing R the raw
variance estimate is the sum of Q times the phenotype products divided by
the sum of QR. Only then is the result divided by the phenotype variance.
A zero expected product of Q with parental sharing does not imply that
the ratio is exactly unbiased. The genetic denominator can change with
transmission. In single-child duos and trios, reversing transmission on
every observed parental side in one family reverses Q and leaves its square
unchanged. Under ideal observation this removes one source of ratio bias.
In fully measured families without genotyped parents the two sums agree
on the observed sibling rectangles. With larger, partly measured sibships
even the squared normalization need not have the right conditional scale.

The squared normalization assumes calibrated transmission IBD. With inferred
tracts, examine held-out-parent calibration, particularly on intervals with
uncertain origin. The All of Us example accepts ``DUO_TRIO_DENOMINATOR=q2``.

.. _rdr_component_options:

Convergence and choice of components
------------------------------------

The :ref:`mixed-family pool <rdr_converged_nine>` ordinarily takes one Fisher
scoring step for each of two likelihoods and uses a sibship working
covariance for the joint weights and SE.
The whole-sibship likelihood uses independent family blocks with
observed child IBD (including autozygosity on the diagonal), a common
within-sibship covariance and individual residual variance. It uses families
with at least two measured siblings. The complete-trio likelihood uses child
IBD, midparent IBD, both directions of child–midparent sharing, and residual
variance. A singleton with both parents typed can enter the trio component.
Each likelihood fits the estimable fixed-effect space on its own measured
sample. Both divide their direct variance estimate by the same covariate-
adjusted phenotype variance from the full eligible roster.

.. list-table:: Comparing fits on one mixed-family phenotype
   :header-rows: 1
   :widths: 28 33 39

   * - Option for ``joint12``
     - Whole-sibship and trio likelihoods
     - Final pool
   * - No extra option
     - Converge the trio fit at 90% complete trios, otherwise one step each
     - All applicable estimates, separate origin weights when eligible at 90% effective duos
   * - ``--one-step``
     - One Fisher step at the starting values
     - Up to eleven, including the squared difference and partial trio regression
   * - ``--converged-nine``
     - Converged, with fitted Fisher kernels
     - Up to nine estimates, including the squared sibling sum
   * - ``--converged-kernels``
     - Converged, with fitted Fisher kernels
     - Up to eleven, isolating the effect of convergence relative to ``--one-step``
   * - ``--converged-components`` alone
     - Converged points with pilot Fisher kernels
     - Up to eleven with the earlier pilot weights and SE calculation

All these fits use converged sibling-contrast REML where available.
Use the same eligible offspring and separate output prefixes. Specifying
``--origin-resolved``, ``--ibd-working-weights`` or the legacy
``--trio-score raw`` requests a separate analysis with its own pooling rule.

With an explicit converged all-score fit, the estimates table includes
``existing_no_simple_he`` and
``joint12_no_simple_he`` when those comparisons remove an available score.
These fits drop the sibling sum and difference HE regressions and the
partial trio HE regression, then recompute the combination weights.
The corresponding ``_no_sibling_he`` results drop only the two sibling
HE regressions and retain the partial trio HE regression. All these fits
retain the applicable converged components. With origin weighting the same
comparison is available for ``joint12_origin_no_simple_he``. For explicit converged fits, the QC
field ``working_component_diagnostics.converged_components`` reports the estimates
at one step and convergence, the fitted variance coefficients, the score
norm and the number of observations in each likelihood. Its
``conditional_se_a`` uses the inverse observed curvature of that likelihood
and is on the direct variance scale. Old component keys
``sibship_fisher`` and ``rdr_fisher`` identify the two replacements throughout
the output. ``one_step_h2_at_same_weights`` substitutes the one-step
coefficients at the weights of the indicated row. Use ``--one-step``
to recompute the pooled one-step weights as well.

The default solver can split disconnected complete-trio families into
blocks. To request a dense solver for a converged trio likelihood, use
``--trio-solver dense``. The fit reuses the
accepted Cholesky factor for the next REML score evaluation. At convergence
it shares a single projected precision matrix and Fisher information matrix
across the requested genetic score operators. The fitted likelihood,
convergence criterion and eligible phenotype roster are the same for both
implementations. Peak memory includes dense matrices on the measured
complete-trio sample.

Strict REML fits for covariance weighting can use observed-information
updates near a stationary point if the average-information iterations reach
their limit. These updates require positive observed curvature and pass the
same likelihood line search. The final score tolerance is the same.

For example, to retain both regression estimates while using the same
converged likelihoods as ``--converged-nine``, run

.. code-block:: bash

   snipar-rdr joint12 --design design.sqlite --grm diploid.npz \
     --phenotypes phenotype.tsv --pheno height --covariates age male \
     --converged-kernels --jackknife-groups 0 --out height_converged

Both ``--converged-nine`` and ``--converged-kernels`` recalculate
the expected Fisher information at each fit,
accounting for every nuisance variance coefficient. The sibling-contrast
likelihood already uses the fitted coefficients. All three estimates
can use the same offspring. The software computes their cross-covariances
on the shared roster, including the uncertainty in the common phenotype
variance, and then recalculates the weights. It keeps the usual working
model for phenotype covariance, which allows correlation within a
sibship. For a fitted genome-wide IBD term in that model, use
``--ibd-working-weights`` instead (see :doc:`rdr_working_covariance`).
The two options are mutually exclusive.

Read ``height_converged.component_covariance.tsv`` by row and column
name. For example, the entry for ``rdr_fisher`` and ``contrast_reml`` is
their estimated sampling covariance on the heritability scale.
Dividing by the geometric mean of the two diagonal entries gives the
sampling correlation. The ``joint12_no_trio_he`` row, when available
with ``--converged-kernels``, drops just the trio regression.
Compare it with ``joint12``, ``joint12_no_sibling_he`` and
``joint12_no_simple_he`` on the same phenotypes. Each row refits its
weights. For a fit previously run with ``--converged-components`` alone,
rerun the phenotype step to obtain the updated covariance. Reuse the
existing design and IBD matrix.

The grouped jackknife refits the separate
restricted likelihoods and weights at every deletion. Unidentified or
boundary fits in small samples can prevent delivery of a complete
jackknife. For a single likelihood combining sibling contrasts with
complete-trio levels, use ``snipar-rdr reml-prepare`` and ``snipar-rdr reml``.


Why keep the squared sum?
~~~~~~~~~~~~~~~~~~~~~~~~~

We compared the same phenotypes on 9,518 offspring in 3,472 families.
Each of two experiments crossed 32 gene drops with 32 trait panels.
The first used six scenarios. An independent replication used those six
plus a height-like trait. Each comparison below uses the geometric mean
of the inverse sampling variance ratios across the six repeated scenarios.
The 95% Monte Carlo intervals account for reuse of drops and panels.

In the replication, convergence with all eleven components gained 0.70%
information (−0.33% to 1.75%). Dropping the partial trio regression and
squared sibling difference after convergence gained another 0.49%
(−0.46% to 1.44%). Dropping them before convergence lost 1.02%
(−2.26% to 0.24% change). In a separate comparison, restoring the
squared sum to the converged eight-component estimate gained 1.30%
(0.13% to 2.49%). The converged nine gained 1.19% relative to the
one-step eleven (−0.26% to 2.66%). The improvement was uncertain.

For the height-like trait (direct heritability 0.94, sibling correlation
0.52), the sampling SDs were 0.1063, 0.1068 and 0.1051 for one-step
eleven, converged eleven and converged nine. The corresponding root
mean squared working SEs were 0.1115, 0.1136 and 0.1156, with 95%
coverage of 95.5%, 95.9% and 96.7%. We prefer one-step eleven for
mixed samples because it required less computation and gave working
SEs closer to the observed sampling error in this example. These
comparisons depend on the family composition and trait.

Separate weights for parental origins
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Two singleton duos with genotyped fathers can measure paternal–paternal
transmission sharing. If one family has a genotyped mother, its observed
transmission instead contributes to a mixed-origin term. With two typed
parents at each end, all four combinations are possible. Use
``--origin-resolved`` in both steps to fit one direct additive slope with
separate weights on these sources.

.. code-block:: bash

   snipar-rdr design --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --sibling-states sibling_states.tsv.gz --segments segments.tsv.gz \
     --hbd hbd.tsv.gz --origins origins.tsv \
     --mask mask.tsv --origin-resolved --out design_origins.sqlite
   snipar-rdr joint12 --design design_origins.sqlite --grm diploid.npz \
     --phenotypes phenotype.tsv --pheno height --covariates age male pc1 pc2 \
     --origin-resolved --jackknife-groups 0 --out height_by_origin

The ``--origins`` table identifies the child's transmitted copy by the
parent's ID. The pedigree identifies that parent as father or mother.
When independently harmonized parental-origin calls are available, a TSV
passed to ``design --origin-labels`` can also identify the paternal copy by
columns ``child_id chrom start_cm end_cm paternal_hap``. Use zero-based
haplotype labels 0 and 1 in the same phased genotypes used for IBD and the
same cM coordinates as the segments. Overlapping evidence must agree. Direct
labels also supply typed-parent calls on their supported intervals. For a
sibship with one typed parent, the baseline on the observed side is the
parental mean, and the baseline on the other side is the full-sibling mean.

The design stores five signed columns per pair, PP, PM, MP, MM and
unresolved (U). You can reuse an existing origin-enabled design. If it
contains only pooled sharing, rebuild it from the haplotype segments.
A segment can be labelled only where every genotyped sibling used in the
contrast has a biological orientation on both sides of the pair. Any
remaining contribution goes to U.

The fit uses one heritability parameter. It gives the following transmission
products separate weights, refitting their joint covariance for the trait.
S denotes a sibship with no genotyped parent, D a family with one and T
a family with both.

.. list-table::
   :header-rows: 1
   :widths: 25 34 41

   * - Pair types
     - Resolved scores
     - Meaning
   * - DD, SS
     - PP, mixed, MM
     - Mixed is PM + MP on each pair before scaling.
   * - TD, ST, SD
     - PP, PM, MP, MM
     - P and M refer to endpoints ordered by availability, S before D before T.
   * - TT
     - Complete-trio RDR
     - The standard fit excludes an additional raw TT transmission score.
       If explicitly requested for a legacy analysis, its grouping is
       PP, mixed, MM.

For example, exchanging two duos cannot change the weight assigned to
a paternal–maternal product. For a trio and a duo, the cache records
the duo first. ``duo_trio:PM`` means paternal in the duo and maternal in
the trio. ``duo_trio:MP`` is a different observable product. In a
symmetric pair the two terms can reinforce or cancel, so the program
adds them before calculating the first stage and the sampling covariance.
Earlier versions kept both directions for same-type pairs in family ID order.

U remains a separate score when present. In particular, an unphased
sibship can contribute signed sharing even when parental labels are
unavailable. Empty directions are omitted. Single-child duos and trios
split only the DD and TD equations. The sibling and complete-trio
estimators and the within-versus-between comparison keep their usual roles.

For the explicit comparison, read ``joint12_origin`` and ``joint12`` for the
resolved and pooled fits on the same phenotypes. The sibling and complete-trio
comparison terms are shared. Check ``working_component_diagnostics.origin_resolved``
in the fit QC for origin-specific derivatives, their cross-products,
covariance rank and the response-weighted contributions. The denominator for
each signed origin uses total child IBD. With ``--duo-trio-denominator q2``,
each duo–trio derivative instead uses its signed origin score times the
pooled transmission score. These derivatives sum to the selected pooled
denominator. A nonempty origin with a near-zero derivative can still provide
a control through its covariance with other scores. Empty scores are
omitted. The joint coefficient uses the full working covariance, including
the reuse of each phenotype product. Working SEs require no deletions.
For automatic origin fits the component export includes ``score`` and
``response`` columns. Rows marked ``origin_moment`` are signed moments
and can have zero response. Their ``h2`` cells are empty. Use the
``score`` column with ``joint12_weight`` and the matching covariance
matrix to reproduce the overall estimate and SE. The export retains
the pooled rows for the within-versus-between comparison.

The origin fit reads additional pair columns and currently uses explicit
score matrices. For quantitative traits with the usual sibship working
covariance the automatic sibling-contrast solver uses the same accuracy
checks and fallback policy as the pooled fit. Use
``--contrast-solver exact`` for a spectral comparison. Budget more time
and memory for the additional columns than for the streamed pooled fit.

In 32 gene drops on a 9,518-offspring mixed-family roster with sex-specific
recombination maps, the geometric mean ratio of squared paternal-paternal
to maternal-maternal transmission IBD was 1.66 in complete-trio pairs.
The pooled signed score already gives larger deviations more leverage.
Compare the two estimate rows on the same trait and assess their covariance
before translating differences in sharing into precision gains.

In an earlier pedigree-based experiment with 9,518 measured offspring and
768 outcomes per architecture, the 12-component fit gained 27% information over combined conventional
sibling and complete-trio REML for common additive traits, 42% for rare
additive traits and 26% under aligned genetic nurture. In an independent recruitment design with 5,000
full-sibling pairs and no typed parents the corresponding gains over the
whole-pair REML were 27% and 31%. These percentages compare inverse empirical
variances conditional on the simulated pedigrees.

Across the five mixed-family architectures, that fit's mean was
approximately 0.394–0.402 at a target of 0.40. Nominal 95% normal intervals
using its local working SE covered the target in 94.8–96.1% of the simulated
outcomes. These figures evaluate the working SE. The grouped refit interval is
a different calculation. Recruitment also mattered. In a relative-enriched
subset restricted to one pair per family (2,653 pairs), the mean estimate for
common additive traits was 0.367 at a target of 0.40.

The :ref:`phased genotype workflow <rdr_ibd_inputs>` includes a synthetic
example, a comparison with the original release phase and a calibration
that masks genotyped parents. The example checks program behavior.
It has too little information to support a biological estimate.
