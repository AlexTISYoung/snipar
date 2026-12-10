.. _rdr_joint12:

Heritability from observed segregation in relatives
===================================================

Use ``snipar-rdr joint12`` to estimate the direct additive variance of a
quantitative trait from IBD in genotyped siblings, parent–offspring duos and
complete trios. The phenotype belongs to the offspring. An observed parent or
sibling can contribute segregation information without having a phenotype.
The analysis requires a common genetic map and phased IBD tracts. The
one-parent contribution also needs intervals on which the child's transmitted
copy from the typed parent can be oriented.

For common arrays or frequency- and LD-binned WGS, see the
:ref:`SNP-only and joint SNP–IBD analysis <rdr_snp>`.

What the estimate measures
--------------------------

The same two full siblings can share slightly more or less than half their
genomes because of random transmission. A regression of the siblings'
phenotype similarity on this variation identifies additive genetic variance.
On a pair of distinct homes, we ask whether the two offspring that received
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
IBD across homes. For a pair, the untyped-side contribution for the first child
is half the difference between the two untyped-side transmissions. It is zero
for a singleton. Both parental roles follow the same calculation.

Under the default partial-coverage policy the split applies where every
genotyped full sibling has a supported origin assignment. Elsewhere the code
centers each child's diploid genome on the observed sibling mean. All measured
sibling pairs also enter the separate within-sibship components. New designs
record the number of these one-parent sibships, their genotyped children and
the child-weighted fraction of the callable map using the split under
``one_parent_sibship_split`` in SQLite ``metadata``.

The twelve components are two sibling IBD regressions (phenotype sum and
difference), six across-home transmission regressions (sib–sib, sib–duo,
sib–trio, duo–duo, duo–trio and trio–trio), a partial RDR slope, two
working-likelihood scores (whole sibship and complete trio), and REML on
all observed sibling differences. The last likelihood includes the covariance
between differences from different homes. The software weights the available
components for one phenotype, accounting for reuse of the same people and the
common phenotype variance. In a pure full-sibling-pair cohort, five components
can contribute. Check the actual names, weights and unavailable components in
the QC file for your phenotype.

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
and working pilot. This selection is based on the full genotyped roster.
Sibships with a typed sibling whose phenotype is missing still count as
sibships. On an all-singleton, parent-informative roster containing trios the
SQLite cache suffices and ``--grm`` may be omitted.

In 768 traits per architecture at a target of 0.40, the three-score estimate
averaged 0.374 under aligned nurture, compared with 0.916 for the raw five
scores. With regional environment the respective means were 0.573 and 6.509.
The remaining regional bias of 0.173 on this one pedigree matters when
choosing geographic covariates. Monte Carlo coverage and variance gains from
the mixed-family experiment below apply to that recruitment design.

In a mixed roster, the complete-trio stratum can still consist predominantly
of singletons. When a raw trio–trio score and other scores are informative,
``joint12_no_raw_tt`` provides a sensitivity analysis. It removes just the raw
trio–trio transmission score, keeps the same pilot, and recomputes the weights,
working SE and whole-block interval from all remaining terms, including the
sibling-difference REML component when estimable. On the 9,518-offspring
mixed roster, this sensitivity estimate retained 98.6–99.5% of the primary
estimate's information across five architectures. The change in the mean was
less than 0.0002 in every case. Compare these rows and their weights if the
complete-trio families contain few measured siblings.

Preparing two reusable genotype caches
--------------------------------------

Build both caches from the same common mask, allele-copy IBD and within-person
IBD (HBD). Haplotypes use copy indices 0 and 1. Each table is tab-separated
with a header and may be gzipped.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - File
     - Columns
   * - pedigree.tsv
     - family_id, child_id, mother_id, father_id, block_id
   * - genotyped.tsv
     - id, including every typed offspring, parent and sibling in the design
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

Give biological full siblings the same nuclear family ID. Give connected
pedigrees the same dependency block ID. A parent identifier in the pedigree
identifies an observed genome only when it also appears in the genotyped
roster. Keep supported zero-sharing regions in the callable mask and keep
close-relative tracts. A header-only HBD file represents zero observed HBD on
a mask for which the caller actually evaluated autozygosity.

.. code-block:: bash

   snipar-rdr design --pedigree pedigree.tsv --genotyped genotyped.tsv \
     --segments segments.tsv.gz --origins origins.tsv --hbd hbd.tsv.gz \
     --mask mask.tsv --out design.sqlite
   snipar-rdr reml-grm --genotyped genotyped.tsv --segments segments.tsv.gz \
     --hbd hbd.tsv.gz --mask mask.tsv --out diploid.npz
   snipar-rdr joint12 --design design.sqlite --grm diploid.npz \
     --phenotypes phenotype.tsv --trait height --covariates age male pc1 pc2 \
     --out height_joint12

The first cache stores the observed sibling, transmission and trio scores.
The second stores diploid IBD and its sample IDs. The last command checks
agreement of sib-pair sharing and autozygosity across the two inputs and
rebuilds the measured design on the complete cases for this trait. The chosen
covariates enter the phenotype regression and the sibling-difference likelihood.
For an intercept-only analysis omit ``--covariates``.

Reading the result
------------------

Read the ``joint12`` row in ``height_joint12.estimates.tsv``.
``additive_variance`` is on the residualized trait's squared scale.
``h2`` divides it by the mean squared, covariate-adjusted phenotype residual
over the eligible measured offspring. Signed estimates can lie outside [0, 1].
The ``joint`` row is the eleven-component predecessor. The ``existing`` row
combines the sibling and trio regression and working-likelihood components.
It is distinct from the benchmark that combined independently iterated sibling
and trio REML fits.

``working_se`` is the default SE for pooled GRDR. It uses a local linearization
of the fitted sibling-contrast likelihood and the joint Gaussian working
covariance, including estimation of the common phenotype denominator.
``interval_method`` and ``interval_se`` identify the SE for ``lower_95`` and
``upper_95``. Working intervals use the normal multiplier. The default
``joint12`` run fits the full roster once.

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

Use ``--jackknife-workers N`` to request up to N concurrent delete-group fits
(default 1). Each fit shares the loaded design and uses its own phenotype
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

The sibling eigendecomposition requires quadratic storage and generally cubic
time in the number of measured sibling contrasts. Repeated deletions incur
additional eigendecompositions. Pilot the design and a complete fit on a
representative subset before allocating memory for a biobank-sized analysis.

Simulation results and a runnable example
-----------------------------------------

To use the sum of squared transmission IBD for the duo--trio component,
pass ``--duo-trio-denominator q2`` to ``snipar-rdr joint12``. Running the same
command with ``qr`` (the default) uses the measured cross-product of transmission
IBD and offspring IBD. Each command returns the full fit with its own component
weights, working SE, and group-deletion refits. Both sums and their ratio on the
measured roster appear in ``duo_trio_first_stage`` in the QC JSON. Phenotyped
rosters without duo--trio comparisons give the same estimates under both choices.
The squared normalization assumes calibrated transmission IBD. With inferred
tracts, examine held-out-parent calibration, particularly on intervals with
uncertain origin. The All of Us example accepts ``DUO_TRIO_DENOMINATOR=q2``.

Converged REML components
-------------------------

Pass ``--converged-components`` to ``snipar-rdr joint12`` to replace the
whole-sibship and complete-trio pilot scores by separately converged REML
estimates. The whole-sibship likelihood uses independent family blocks with
observed child IBD (including autozygosity on the diagonal), a common
within-sibship covariance and individual residual variance. It uses families
with at least two measured siblings. The complete-trio likelihood uses child
IBD, midparent IBD, both directions of child–midparent sharing, and residual
variance. A singleton with both parents typed can enter the trio component.
Each likelihood fits the estimable fixed-effect space on its own measured
sample. Both divide their direct variance estimate by the same covariate-
adjusted phenotype variance from the full eligible roster.

The estimates table includes ``existing_no_simple_he`` and
``joint12_no_simple_he`` when those comparisons remove an available score.
These fits drop the sibling sum and difference HE regressions and the
partial trio HE regression, then recompute the combination weights.
The corresponding ``_no_sibling_he`` results drop only the two sibling
HE regressions and retain the partial trio HE regression. All these fits
retain the applicable converged components. With origin weighting the same
comparison is available for ``joint12_origin_no_simple_he``. The QC field
``working_component_diagnostics.converged_components`` reports the estimates
at one step and convergence, the fitted variance coefficients, the score
norm and the number of observations in each likelihood. Its
``conditional_se_a`` uses the inverse observed curvature of that likelihood
and is on the direct variance scale. Old component keys
``sibship_fisher`` and ``rdr_fisher`` identify the two replacements throughout
the output. ``one_step_h2_at_same_weights`` reports the original combination
using the same weights.

For a dense complete-trio fit, add ``--dense-trio-reml`` to
``--converged-components`` or ``--ibd-working-weights``. The fit reuses the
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

When used alone, ``--converged-components`` keeps the pilot quadratic
kernels for weighting and analytic standard errors. For fitted genome-wide IBD
weights and score kernels evaluated at convergence, use
``--ibd-working-weights`` (see :doc:`rdr_working_covariance`). The grouped jackknife refits the separate
restricted likelihoods and weights at every deletion. Unidentified or
boundary fits in small samples can prevent delivery of a complete
jackknife. For a single likelihood combining sibling contrasts with
complete-trio levels, use ``snipar-rdr reml-prepare`` and ``snipar-rdr reml``.


On a fixed 9,518-offspring pedigree with 768 matched outcomes per architecture,
convergence increased standalone whole-sibship and complete-trio inverse
sampling variance by 15% and 42% under genetic nurture. Substituting both
maximizers into the 12-component combination at the pilot weights changed
inverse sampling variance by -2.4% (95% panel-deletion interval -4.1% to
-0.6%). For common additive traits the corresponding change was +0.3%
(-0.4% to +1.0%). The two fully iterated constituent fits are available as
a sensitivity analysis. The default mixed-family fit keeps its pilot kernels.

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
     --segments segments.tsv.gz --origins origins.tsv --hbd hbd.tsv.gz \
     --mask mask.tsv --origin-resolved --out design_origins.sqlite
   snipar-rdr joint12 --design design_origins.sqlite --grm diploid.npz \
     --phenotypes phenotype.tsv --trait height --covariates age male pc1 pc2 \
     --origin-resolved --jackknife-groups 12 --out height_by_origin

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

Each family pair has five signed scores (PP, PM, MP, MM and unresolved).
For a mixed pair the first endpoint is ordered by availability, from siblings
with no typed parents through duos to trios. Ties use family ID in lexical
order. An interval is labelled by sex when all genotyped siblings used by
the family design have biological orientation in that family, at both ends
of the comparison. Otherwise its contribution enters the unresolved score.
The signed contributions sum to the pooled score even when opposing terms
cancel. Rebuild from haplotype segments to obtain this design.

Read ``joint12_origin`` and ``joint12`` in the estimates table for the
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
the reuse of each phenotype product. The jackknife refits the weights and
slope on each deletion.

In 32 gene drops on a 9,518-offspring mixed-family roster with sex-specific
recombination maps, the geometric mean ratio of squared paternal-paternal
to maternal-maternal transmission IBD was 1.66 in complete-trio pairs.
The pooled signed score already gives larger deviations more leverage.
Compare the two estimate rows on the same trait and assess their covariance
before translating differences in sharing into precision gains.

In a pedigree-based experiment with 9,518 measured offspring and 768 outcomes
per architecture, joint12 gained 27% information over combined conventional
sibling and complete-trio REML for common additive traits, and 26% under
aligned genetic nurture. In an independent recruitment design with 5,000
full-sibling pairs and no typed parents the corresponding gains over the
whole-pair REML were 27% and 31%. These percentages compare inverse empirical
variances conditional on the simulated pedigrees.

Across the five mixed-family architectures, the 12-component mean was
approximately 0.394–0.402 at a target of 0.40. Nominal 95% normal intervals
using its local working SE covered the target in 94.8–95.8% of the simulated
outcomes. These figures evaluate the working SE. The grouped refit interval is
a different calculation. Recruitment also mattered. In a relative-enriched
subset restricted to one pair per family (2,653 pairs), the mean estimate for
common additive traits was 0.367 at a target of 0.40.

The `All of Us v9 walkthrough
<https://github.com/AlexTISYoung/snipar/tree/development/audit-performance/examples/rdr_aou>`_
contains progressively runnable commands, the release-shaped synthetic
fixture, marker-level origin checks and a complete example from phased VCFs.
For verified full siblings, the workflow calls IBD0, IBD1 and IBD2 with
phased snipar on the filtered v9 phase. A typed parent can inform its internal
phase correction. For comparisons between families, standalone duoHMM refines
the VCF on observed parent--child edges before hap-IBD calls haplotype segments
and within-person HBD. The supported origin labels use that same corrected VCF.

Pass the joined state intervals to ``design --sibling-states``. The design uses
the common genetic map to average half the snipar state, with haplotype edge
counts where either sibling has observed HBD. Pass that design to
``reml-grm --sibling-design`` so the diploid matrix uses the same sibling
entries. A new pipeline run builds both inputs together. The walkthrough includes a parent-masked calibration and the
release-phase baseline. Siblings with no typed parent retain unlabelled
sibling contrasts.
The height outcome in the fixture checks program behavior and has too little
information to support a biological estimate.
