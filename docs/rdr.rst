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
     --jackknife-groups 12 --out height_joint12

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

``working_se`` uses a local linearization of the fitted sibling likelihood and
the joint Gaussian working covariance, including estimation of the common
phenotype denominator. ``jackknife_se`` recomputes the complete estimate after
deleting each group of dependency blocks, including covariates, denominator,
all component weights and the likelihood. ``lower_95`` and ``upper_95`` use the
grouped SE and a Student multiplier. The QC JSON records the group sizes and
replicate estimates. Choose groups large enough to capture the dependencies
relevant to the study. ``--jackknife-groups 0`` is useful for a point-estimation
pilot. A requested joint12 interval requires at least three available groups
and a successful fit in every deletion.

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
