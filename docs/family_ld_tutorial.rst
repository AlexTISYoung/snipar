.. _family_ld_tutorial:

Estimate direct-effect heritability and genetic correlation
===========================================================

Start with observed relatives and two SNIPar robust GWAS summary files. You
will build one chromosome-wide transmission LD reference, use it for both
traits, and combine results from two disjoint groups of families. The commands
below use the installed ``family_ld.py`` script. Installation from a source
checkout uses ``python -m pip install .`` in the project root.

The numerator of the heritability reported here is *segregation variance*.
Imagine sampling another child from each of the same pairs of parents.
Compute the variance of that child's additive direct genetic value conditional
on the parents, then average this variance across families. Divide by the
variance of the phenotype in the reporting population to obtain
``seg_h2_1``. The corresponding correlation measures how genetic deviations
from the parental midpoint covary across the two traits. You can specify
the reporting phenotype variance independently of the GWAS null model.

1. Open the example
-------------------

Download :download:`the example data <examples/family_ld_example.zip>`. All
people and traits are simulated. The 720 full-sib pairs have phased genotypes
at 864 chromosome-20 SNPs derived from public 1000 Genomes haplotypes.
The two summary files contain actual direct-effect estimates from
``gwas.py --robust`` on these siblings. The directory also contains a KING
relationship table describing the same pairs and two disjoint 360-family
cohort analyses.

.. code-block:: bash

    unzip family_ld_example.zip
    cd family_ld_example
    family_ld.py --help

Run steps 2–6 from this directory. The archive includes
``run_tutorial.sh`` for running all these commands with ``bash run_tutorial.sh``.
You can also :download:`read the executable example <examples/family_ld_tutorial.sh>`.

2. Build the reference once
---------------------------

.. literalinclude:: examples/family_ld_tutorial.sh
   :language: bash
   :start-after: # SCORE
   :end-before: # END SCORE

The console should report 1,440 sibling probands and 864 retained SNPs.
For each marker, the program centers offspring dosages on the genotyped
sibship mean. It compares each test SNP with the retained background SNPs
on the same chromosome. The default assigns each connected pedigree entirely
to one of two reference groups and takes a cross-product of their transfers.
This reduces finite-reference noise from squaring a single estimate. The
full GWAS supplies its original summary statistics throughout.

The seed fixes the random signs. This small example uses 64 probes. The
default is 256. The cache stores the allele axes, background count, effect
scales, segregation variances, probe settings and LD scores. A reference
can be reused across phenotypes when the contributing families, variant
set and GWAS designs are sufficiently similar. A trait with substantially
different eligibility can require a separate reference.

3. Estimate one heritability
----------------------------

.. literalinclude:: examples/family_ld_tutorial.sh
   :language: bash
   :start-after: # H2
   :end-before: # END H2

For the example, the empirical population variance of trait 1 is
0.89386712, calculated across all 1,440 phenotyped children with equal
individual weights. Expect ``metrics.seg_variance1.estimate`` near 0.224 and
``metrics.seg_h2_1.estimate`` near 0.250. Their ratio is the supplied
phenotype variance. This background contains one chromosome. In a genome-wide
study, pass the complete set of autosomal caches and summary statistics to
a single fit, for example ``--cache 'ref/chr@.npz'`` and
``--sumstats 'trait1/chr@.sumstats.hdf5'``.

For a phenotype standardized in the target sample, a variance of 1 gives
the corresponding standardized fraction. Otherwise use the empirical
variance in the desired population and measurement units. If this option
is omitted, the program uses the sum of the available fitted null-model
variance components, or its approximation from rounded effective sample
sizes in text files. Covariate adjustment can change that denominator.

4. Estimate genetic covariance and correlation
----------------------------------------------

.. literalinclude:: examples/family_ld_tutorial.sh
   :language: bash
   :start-after: # RG
   :end-before: # END RG

Trait 1 uses HDF5 and trait 2 uses gzipped native text. The command aligns
direct-effect coefficients by chromosome, position, SNP ID and alleles.
Read the fitted components and their genomic-block jackknife standard errors:

.. literalinclude:: examples/family_ld_tutorial.sh
   :language: bash
   :start-after: # INSPECT
   :end-before: # END INSPECT

.. list-table:: Expected results, rounded
   :header-rows: 1
   :widths: 52 24 24

   * - JSON field
     - Estimate
     - Jackknife SE
   * - ``seg_variance1``
     - 0.224
     - 0.275
   * - ``seg_variance2``
     - 0.247
     - 0.058
   * - ``seg_covariance``
     - 0.201
     - 0.149
   * - ``seg_h2_1``
     - 0.250
     - 0.308
   * - ``rg``
     - 0.855
     - 0.166

The fitted correlation is approximately
:math:`0.201/\sqrt{0.224\times0.247}`. The two heritability denominators
cancel in this ratio. A nonpositive fitted genetic variance gives JSON
``null`` for ``rg``. Finite correlations can lie outside the interval
from −1 to 1. Inspect the variances, covariance and their uncertainty
together. ``matched`` reports each input's ID/position matches and allele
mismatches. The example has 864 shared informative tests and zero allele
mismatches. Its uncertainty uses 20 contiguous SNP blocks on one
chromosome. A multi-autosome fit deletes whole chromosomes by default.

5. Use KING relationships or a pooled reference
-----------------------------------------------

.. literalinclude:: examples/family_ld_tutorial.sh
   :language: bash
   :start-after: # POOLED
   :end-before: # END POOLED

Here KING full-sibling edges reconstruct the pedigree, and the entire
reference estimates one squared transfer. Expect ``seg_h2_1`` near 0.256.
This command also illustrates fitting from observed genotypes and saving the
reusable cache in a single call. The change from 0.250 is a sensitivity
comparison on this simulated chromosome.

On real data, ``--king`` plus ``--agesex`` builds first-degree pedigrees.
With the default split reference, optional ``--grm`` (KING IBD segment
relationships) or ``--grmgz`` (GCTA GRM prefix) also joins related pedigrees
above ``--sparse_thresh`` for reference grouping. A single connected
component precludes two disjoint reference groups. ``--reference-mode pooled``
remains usable and includes squared finite-sample LD noise. The original
GWAS can retain its entire sparse GRM with either reference mode. The
reference approximates the trait-specific mixed-model weighting. See
:ref:`observed_king_input` and :doc:`family_ld` for input formats.

6. Combine the two cohorts
--------------------------

Each cohort's summary statistics were obtained by fitting the GWAS to its
own 720 children. Whole sibships were assigned to alternate cohorts.
Run each cohort's reference using its eligible individuals. Both use
``common_scales.tsv``, which specifies the same allele axes and pooled
offspring dosage SDs, and identical probe settings.

.. literalinclude:: examples/family_ld_tutorial.sh
   :language: bash
   :start-after: # META
   :end-before: # END META

``cohorts.json`` lists each cohort's signed cache and two summary files,
the two full-population phenotype variances and target weights of 0.5 each.
Paths are relative to the manifest. Open ``results/meta.json`` and compare:

* ``estimate`` combines the cohort-specific marginal SNP effects by
  precision and uses their signed LD projections to account for
  cross-cohort tagging. This common-effect model gives trait 1 segregation
  heritability 0.292 and genetic correlation 0.651.
* ``cohort_first.estimate`` estimates segregating genetic variances and
  covariance separately in each cohort, averages these components with the
  target weights and then forms the ratio. This model allows different
  effects between cohorts and gives 0.277 and 0.563, respectively. The
  cohort-level component estimates are in ``cohort_first.by_cohort``.

These numbers are estimates from one small, simulated chromosome. The
meta-analysis uses a paired delete-autosome jackknife and needs at least
three autosomes for its SE. A one-chromosome demonstration therefore has
``null`` chromosome-jackknife SEs. Use a common genome build, SNP panel,
effect scales, phenotype units and reference mode in a consortium.
Shared-effect analysis also needs identical random signs and retained
signed projections. Deduplicate participants across cohorts or supply
measured sampling-error correlations as documented under
:ref:`family_ld_meta`. The example cohorts have disjoint participants.

.. _family_ld_runtime:

Running on a biobank
--------------------

See the :ref:`height and BMI walkthrough <family_ld_biobank>` for a runnable
22-autosome analysis using native robust GWAS files.

Use one cache per autosome, with ``@`` in the output path. The underlying
file readers support ``--bed``, ``--bgen`` and ``--vcf``. Full trios and
sibships support dosage contrasts. For a phased isolated duo, the
parent-to-offspring transmitted allele is inferred by SNIPar's duo HMM.
An unphased isolated duo supplies no reference row. A ``--keep`` file selects
eligible probands. Genotyped relatives can still supply the information
needed to construct their contrasts.

For planning an All of Us or other biobank analysis, count eligible **proband rows**. A fully represented
sibpair contributes two centered rows to this implementation. A KING table
can contain multiple pairs per person. For a chromosome with :math:`N`
eligible rows and :math:`M_0` markers entering contrast construction,
budget about :math:`4NM_0` bytes of scratch for its float32 contrast matrix,
plus genotype conversion, HMM and filesystem overhead when applicable.
Set ``--tmpdir`` to a disk with sufficient capacity. Signed split caches add about
:math:`8 M B` bytes per chromosome for :math:`M` retained markers and :math:`B`
probes.

In a pilot with 36,000 simulated probands (50% isolated duos), the installed
score command took 50.1 seconds for 8,192 SNPs and 181.4 seconds for 16,384
SNPs. Both runs used phased one-bit BGEN, 256 probes, two threads and a
16-GiB Apple M2 Pro. In one paired run at 16,384 SNPs, increasing
``--probe-block`` from 32 to 128 reduced elapsed time to 71.0 seconds. The
maximum change in LD scores was below :math:`2\times10^{-15}`. Extrapolating
the original 32-probe-block slope over 2,048 to 16,384 SNPs to
22 serial autosomes gives about 3.3 hours for one million input SNPs all
retained for scoring. Slopes across adjacent pilot sizes gave 1.8–4.5 hours
for the same workload. When a scale manifest selects a subset, the duo HMM
still scans the source chromosome's biallelic loci before the manifest is
applied. Projection uses the retained SNPs. Scratch-disk throughput and
memory pressure can change the elapsed time at biobank scale.

For a hardware-specific wall-time estimate, time the actual ``score`` command
on a representative chromosome, with the planned genotype format, proband
composition, probe count and BLAS thread allocation. The projection work
scales as :math:`NMB`. With the same probands and settings across chromosomes,
multiply the pilot projection time by total retained marker count divided
by pilot marker count. Budget conversion, pedigree preparation, HMM phasing,
disk and scheduling separately. Chromosomes can be separate jobs with
distinct outputs and scratch locations. A full-precision ``--exact``
reference scales quadratically in markers per chromosome. Fitting further
traits from finished caches needs only their scalar LD scores and matched
summary statistics for a single-cohort analysis.
