Sibling IBD, autozygosity and reference panels
==============================================

Two siblings may inherit the same homolog from their father. They can also
inherit *different* parental homologs that descend from a common ancestor.
Mendelian imputation needs to distinguish which homologs were transmitted.
For a sibling comparison of heritability we also need to know how many
ancestral copies the siblings share, including matches within each person.

This example runs both analyses on a laptop. It uses a separate reference
panel for allele frequencies and linkage disequilibrium (LD). Reference
panels and population maps can also be used with the ordinary sibling
caller.

.. rubric:: Run the example

Download :download:`family_ibd_reference.py <examples/family_ibd_reference.py>`
and choose a new directory. With SNIPar installed, run::

   python family_ibd_reference.py sibling_example

The script creates 600 independent reference people, two sibling pairs
and a family with three children. It simulates 600 SNPs on chromosome 22, writes
the pedigree and VCFs, runs the commands below and checks the five sibling
comparisons. No network access or hap-IBD installation is required.
The script omits the genotype quality filter because these simulated
genotypes are already hard calls.

One father and mother have a long stretch of sequence in common. One
child inherited this sequence from both parents. The other inherited it
from the father only. Over that stretch both of the first child's copies
match one of the second child's copies. There are **two** matches between
ancestral copies, but only **one** transmission of the same physical
parental homolog to the two children.

.. _ibd_reference_panel:

Use a reference panel in small studies
--------------------------------------

SNIPar uses allele frequencies to evaluate how unusual an allele match
would be by chance. It uses LD weights to limit how often nearby SNPs
count the same evidence. With a few families, a long sequence passed on
by a single parent can dominate both calculations. The sample size for
this purpose is the number of people supplying genotypes to the caller,
even if the VCF originally contained many more people.

.. warning::

   Using the test siblings themselves can severely underestimate
   chromosome sharing, particularly with unphased genotypes. Calibrate
   once on a larger panel before splitting families into batches. See
   the :ref:`comparison on real and simulated data <ibd_reference_validation>`.

**Choose a panel** of unrelated people with similar ancestry, on the same
genome build, strand and SNP scaffold as the study. Exclude the test
families when evaluating accuracy. A large biobank can set aside
unrelated individuals from the same release. Ancestry labels for maps do
not change the allele frequencies or LD weights. Supply a panel that
represents the population being analyzed.

**Build once.** The example uses the following command from inside the
example directory, with a fresh output prefix::

   ibd.py --make-reference --vcf panel.vcf --no-quality-filter \
       --out calibration_@

For a cohort, select unrelated individuals with a one-column list of IDs
or two columns named ``FID IID``. The list may be gzipped. Use the
usual quality filters. If working
on a panel with a separate PLINK or BGEN input, replace ``--vcf`` with
``--bed`` or ``--bgen`` and the corresponding input prefix::

   ibd.py --make-reference --vcf reference/chr@.vcf.gz \
       --reference-keep unrelated.txt --out calibration_@

**Apply to all families.** Both ``ibd.py`` and ``family.py`` accept
``--ibd-reference``. Use the same file to compare callers. The example
creates ``panel22.ibd.reference.tsv.gz`` automatically::

   family.py --ibd --vcf children.vcf --pedigree ped.txt \
       --ibd-reference panel@.ibd.reference.tsv.gz \
       --p_error 0.001 --no-quality-filter --out regular_@

You can also supply a whitespace-delimited text file, optionally gzipped.
Each row represents a variant. A minimal example is::

   CHR  BP        A1  A2  AF    WEIGHT
   22   20000000  A   G   0.72  0.20
   22   20025000  G   A   0.31  0.35

* Supply ``AF`` (frequency of **A1**), ``WEIGHT``, or both. You may replace
  ``WEIGHT`` by ``L2``. SNIPar uses :math:`1/\max(1,L_2)` and accepts
  supplied weights in :math:`(0,1]`. The reference builder estimates
  :math:`L_2` as one plus the sum of sample-size-corrected squared dosage
  correlations with other retained markers less than 1 cM away.
* Match chromosome, bp and both alleles. Reversing allele order
  changes the frequency to :math:`1-p`. No strand flip is inferred.
  Optional ``SNP`` and ``N`` columns record marker ID and number called.
  Ambiguous matches fail. Only matched markers enter the IBD model.
  Check the printed counts. With reference AF the MAF filter uses that
  panel, so a site fixed in the observed siblings can still contribute.
  Missingness and genotype-error filters still apply to the study.
* With AF alone the caller estimates LD on the retained study markers.
  With LD alone it estimates frequencies from the study siblings.
  Supplying both skips the in-sample LD calculation entirely.
  Build LD weights on the actual analysis scaffold. Extra SNPs used only
  in the reference LD sum can unduly reduce the information per study SNP.

**If no reference is supplied**, frequencies come from all genotyped
siblings in the current chromosome batch. For LD the caller uses distinct
individuals. With at least 500 connected full-sib groups it selects one
representative from each of up to 1,000 groups. With fewer groups it uses
up to 1,000 distinct siblings. The selection uses a fixed seed. Each
missing calibration quantity generates a warning in small samples. The
500-group warning is a practical reminder. Precision also depends on
marker density, ancestry composition and relatedness between families.
When the table includes ``N``, the caller also warns if fewer than
500 people contributed to at least half the matched sites. The log
reports the source of each quantity and the retained marker count.

.. _ibd_transition_maps:

Choose the recombination map
----------------------------

For GRCh38 autosomes, omit ``--map`` to use the sex-averaged deCODE map
bundled with SNIPar. A warning names the assumed build. A populated BIM
cM column takes precedence over the bundled map. An explicit SHAPEIT
``--map`` with ``pposition gposition`` takes precedence over both.
If your positions use GRCh37, set ``--genome-build GRCh37`` and provide
a matching map or informative BIM positions. SNIPar does not lift over
coordinates. To write the common map in PLINK format for hap-IBD, use::

   snipar-maps export --chrom chr22 --out chr22.map

**Optional population maps.** Download and prepare the GRCh38 panel
once, on a machine with network access. The first command prepares the
26 constituent populations. The second illustrates a smaller selection
when only a few codes are needed::

   snipar-maps prepare --groups ALL --out maps
   snipar-maps prepare --groups CEU YRI SAS --out maps

These are 1000 Genomes maps inferred from LD by
`Spence and Song (2019) <https://doi.org/10.1126/sciadv.aaw9206>`_.
SNIPar verifies the public archives against the checksums in the
`stdpopsim catalog <https://github.com/popsim-consortium/stdpopsim/blob/main/stdpopsim/catalog/HomSap/genetic_maps.py>`_.
Only the preparation command downloads files. For offline use copy the
prepared directory or supply ``--archives DIRECTORY`` containing
``PyrhoCEU_GRCh38.tar.gz`` and the other requested archives.
Without ``--out`` the command uses the cache in ``SNIPAR_MAP_DIR`` or
under ``~/.cache/snipar``.

.. list-table:: Supported labels
   :class: estimator-options
   :header-rows: 1
   :widths: 32 68

   * - Superpopulation
     - Population codes
   * - AFR
     - ACB, ASW, ESN, GWD, LWK, MSL, YRI
   * - AMR
     - CLM, MXL, PEL, PUR
   * - EAS
     - CDX, CHB, CHS, JPT, KHV
   * - EUR
     - CEU, FIN, GBR, IBS, TSI
   * - SAS
     - BEB, GIH, ITU, PJL, STU

Supply either level, or both in one file. An optional leading ``FID``
column is ignored. For the example, a file ``labels.txt`` could contain::

   IID        ancestry
   child0_0   CEU
   child0_1   EUR
   father1    YRI
   child1_0   AFR
   child1_1   AFR
   father2    DEFAULT
   child2_0   DEFAULT

These arbitrary labels illustrate syntax. They convey no ancestry
information about the synthetic genotypes. A population code selects
one map. A superpopulation code averages the maps of its constituent
populations equally. ``DEFAULT`` selects the common map. For an admixed
sample you can instead provide nonnegative weights, normalized within
each row, for example::

   IID        AFR   EUR   SAS
   child0_0   0.6   0.4   0
   child1_0   0     0.3   0.7
   child2_0   0     0.3   0.7

Run with the relevant labels in ``labels.txt`` and a directory containing
all the corresponding maps::

   family.py --ibd --hbd --vcf children.vcf --pedigree ped.txt \
       --ancestry labels.txt --ancestry-maps maps \
       --ibd-reference panel@.ibd.reference.tsv.gz \
       --no-quality-filter --p_error 0.001 --out mapped_@

For custom maps use ``--ancestry-maps manifest.txt`` with columns
``ancestry map`` and one SHAPEIT-format map path per label. Relative
paths are resolved against the manifest directory. For example::

   ancestry map
   PANEL1   panel1/chr@.txt
   PANEL2   panel2/chr@.txt

**Whose meiosis?** A labelled parent supplies the map on that side.
Otherwise the caller uses the mean weights of labelled siblings in the
family. Supply at least one labelled sibling or labels for both parents.
The joint HBD model uses a separate transition rate for each parental
side. The ordinary sibling model uses their mean. Native duoHMM uses
the transmitting parent's label, then the child's label, then the family
mean. Use ``DEFAULT`` to specify the common map explicitly.

**Which distance?** The transition maps change the prior probability of
a crossover. They do not change the cM used for the LD window, segment
lengths, common mask, hap-IBD or GRDR. The prepared maps preserve the
deCODE distance between successive anchors spaced about 1 cM apart.
Within each interval, local increments are proportional to the LD map
after setting aside gaps over 100 kb, raw jumps over 0.5 cM and regions
outside its support. Those regions retain the deCODE increments. This
calibration is part of SNIPar. The source maps themselves estimate
historical recombination. A family-wide mixture does not identify local
ancestry or provide a sex-specific pedigree map.

.. _family_hbd:

Joint inference of sibling IBD and autozygosity
-----------------------------------------------

Use ``--hbd`` to fit the **experimental** joint model. It accepts phased
haplotypes or unphased dosages. The ordinary sibling model remains the
default. The following example generates both the local posteriors and
imputed genotypes::

   family.py --impute --hbd --vcf children.vcf --pedigree ped.txt \
       --ibd-reference panel@.ibd.reference.tsv.gz \
       --p_error 0.001 --no-quality-filter --out hbd_@

For IBD alone use ``ibd.py --hbd --posterior`` or
``family.py --ibd --hbd --posterior``. Both always write the
:ref:`pair summary <family_posterior_output>`. Add ``--posterior``
when you need marker probabilities, the GRDR mask or later imputation.

.. list-table:: Reading the summary for one sibling pair
   :class: estimator-options
   :header-rows: 1
   :widths: 33 67

   * - Column
     - Quantity averaged over the chromosome or genome
   * - ``PropIBD_cM``
     - Fraction of parental homologs transmitted to both siblings, :math:`T/2`.
   * - ``F1_cM``, ``F2_cM``
     - Probability that the two homologs in each child descend from the same ancestral copy.
   * - ``R_cM``
     - Expected number of matches among four cross-child homolog pairs divided by two. This can exceed one.
   * - ``D_cM``
     - :math:`R-(F_1+F_2)/2`. The direct additive contribution to the variance of the sibling phenotype difference is proportional to :math:`2(1-D)`.

These quantities are unitless. The suffix identifies the averaging
measure. Columns ending in ``_Mb`` weight by physical distance. In the
example, ``child1_0`` and ``child1_1`` share one paternal homolog. The
script gives approximately :math:`F_1=0.664`, :math:`F_2=0` and
:math:`R=0.832` across the observed chromosome. Thus
:math:`D=0.832-0.664/2=0.500`. The agreement with :math:`T/2` in this
particular family need not hold in another one.

**How the calculation works.** At each marker, label the four physical
parental homologs. There are 15 ways to partition them into ancestral
lineages. For example, if the father's first homolog and the mother's
second homolog match, there are three distinct ancestral alleles to
draw. For each partition the hidden Markov model follows the paternal
and maternal transmissions and, for phased data, each person's haplotype
order. Genotyped parents enter the likelihood directly. The caller does
not treat the duoHMM labels inferred from those same genotypes as new
observations. ``--no-duohmm`` disables the separate labeling step.
For an imputation control, remove the parent from the genotype input
before fitting the model. Masking with ``-c`` occurs too late and cannot
be combined with an HBD fit.

Between markers a meiosis changes homolog with probability
:math:`(1-\exp(-2d/100))/2` over :math:`d` cM. The ancestral partition
is redrawn with probability :math:`1-\exp(-d/L)` using the mean of the
two parental map distances. The working parameter ``--hbd-tract-cm``
sets :math:`L` (12.5 cM by default). It is a mean renewal distance.
The same partition can recur. ``--hbd-prior 0.03 0.009 0.001`` gives
the respective prior masses for one cross-parent match, one
within-parent match and more complex partitions. Each mass is divided
equally among the partitions of that type. The remainder gives four
distinct homologs. These are working assumptions. To assess their effect
use the same files and ``--hbd-prior 0 0 0`` for a fit with four distinct
founder lineages.

The emission sums over Bernoulli alleles of distinct ancestral lineages.
The per-allele error probability is half the specified genotype error
rate. The LD weight tempers the log likelihood. With phased, typed
parents, evidence for the child's copy matching a typed physical homolog
is restored using the conditional transmission likelihood under distinct
founder homologs. Consequently the probabilities are model-based scores.
Assess calibration on the study's marker panel and pedigrees.

**Family size and imputation.** Complete sets of two to four siblings are
fit jointly. For larger or incomplete sets, SNIPar fits pairs and GRDR
averages repeated estimates of a child's :math:`F`. In the joint model
a hard call maximizes the posterior of the vector of physical sharing
counts at that marker. An outbred phased pair with four distinct
lineages has the same transmission marginals as the ordinary model
without parental labels. Their hard calls can differ because the
ordinary model uses a path across markers.

In ``*.ibd.posterior.hdf5``, ``probabilities`` refers to physical
transmissions. ``hbd/sharing`` holds :math:`F_1,F_2,R` for each pair
and marker. A family posterior also stores the genotype evidence needed
to verify reuse. Protect it like the input genotypes. ``--impute``
averages over the joint states for the unobserved parent or the mean of
the two unobserved parents. A shared ancestral allele contributes once
to its likelihood and once for each copy in the target genotype.
For an unseen lineage the prediction uses the reference AF when supplied,
unless PC-adjusted imputation frequencies are available.

The override applies only at uniquely matched SNPs with compatible
alleles, complete genotype evidence and the same family and phase order.
The ordinary imputation remains in place for other SNPs and larger
sibships. Check ``hbd_num_sibships`` in the imputation HDF5 file for the
number of replacements per marker. ``robust_imputed_par_gts`` retains
the physical-transmission construction. Supplying ``--ibd-reference``
alone calibrates the caller, without changing the ordinary imputer's
frequency model.

.. _sibling_hbd_design:

Use the joint moments in GRDR
-----------------------------

For sibling sharing or imputation alone no external IBD caller is needed.
For GRDR construct a **single common callable mask** in the same cM
coordinates as the posteriors. In the example the mask covers the whole
observed marker span. For new data use the intersection of the callable
regions across all inputs. From the example directory run::

   snipar-rdr sibling-hbd --posterior hbd_@.ibd.posterior.hdf5 \
       --mask mask.tsv --out sibling_posterior.tsv.gz

This step integrates each posterior only over its overlap with the
mask, with boundaries at genetic midpoints. Supply all chromosome files.
For batched runs, list all HDF5 files after ``--posterior``. Each pair
must occur exactly once per chromosome. The resulting table has one row
per pair and chromosome, with a fingerprint of the mask. For a cohort, use that file in
:ref:`the design command <rdr_ibd_inputs>`::

   snipar-rdr design --genotyped genotyped.tsv --pedigree pedigree.tsv \
       --mask mask.tsv --sibling-states sibling_posterior.tsv.gz \
       --segments segments.tsv.gz --hbd hbd.tsv.gz --origins origins.tsv \
       --out design.sqlite

The posterior replaces both the sibling relationship and each sibling's
inbreeding coefficient. Hap-IBD still supplies sharing **between** families
and HBD for other people. Omit the external ``--hbd`` file only when every
genotyped person is covered by a native sibling estimate. The
``--segments`` file is still required. Reuse the same mask, haplotype
segments, HBD file if applicable and ``--sibling-design design.sqlite``
when building a GRM. The local ``--copy-reference`` construction requires
intervals and cannot use chromosome summaries.

In the All of Us workflow set ``SIBLING_HBD=1`` before
``call_chromosome.sh`` or ``run_workbench.sh``. It performs the integration
after defining the common mask. Use ``IBD_REFERENCE``, ``ANCESTRY`` and
``ANCESTRY_MAPS`` to pass the corresponding files. The external duoHMM
and hap-IBD steps still use one common map. Changing the reference, masks
or caller requires new chromosome output, the design and any derived GRM.

.. _ibd_reference_validation:

Validation and limits
---------------------

On a public chromosome 22 development set of five families, we masked
both parents and used the same phase and 34,350 SNPs in each comparison.
The table shows agreement with 7,916 withheld Mendelian transmission
labels. For the ordinary caller we changed the source of allele
frequencies (AF) and LD weights separately. The external panel comprised
728 people outside the test families.

.. list-table:: Correct physical sharing states with both parents masked
   :class: estimator-options
   :header-rows: 1
   :widths: 26 26 22 26

   * - AF source
     - LD source
     - Phased
     - Unphased
   * - Ten siblings
     - Ten siblings
     - 92.3%
     - 21.0%
   * - Reference
     - Ten siblings
     - 93.0%
     - 35.9%
   * - Ten siblings
     - Reference
     - 96.5%
     - 97.7%
   * - Reference
     - Reference
     - 96.7%
     - 98.4%

On 69.3% of the map, held-out flanking markers identified sharing on
both parental sides. We averaged the posterior fraction of physical
homologs shared over those intervals separately in each family. Supplying
both reference quantities reduced the mean absolute error of this
chromosome average from 0.0206 to 0.0031 with phased data and from
0.3095 to 0.0041 with unphased data. When reference AF also allowed
sites fixed in the siblings to enter the analysis, we retained all
54,035 SNPs. Agreement was then 96.7% and 98.6%, respectively.

For the joint model on the original 34,350 phased SNPs, agreement was
94.9% with in-sample calibration and 97.5% with the external panel.
With one parent observed and external calibration, the ordinary and
joint models gave 98.4% and 98.7%. The joint model restricted to four
distinct homologs performed similarly. Despite higher local agreement,
the joint model's mean absolute error for the chromosome average of
physical sharing with the external panel and neither parent observed
was 0.0139, compared with 0.0031 for the ordinary model.

These linked observations come from only five families. They identify
physical transmission. They cannot establish the accuracy of inbreeding
coefficients or ancestral sharing. Some reference participants also
contributed to statistical phasing. Use an independent set of families
to assess the two callers in a new cohort.

A separate chromosome 22 test simulated 360 sibling pairs on phased donor
haplotypes, with an independent panel of 500 people for calibration.
Six equally weighted mating designs included first cousins, double
first cousins, an inbred father and families with mixed ancestry.
The table compares the ordinary phased caller combined with 2 cM
hap-IBD tracts against the joint model. The target is the chromosome
average of :math:`D` from the simulated pedigree.

.. list-table:: Prediction of sibling sharing on simulated chromosome 22
   :class: estimator-options
   :header-rows: 1
   :widths: 18 26 19 17 20

   * - Typed parents
     - Method
     - Mean error
     - RMSE
     - Correlation
   * - Neither
     - Ordinary + hap-IBD
     - −0.00003
     - 0.01735
     - 0.99725
   * - Neither
     - Joint
     - +0.00221
     - 0.01470
     - 0.99807
   * - One
     - Ordinary + hap-IBD
     - −0.00655
     - 0.03025
     - 0.99214
   * - One
     - Joint
     - +0.00244
     - 0.01476
     - 0.99807

The simulated pedigree assigns distinct origins to the donor chromosomes.
Some donor haplotypes already shared long segments. In a separate check
we broke up that sharing by permuting donor haplotypes within ancestry
every 0.5 cM while retaining the same simulated transmissions. Mean
errors for the joint caller were then −0.00088 and −0.00034, respectively.
Permuting haplotypes also changes long-range LD. This check cannot
determine the true inbreeding of the original donors.

To check the small-sample warning, we split the 360 families into 72
batches of five and repeated the analysis. With both parents masked and
unphased genotypes, external AF and LD increased the ordinary caller's
mean transmission agreement from 57.2% to 96.2%. The correlation of
estimated and true chromosome averages of :math:`T/2` rose from 0.883
to 0.981. Agreement was already 96.1% when estimating both quantities
from 60 sibling pairs at a time on this particular scaffold.

With phased genotypes, the ordinary caller's agreement increased from
95.98% to 96.65% (difference 0.67 percentage points, paired 95% bootstrap
interval 0.45 to 0.92, resampling whole batches). The joint model's
agreement increased from 96.29% to 96.73% (difference 0.44 percentage
points, interval −0.004 to 0.81). Its correlations with true chromosome
averages of :math:`D` were 0.99804 and 0.99807. The importance of an
external panel depends on phasing, marker density and sample composition.

.. figure:: figures/ibd_calibration.png
   :width: 100%
   :alt: External LD weights markedly improve unphased IBD calls in five families. Phased calling is less sensitive to calibration sample size.

   **Calibrating the ordinary sibling caller.** In **a** and **b** the
   same five sibling pairs supplied the test data. Mean absolute error
   refers to the fraction of physical homologs shared over the intervals
   supported by parental transmissions. In **c** and **d** we regrouped
   360 simulated sibling pairs to vary the number of families used to
   estimate AF and LD. Each point summarizes the same 360 pairs. The
   last point uses a separate panel. Correlations are across pairs for
   the posterior and true chromosome averages of :math:`T/2`.

These results concern one chromosome under a deliberately enriched mix of
pedigrees. They do not quantify a gain in heritability precision. The
small positive error in the joint estimate, sensitivity to the marker
panel and limited empirical validation warrant checking both methods
before adopting the joint caller in a new cohort. The GRDR estimator
itself is unchanged.
