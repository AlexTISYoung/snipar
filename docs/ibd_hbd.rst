Sibling IBD, autozygosity and reference panels
==============================================

Two siblings may inherit the same homolog from their father. They can also
inherit *different* parental homologs that descend from a common ancestor.
Mendelian imputation needs to distinguish which homologs were transmitted.
For a sibling comparison of heritability we also need to know how many
ancestral copies the siblings share, including matches within each person.

This example runs both analyses on a laptop. It uses a separate reference
panel for allele frequencies and linkage disequilibrium (LD). Reference
panels and crossover maps can also be used with the ordinary sibling
caller. See :ref:`maternal and paternal crossovers <ibd_sex_maps>` to use
the sex of the transmitting parent and :ref:`choosing the sibling model
<choose_sibling_model>` to allow for related parents.

.. rubric:: Run the example

Download :download:`family_ibd_reference.py <examples/family_ibd_reference.py>`
and choose a new directory. With SNIPar installed, run::

   python family_ibd_reference.py sibling_example

The script creates 600 independent reference people, three sibling pairs
and a family with three children. It simulates 600 SNPs on chromosome 22, writes
the pedigree and VCFs, runs the commands below and checks the six sibling
comparisons. No network access or hap-IBD installation is required.
The script omits the genotype quality filter because these simulated
genotypes are already hard calls.

One father and mother have a long stretch of sequence in common. One
child inherited this sequence from both parents. The other inherited it
from the father only. Over that stretch both of the first child's copies
match one of the second child's copies. There are **two** matches between
ancestral copies, but only **one** transmission of the same physical
parental homolog to the two children. In the last family the siblings
share an ancestral copy even though each received a different homolog
from each parent. See :ref:`the calculation <two_kinds_of_ibd>` below.
The final step adds their mother's genotypes and checks the
:ref:`parental sharing and transmission probabilities <ibd_typed_parents>`.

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
unrelated individuals from the same release. Changing the crossover map
leaves allele frequencies and LD weights unchanged. Choose the reference
panel separately.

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

With external allele frequencies the log also reports the mean absolute
difference from the frequencies observed in genotyped siblings. The program
compares the same counted allele on the retained sites with observed
sibling calls. The diagnostic reuses counts from the genotype read. It
never changes the fitted model. If the difference is unexpectedly large,
check allele coding, genome build and the populations represented in the
panel. Even a well matched reference can differ appreciably in a small
sample. A single cohort average can conceal a poorly represented group or
a mismatch in LD.

.. _ibd_transition_maps:

Choose the recombination map
----------------------------

For GRCh38 autosomes, omit ``--map`` to use the sex-averaged deCODE map
bundled with SNIPar. A warning names the assumed build. A populated BIM
cM column takes precedence over the bundled map. An explicit ``--map``
takes precedence over both and accepts :ref:`either format <common_genetic_map>`
(headered ``pposition gposition`` or four-column PLINK).
If your positions use GRCh37, set ``--genome-build GRCh37`` and provide
a matching map or informative BIM positions. SNIPar does not lift over
coordinates. To write the common map in PLINK format for hap-IBD, use::

   snipar-maps export --chrom chr22 --out chr22.map

.. _ibd_sex_maps:

Which map does the phased caller use?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The common map answers **how long is the segment?** Two different
maps answer **how likely is a crossover in the father or the mother?**
On GRCh38 autosomes, phased SNIPar uses the bundled paternal and maternal
deCODE crossover maps automatically. It prints the assumed genome build.
No map download or participant labels are needed. For example::

   family.py --vcf chr@.vcf.gz --pedigree ped.txt --ibd --auto-hbd \
       --posterior --out sib_@

Check the ``FATHER_ID`` and ``MOTHER_ID`` columns of the pedigree. The
first haplotype in a phased file need not be paternal.

* For a genotyped mother and child, SNIPar's parent-of-origin model
  uses the maternal crossover probabilities to follow which of the
  mother's two physical homologs she transmitted.
* The phased sibling model follows transmissions from **both** parents.
  It averages over uncertain parental assignments. With neither parent
  genotyped, the rate differences alone cannot establish parental origin
  with certainty.
* The common map sets the scale for LD windows, renewal of older
  ancestral sharing, interval lengths, masks and summaries. The
  external duoHMM and hap-IBD commands in the Workbench workflow
  also use the common map. Unphased sibling inference uses this map.

For a distance :math:`d` cM on the relevant parent's map, the probability
that one child's transmitted homolog changes is
:math:`(1-\exp(-2d/100))/2`. If the state records only whether two children
received the same homolog, it changes when exactly one of their two
transmissions changes, with probability :math:`(1-\exp(-4d/100))/2`.
A phasing switch changes the order of the recorded haplotypes and
has a separate probability.

**Custom maps.** Supply each cumulative curve in either
:ref:`supported format <common_genetic_map>` (headered ``pposition gposition``
or four-column PLINK). The ``@`` expands to a chromosome number.
The following example also overrides the common reporting map::

   ibd.py --bgen chr@ --pedigree ped.txt --phased-ibd --map average_@.txt \
       --paternal-map paternal_@.txt --maternal-map maternal_@.txt --out sib_@

To use one curve for all transmissions, supply ``--sex-averaged``. For
example, use ``--map study_@.txt --sex-averaged`` to supply a single custom
map. On GRCh37 and outside autosomes 1–22, the caller uses the common map
unless you provide both crossover curves. All coordinates must be on the
same build. To inspect a bundled curve, run::

   snipar-maps export --chrom 22 --sex maternal --format snipar --out mother22.txt

The bundled sex-specific curves integrate the 1-Mb **crossover** rates
from `Halldorsson et al. (2019) <https://doi.org/10.1126/science.aau1043>`_
as distributed in the `deCODE tables
<https://github.com/DecodeGenetics/PalssonEtAl_Nature_2024/tree/v1.0.0/data/maps>`_
accompanying `Pálsson et al. (2025) <https://doi.org/10.1038/s41586-024-08450-5>`_.
SNIPar linearly interpolates cumulative cM within each bin. The original
higher-resolution sex-averaged map still supplies the common scale.

.. _choose_sibling_model:

Which sibling model should I use?
----------------------------------

For the GRDR chromosome workflow, leave ``SIBLING_HBD=auto`` at its
default. To make the same choice with the standalone caller, use::

   ibd.py --phased-ibd --auto-hbd --posterior \
       --vcf children.vcf --pedigree ped.txt --out sib_@

Imagine that the siblings' father and mother inherited a copy of the
same ancestral haplotype. One child may receive it from the father and
the other from the mother. They can share the segment even if neither
has a run of homozygosity. The automatic choice therefore uses two
checks. It never uses the phenotype.

1. Look for a long homozygous tract in either child or a genotyped
   parent. A positive screen selects the model that allows identical
   parental homologs.
2. Also look for sharing unexplained by the ordinary phased path. This
   includes a long shared haplotype during IBD0, or matching diploid
   genotypes during a run with fewer than two shared parental copies.
   A positive screen on either test selects the general model for the
   entire pair and chromosome.

Each run must span at least 2 cM and 100 retained markers with at most
one mismatch. A gap over 0.5 cM breaks the run. An unflagged pair gets
the ordinary posterior and zero inferred inbreeding on that chromosome.
The full model is used directly for larger sibships, unphased input,
missing calls, spans below 2 cM and scaffolds outside 50–300 retained
markers per cM or below 100 markers. In groups over four siblings or
incomplete sets of pairs the full model is fitted pairwise.

The log gives counts for each decision. With ``--posterior``, indices in
``hbd/selection`` correspond to the rows of ``pairs``. The ``codes``
attribute lists the reasons in order from zero. A negative screen can
miss short or poorly marked tracts. Use ``--hbd`` to model related
parental copies in every family, particularly for known consanguinity
or if the defaults have not been checked in your population. Standalone
``ibd.py`` and ``family.py`` retain ordinary inference if neither flag is
given. For imputation in an inbred pedigree use ``family.py --impute --hbd``
to retain the full parental posterior for every eligible family.

.. _family_hbd:

Joint inference of sibling IBD and autozygosity
-----------------------------------------------

Use ``--hbd`` to fit the general model to every family. It accepts phased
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
     - Expected fraction of the two transmissions shared, :math:`E[T]/2`.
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
particular family need not hold in another one. For example, the last pair
gives the following map averages (rounded)::

   Sibling 1   Sibling 2    T/2     F1     F2      R      D
   child3_0    child3_1     0.000  0.000  0.000  0.236  0.236

The imputation uses information from four distinct parental homologs.
The GRDR design retains their ancestral matches. Passing the transmission
fraction directly to GRDR would discard them.

.. _two_kinds_of_ibd:

Which sharing measure should I use?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Suppose the father's two homologs are A and B, and the mother's are C
and D. A and D descend from the same ancestral copy on this interval.
The first sibling inherits A and C. The second inherits B and D.
The middle interval for ``child3_0`` and ``child3_1`` in the example
above has exactly this configuration. Their father was genotyped.

* **For imputation**, the children received different homologs from
  both parents. This is transmission IBD0. Together they reveal all
  four parental homologs. In the absence of error, subtracting the
  known father's genotype from the sum of the two offspring genotypes
  gives the mother's genotype.
* **For GRDR**, one of the four comparisons between a copy in the
  first child and a copy in the second matches by descent (A with D).
  Thus :math:`R=1/2`. Neither child is autozygous, so
  :math:`F_1=F_2=0` and :math:`D=1/2`. Screening only for runs of
  homozygosity can miss this example.

Now let the same parents transmit AD and BC. There is still no shared
physical transmission. The first child is autozygous and there is no
match between the children. This gives :math:`R=0`, :math:`F_1=1`,
:math:`F_2=0` and :math:`D=-1/2`. A negative :math:`D` is possible.

These are calculations with known transmissions. With untyped parents,
a long shared segment can be consistent with either transmission of a
single homolog twice or sharing of different homologs by descent. The
caller averages over the possible states. A confident estimate of
:math:`R` can coexist with uncertainty about how many parental
homologs the children received.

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
is redrawn with probability :math:`1-\exp(-d/L)` on the common reporting map. The working parameter ``--hbd-tract-cm``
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
to verify reuse. Protect it like the input genotypes. ``hbd/parental``
contains the dosage intercept, the coefficient of the allele frequency
for unseen ancestral copies, and the expected count of **physical**
parental homologs represented by the family. Each dataset has a
``quantity`` attribute. With neither parent typed, the two siblings
represent :math:`4-T` physical copies. They can represent fewer than
four physical copies and still reveal every ancestral allele.

``--impute`` averages over the joint states for the unobserved parent or the mean of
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

.. _ibd_typed_parents:

When both parents are genotyped
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Consider the last family in the example. The father's homologs are A
and B, and the mother's are C and D. The first child inherited A and C,
and the second inherited B and D. On the middle interval A and D share
an ancestor. The parents therefore have one match out of four, giving
a diploid relationship of 1/2. Neither parent transmitted the same
physical homolog twice.

Run the example at the top of the page, then work in the directory
it created. The last command in the example is equivalent to::

   ibd.py --vcf quad.vcf --pedigree ped.txt --phased-ibd \
       --ibd-reference panel@.ibd.reference.tsv.gz --no-quality-filter \
       --p_error 0.001 --hbd --family-posteriors --out quad@

The full model uses the parents and children in one likelihood.
``--family-posteriors`` writes selected probabilities from this calculation
and implies ``--posterior``. It is also available with ``family.py --ibd``.
Use ``--hbd`` for this export. Automatic selection can skip the full
calculation even in a family with both parents genotyped.

In Python, read the marker nearest 27.5 Mb::

   import h5py
   import numpy as np

   with h5py.File("quad22.ibd.posterior.hdf5") as h:
       g = h["hbd/typed"]
       j = np.argmin(abs(h["positions"][:] - 27_500_000))
       print(g["ids"][0].astype(str))
       print(g["parents"][0, j].round(3))
       print(g["matches"][0, j].round(3))
       print(g["phase"][0, j, :2, :].round(3))

The second match probability is close to one. The first child received
the first homolog of each parent. The second received the second homolog
of each. In both children the first input haplotype is paternal.

.. list-table:: Entries in ``hbd/typed``
   :header-rows: 1
   :widths: 22 78

   * - Dataset
     - Interpretation
   * - ``ids``
     - Up to four sibling IDs followed by father and mother. Each row
       indexes one fit with at least one genotyped parent. Locate the row
       here, independently of the sibling ``pairs`` and imputation rows.
   * - ``parents``
     - For each fit and marker, the HBD probabilities of the father and
       mother, their diploid relatedness and the probability of any
       match between them. The last two require both parents.
   * - ``matches``
     - With phased data, the probabilities that paternal and maternal
       input haplotypes 00, 01, 10 and 11 match by descent. Relatedness is
       half their sum. More than one match is possible.
   * - ``phase``
     - With phased data, three probabilities per fit, marker and sibling
       in ``ids`` order. They give the probability that the child's first
       input haplotype is paternal, that the father transmitted his first
       input haplotype, and that the mother transmitted her first input
       haplotype.

The marker axis follows ``positions``. Haplotype indices start at zero
and refer to the **input order at each marker**. A change in a label
can reflect a phase switch. A homozygous marker by itself cannot
distinguish input order. A missing parent has a blank ID and unavailable
quantities are NaN. With one typed parent the child's origin probability
and the typed parent's copy probability are still available. Larger or
incomplete sibships give one row per pairwise fit. Repeated appearances
of a parent or child are dependent.

These probabilities are useful for checking the fit. Check their
calibration on informative sites before choosing a threshold. For
GRDR keep the original chromosome-wide origin and segment files. The
joint export covers retained sibling markers and does not reorient
the haplotypes used by hap-IBD. The separate ``hbd/parental`` array is
for genotype imputation.

Using PCs for parental imputation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A panel may give accurate chromosome sharing while predicting an
unobserved parental allele poorly. For example, if both siblings
inherited the same allele from an ungenotyped parent, that parent's
other homolog may carry an allele that is common in one population
and rare in another. Its frequency affects the imputed dosage even when
the inheritance state is known exactly.

For phased family data with adequate numbers at each ancestry, use
the imputation frequency regression. For example, with ten PCs::

   family.py --ibd --impute --phased-ibd --hbd \
       --vcf children.vcf --pedigree ped.txt \
       --ibd-reference panel@.ibd.reference.tsv.gz \
       --pcs cohort.pcs --pc_num 10 --out adjusted_@

The whitespace-delimited PC file has a header and columns ``FID IID PC1
PC2 ...``. Supply scores for all genotyped relatives. Choose the number
of PCs for your cohort. The program fits a regression of the frequency at
each marker on these scores. It uses the sibling mean prediction or, with
one parent observed, twice this mean minus the observed parent's prediction,
clipped to the unit interval. The reference still controls the allele
frequencies and LD weights in the IBD model. PCs supplied here affect
parental imputation. They have no effect on the phenotype adjustments
in GRDR, which uses observed transmissions.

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

In the All of Us workflow, ``call_chromosome.sh`` and
``run_workbench.sh`` use ``SIBLING_HBD=auto``. Set it to ``1`` for the
full model throughout or ``0`` for the earlier combination of hard
sibling states and hap-IBD. Only the automatic and full modes integrate
the native posteriors over the final mask. Use ``IBD_REFERENCE`` to supply
the AF and LD reference. For two custom curves set ``PATERNAL_MAP`` and
``MATERNAL_MAP`` together. External duoHMM and hap-IBD still use the
common map. Changing the caller requires new sibling summaries, a new
design and a new GRM if the analysis uses one.

.. _rerun_sibling_hbd:

Repeat only the sibling analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If you kept the original workbench shards, you can test the alternative
without repeating phasing or segment detection. From the repository root
point ``old`` to the completed run. It must contain ``families.tsv``,
``genotyped.tsv``, ``shards/`` and ``joined/``. Restore any original
AF and LD reference first. Sibling inference uses the new bundled
crossover curves by default. Supply ``--sex-averaged`` to retain the
common transitions of older runs. The script checks the common map,
mask, roster and LD scores and records the chosen crossover curves.
The example switches an ordinary run to automatic selection. Omit
``--auto-hbd`` to fit the full model throughout. Use a new directory::

   old=results/phased
   new=results/auto_hbd
   python examples/rdr_aou/recall_sibling_hbd.py --run "$old" --auto-hbd --out "$new"
   snipar-rdr design --genotyped "$old/genotyped.tsv" \
       --pedigree "$old/families.tsv" --mask "$old/joined/mask.tsv" \
       --segments "$old/joined/segments.tsv.gz" --hbd "$old/joined/hbd.tsv.gz" \
       --origins "$old/joined/origins.tsv" \
       --sibling-states "$new/sibling_states.tsv.gz" --out "$new/design.sqlite"

For a one-chromosome pilot, add ``--allow-subset`` to the Python command.
Use the same phenotypes, covariates and options with the new design in
``snipar-rdr joint12``. If you supply a separate relationship matrix, rebuild
it with ``--sibling-design "$new/design.sqlite"``. A matrix built with the
ordinary sibling states cannot be reused.

The script needs each saved filtered release VCF, native pedigree, map,
marker and LD file, and quality checks. It checks the masks, sample order,
sibling pairs, marker support and LD values. New runs also record SHA-256
digests for the external calibration panel and crossover maps.
By default a change of calibration stops the rerun. If an older run lacks
reference digests, check the panel against your original records.
Keep the original filtered VCFs unchanged.
The script checks their sample order. It does not verify every genotype. Temporary
family posteriors are removed after integration. Keep the new summaries
inside the same secure environment.
If you retained only the final design or the hard-state intervals,
recompute sibling inference from the phased genotypes.

Comparing references on the same SNPs
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To test the effect of a different panel on a completed automatic run,
keep the caller and crossover maps unchanged. Supply the alternative
frequencies and LD weights explicitly::

   python examples/rdr_aou/recall_sibling_hbd.py --run "$old" --auto-hbd \
       --replace-reference 'calibration/alt_chr@.ibd.reference.tsv.gz' \
       --out results/alternative_reference --threads 1

This overrides ``IBD_REFERENCE`` for this invocation only. The script checks
the identity and order of all retained SNPs, the map, support and mask.
It records the previous reference checksum where available and the new
checksum in ``sibling_qc.json``. Continue from ``snipar-rdr design`` as
above. Only the sibling measurements change. The cached origins for
between-family sharing and the hap-IBD calls are reused.

If the reference MAF filters select different markers, construct both
references on the intersection, recalculate LD on that set, and start a
new baseline run on it. Subsetting an old LD score file leaves contributions
from markers outside the intersection. This comparison does not change
parental imputations from ``family.py``. Refit those separately if needed.

On the synthetic workbench example we replaced the reference frequencies
and LD scores on the same 6,000 chromosome 22 markers. After rebuilding the
design and the matrix, all 60 sibling summaries changed. The 84
between-family design rows and 7,080 nonsibling entries of the relatedness
matrix were identical. If using a relatedness matrix made with
``reml-grm --sibling-design``, rebuild it from the new design so its
sibling and diagonal entries agree with the current calls.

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
This first test combined ordinary sibling states with 2 cM hap-IBD
tracts called on the children under both masks. The target was the
chromosome average of :math:`D` from the simulated pedigree. The
workbench comparison below also uses the typed parents during phase
correction and hap-IBD calling.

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

Checking the automatic screen in the cohort workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

We ran the cohort scripts on 1,728 simulated sibling pairs. Half had
parents who were cousins. We used the first four batches to compare
screens and the last four to assess the selected rule. We statistically
rephased the transmitted genotypes before calling IBD. In the 432
held-out pairs born to cousins, the error in :math:`D` was as follows.
Each value is the root mean squared error of chromosome averages.

.. list-table:: Detecting sharing inherited through different parents
   :class: estimator-options
   :header-rows: 1
   :widths: 48 24 28

   * - Screen
     - Pairs given full fit
     - RMSE (simulation SE)
   * - Homozygosity alone
     - 201 of 432
     - 0.01936 (0.00335)
   * - Homozygosity or extra matches
     - 223 of 432
     - 0.00758 (0.00086)
   * - Always fit the general model
     - 432 of 432
     - 0.00740 (0.00090)

In all 864 held-out pairs the automatic procedure used the full model
for 243 pairs. Across all eight rephased batches the relative change in
GRDR information compared with always fitting the full model was +0.077%
(95% simulation interval −0.015 to +0.168%). We measured information as
the squared response of the mean estimate to a change in simulated
heritability, divided by its sampling variance. The phenotype simulation
used 432 offspring per fit and heritability 0.40. This is an estimate for
the chromosome 22 experiment. The proportion of pairs needing the full
model depends on the cohort and the marker grid.

These results support automatic selection for the cohort workflow.
Use the full model directly for a known inbred pedigree. With one parent
masked, the general model reduced mean squared dosage error by 8.0%
(95% interval 4.8 to 11.2%) among pairs born to cousins and by 0.07%
(−0.35 to +0.49%) in other families. The two procedures also differed
in how they predicted unseen alleles.

.. _ibd_reference_transfer:

Which errors matter when the reference comes from another population?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For sibling GRDR, compare chromosome averages of
:math:`D = R - (F_1+F_2)/2` with known inheritance where possible.
Check the mean error and the regression slope of truth on the estimate
as well as their correlation. For imputation, mask a parent and compare
the predicted allele dosage to the observed genotype. An untransmitted
allele can remain unknown even when inheritance has been inferred exactly.

We used public 1000 Genomes chromosome 22 haplotypes to simulate 840 sibling
pairs with parents drawn from five African populations (AFR). The same
8,357 SNPs passed filtering in both panels. Separate sets of 255 people
from the African or European (EUR) populations supplied allele frequencies
and LD weights. All comparisons used the same transmissions, calls of
the genotypes, mask and analysis map. Intervals reflect eight independent
draws of families and meioses from fixed pools of haplotypes.

**Phased calls.** With automatic selection, the correlation with true
:math:`D` was 0.998868 with AFR and 0.998875 with EUR. The relative change
in squared correlation was +0.0015% (95% interval −0.0012 to +0.0043%).
The effects on mean error partly cancelled. Replacing only allele
frequencies increased mean error by 0.00195. Replacing only LD weights
reduced it by 0.00155. Replacing both increased it by 0.00038. The
corresponding increase in the reverse experiment, using AFR for European
pairs, was 0.01052. Reference mismatches can have different consequences
in different populations.

**Unphased calls.** The general model was more sensitive to the
frequencies. Correlation fell from 0.99885 to 0.99670 with EUR, a
0.43% loss in squared correlation (95% interval 0.32 to 0.53%).
RMSE rose from 0.0121 to 0.0230. The slope of true on estimated
sharing increased from 1.0026 to 1.0245. In a sibling-difference
regression on a known phenotype scale, that slope multiplies the
genetic coefficient. The calculation concerns a single chromosome
and one component of GRDR. A pooled panel of 514 people from both
groups gave correlation 0.99890 and slope 1.0024.

**Predicting an unseen allele.** We masked the two parents in 280 of
the AFR families and one parent in another 280. All fits used the full
phased model. Using EUR for both segment inference and unseen alleles
increased mean squared dosage error by 47.6% (45.4 to 49.9%) for the
mean genotype of two missing parents and by 30.9% (30.0 to 31.7%) for
one missing parent. Using AFR frequencies for unseen copies while
leaving the EUR segment calculation unchanged reduced these increases
to 0.35% (0.11 to 0.60%) and 0.02% (−0.21 to 0.25%).

For a mixed cohort use a representative panel. If predicting parental
genotypes, consider ancestry adjustment separately. Using a pooled
panel with ``family.py --pcs`` and a known parental ancestry coordinate
gave excess errors of 0.87% and 0.28% in the same comparisons. This was
an idealized covariate. Estimated PCs may perform differently. GRDR with
observed segregation does not require predicting the unseen alleles.
