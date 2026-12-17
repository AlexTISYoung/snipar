.. _rdr_snp:

Direct genetic variance from SNPs and segment IBD
=================================================

How much direct additive variance does a common array capture, and how precisely
can we estimate total direct variance after accounting for the array? The
first analysis uses observed transmission at typed SNPs. The second fits the
same SNP kernels jointly with genome-wide segment IBD. You can use one array
kernel or several disjoint bins of sequenced SNPs. Both analyses use siblings,
duos and trios, and both report the joint sampling distribution of the estimates.

For automatic liability conversion and the joint sampling covariance of
binary-trait estimates, see :doc:`rdr_binary`. Supply
``--population-prevalence`` to ``snp-fit`` for an external case fraction.

For genetic correlations across several traits on the same marker panel, see
:doc:`rdr_correlations`. That command forms all three coefficients with
one fixed equation and accounts for their sampling covariance.

.. figure:: figures/grdr_snp_ibd_decomposition.svg
   :alt: Joint array or WGS marker and residual IBD variance decomposition architecture
   :width: 100%

   **Joint marker and residual IBD decomposition.** Typed array or MAF×LD-binned WGS scores combine with the phenotype-specific ``joint12-native`` IBD operator through the cross-kernel response matrix :math:`D_{jk} = \operatorname{tr}(\tilde{A}_j K_k)`, using either exact tiled slabs (``snp-fit``) or randomized products from genotypes or stored matrices (``snp-rhe``).

Follow the :doc:`worked array and IBD example <rdr_joint_tutorial>` to
run both estimators and check the sampling error of their sum and difference.

Prepare the SNP kernels
-----------------------

Use the :ref:`same family files as GWAS <rdr_native_files>` with directly
measured, biallelic autosomal hard calls. For example::

   snipar-rdr snp-grm --bed data/chip --pedigree pedigree.txt \
       --min_maf 0.05 --min-call-rate 0.99 --out chip.matrices

The SNP builders also accept ``--king relationships.kin0 --agesex agesex.txt``
in place of ``--pedigree``. Use the same family source in both analyses.
``--bfile`` and ``--min-maf`` remain aliases. For per-chromosome inputs
use ``@`` in the BED, VCF or BGEN prefix and optionally ``--chr_range 1-22``.
BED files must use the same sample order. A native pedigree can include
a named ``block_id`` after ``FID IID FATHER_ID MOTHER_ID`` to retain an
explicit assignment. Otherwise GRDR derives blocks from the pedigree.

A PLINK prefix refers to a BED, BIM and FAM. The alternative ``--vcf`` takes one
or more plain, gzip or BGZF VCF files with diploid GT and the same sample IDs.
The :doc:`shared reader <file_formats>` handles single dots, partial calls,
extra FORMAT fields and changes in sample order between chromosomes.
Use the original file with ``GT:DP`` or ``GT:AD:DP:GQ:PL:PS``.
Direct streaming reads the GT calls without filtering by depth or GQ.
The automatic origin workflow below also checks phase consistency. Align
all inputs to the same reference build. For a panel restricted to the IBD callable map,
pass ``--mask callable.tsv`` and use the same map as the IBD analysis.
The mask has tab-separated
``chrom start_cm end_cm`` columns. It applies the same half-open intervals to
both SNP kernels. Allele frequencies and call rates use
all genotype columns. VCF input retains sites marked PASS or dot. The optional ``--genotyped`` roster
controls which genotyped individuals serve as family members. The result is a
reusable directory with offspring IDs, family and block labels, family-pair
exclusions and the K and Q matrices for each SNP bin. Check marker counts and
the number of one-parent family-loci with supported transmission in
``manifest.json``.

.. _rdr_phased_bgen:

Phased BGEN input
~~~~~~~~~~~~~~~~~

Both ``snp-grm`` and ``snp-rhe`` accept phased BGEN directly. Use
filenames or prefixes in chromosome order. For example, to prepare
matrices for two chromosomes from directly typed SNPs::

   snipar-rdr snp-grm --bgen panel/chr1.bgen panel/chr2.bgen \
       --pedigree pedigree.txt --out panel.matrices

The pattern ``--bgen 'panel/chr@.bgen'`` selects the matching autosomes
1–22 in numeric order. Check the files printed by the command. Use all
intended chromosomes for a genome-wide estimate. Keep sample IDs embedded
in the file or supply the usual matching ``.sample`` file. Sample order
may differ across files. All files must contain the same people.

The reader retains biallelic autosomal SNPs, codes the first listed
allele as 0 and the second as 1, and preserves haplotype order. Both
haplotype calls must have probability greater than 0.99 or the genotype
is missing. This is a per-person call rule. Apply variant-level QC,
including any INFO threshold, before the analysis. This option takes
phased calls and rejects unphased records. Use ``--bfile`` for unphased
PLINK hard calls or ``--vcf`` for diploid VCF genotypes.

A phased BGEN identifies two ordered copies. Neither copy has to be
paternal throughout a chromosome. For one genotyped parent, ``snp-grm``
and ``snp-rhe`` run the same duoHMM as observed robust GWAS. They infer the
child copy from flanking markers, leaving the focal marker out, require
posterior probability at least 0.99 and check that the transmitted allele
is compatible with the observed parent. Each genotyped sibling is included.
Where any required call is unresolved, the ordinary sibling contrast
remains available. A lone duo contributes no deviation at that marker.

Use one source per chromosome, including the flanking markers. As in
robust GWAS, the default is SNIPar's sex-averaged deCODE map for GRCh38
autosomes. Supply ``--map`` for other builds. Both the headered
``pposition gposition`` format and four-column PLINK maps are supported.
The :ref:`same map <common_genetic_map>` supplies duoHMM distances and the
cM coordinates used for masks and supplied parental-origin intervals.

For VCF, the shared SNIPar converter checks phase consistency. An unphased
file or incompatible phase sets leave only genotype contrasts. Check
``parental_origin``, ``supported_duo_family_loci`` and ``possible_duo_family_loci``
in ``manifest.json``. Allow temporary space on local scratch for the
packed transmissions and, for VCF, genotype conversion. Use ``--threads``
for the HMM. With a :ref:`temporary LD cache <rdr_ld_cache>`, fitted
sampling SEs reuse the transmissions. Otherwise a second genotype scan
for the SEs repeats inference.

An explicit ``--origins`` file overrides inference, including at gaps.
If family phasing changed the copy order, pass the corrected scaffold
through ``--phase-bgen`` or ``--phase-vcf`` with the direct calls. A phased
scaffold also works with automatic inference. Use ``--no-auto-origins``
without a scaffold to reproduce the earlier fit without origin calls.
Segment ``design`` reads tracts and still needs separate origin evidence
for a typed-parent contribution. See :ref:`rdr_ibd_inputs`.

Parental origin and missing data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At a SNP, let :math:`g_i` count copies of the coded allele in child :math:`i`.
With two typed parents, its observed deviation :math:`z_i` is its count minus
the midparent count. With full siblings and neither parent typed, subtract the
mean of the genotyped siblings, including the focal child. When one parent is
typed and its transmitted allele :math:`t_i` can be oriented, use

.. math::

   z_i=g_i-\bar g_{\rm sib}+\bar t_{\rm sib}-g_{\rm parent}/2.

Thus a singleton duo contributes only where the child's typed-parent copy can
be oriented. In a larger one-parent sibship the diploid sibling contrast also
contributes wherever parental origin is unavailable. For phased BGEN or VCF
with known haplotype origins, pass intervals identifying the child's
copy from the typed parent. If the phase comes from a separate scaffold,
supply both sources::

   snipar-rdr snp-grm --bfile data/chip --pedigree pedigree.tsv \
       --phase-vcf phase/chr1.vcf.gz phase/chr2.vcf.gz \
       --origins typed_parent_origin.tsv --map autosomes.map \
       --out chip.oriented

For a separate phased BGEN scaffold, replace ``--phase-vcf`` and the VCF
names with ``--phase-bgen phase/chr1.bgen phase/chr2.bgen``.
List all chromosomes to orient. The origin TSV has ``child_id parent_id chrom
start_cm end_cm hap`` or ``start_bp end_bp`` in place of the two cM coordinates.
Intervals are half-open, and ``hap`` is 0 or 1 in the child's phased genotype.
For cM intervals, use the map on which the intervals were defined.
For a separate scaffold, sort each panel in genomic
order. The software aligns alleles, compares overlapping direct calls against
the phased scaffold, and uses only explicitly phased offspring copies on supported family intervals at concordant sites.
The direct calls determine the SNP relationship throughout.

Within a bin of :math:`M` retained markers with allele frequencies :math:`p_m`,
define :math:`X_{im}=(g_{im}-2p_m)/\sqrt{2p_m(1-p_m)}` and
:math:`Z_{im}=z_{im}/\sqrt{2p_m(1-p_m)}`. The saved matrices are
:math:`K=XX^\top/M` and :math:`Q=ZZ^\top/M`. A missing child call contributes zero
to centered :math:`X`. A missing required sibling or trio genotype sets the
corresponding family's segregation contribution to zero at the marker. The
SNP and segment-IBD matrices use observed family information throughout.

Fitting the same trait with and without segment IBD
---------------------------------------------------

For a pooled analysis across family backgrounds, use ``--between-only`` in
``snp-rhe``, ``snp-fit`` and ``snp-rg`` unless the model for within-family SNP distances
has been checked. This retains sibling contrasts in comparisons between
families. The expected squared SNP distance within a sibship can vary with
parental heterozygosity. If residual variances or covariances also differ
across these backgrounds, the unadjusted distance can have a nonzero
slope even with zero genetic effects. A separate ``joint12`` total estimate
continues to use within-sibship variation in IBD.

For a quick one-trait analysis without storing genotypic matrices, see
:doc:`rdr_randomized`. For multiple traits, construct a panel once with
``snp-grm`` as above and reuse it. Use one row per participant in the :ref:`phenotype file <rdr_native_files>`. An intercept is included.

An array without segment IBD::

   snipar-rdr snp-fit --matrices chip.oriented --common-bins common \
       --phenotypes traits.tsv --pheno height --covariates age sex \
       --between-only --out results/height.snp

For a joint analysis and a matched SNP-only fit on the same people, reuse
the mask, parent assignments, pedigree blocks and IBD design. Build the
diploid matrix as described in the :ref:`IBD workflow <rdr_joint12>`::

   snipar-rdr snp-fit --matrices chip.oriented --common-bins common \
       --phenotypes traits.tsv --pheno height --covariates age sex \
       --design design.sqlite --grm diploid.npz --also-snp-only \
       --ibd-anchor joint12-native --fitted-score-weights --out results/height.joint

The joint covariance model assigns one coefficient to each SNP bin and one to
residual segment IBD. It also fits individual and shared-sibship residual
variance, retaining a single residual direction if all measured children are
singletons. Each genetic kernel is scaled by
:math:`s_K=\operatorname{tr}(K)/n-\mathbf{1}^\top K\mathbf{1}/n^2`.
This is the mean diagonal after centering on the retained offspring. The
phenotype variance :math:`V_P` is the mean squared covariate-adjusted phenotype
on that roster.

The between-family SNP equation relates phenotype products to signed
segregation sharing, after excluding overlapping families and direct
ancestor–descendant comparisons. Fair, conditionally independent transmissions
in the two families center the score against nuisance terms depending on at
most one family's transmissions. The within-family SNP equation relates
squared sibling phenotype differences to their realized SNP distance. Mean
SNP distance can depend on parental heterozygosity. If the variance of
within-family phenotype differences varies with that heterozygosity, repeat
the fit with ``--between-only``. This sensitivity fit keeps the IBD sibling
evidence when IBD is supplied.

Choosing the IBD equation
~~~~~~~~~~~~~~~~~~~~~~~~~~

For a single trait, the default joint fit uses ``--ibd-anchor joint12-native``. This
retains the phenotype's pooled GRDR combination, including the
:ref:`converged nine <rdr_converged_nine>` for eligible mixed samples.
To match an independent IBD run, use the same measured roster, phenotype
and covariates and specify ``--contrast-solver exact`` in ``joint12``. The software
checks that the resulting quadratic form divided by the residual phenotype
variance reproduces the separate GRDR estimate. It then calculates the
response of this equation to **each** fitted marker, IBD and nuisance
kernel. Treating the GRDR estimate as unexplained variance and adding it
to SNP heritability would count much of the same signal twice.

Earlier versions used the same pilot equation for every phenotype.
Specify ``--ibd-anchor joint12`` for that weighting method. It uses
an additive fraction of 0.4, sibling correlation of 0.2 and a fixed
derivative for the sibling contrast. The accompanying IBD-only
comparison uses the earlier one-step pool with phenotype-specific
weights and an iterated sibling contrast. To reproduce that comparison,
run ``joint12 --one-step --contrast-solver exact`` on the same roster.
The IBD-only results under the two anchor choices can therefore differ.

Both choices reserve the regression restricted to distinct complete
families for the :doc:`sharing test <rdr_sharing>`. Single-child duos
and trios use the reduced score set.

In an earlier 12-component analysis of 1,024 matched simulated outcomes on one mixed family design with equal
fractions of 0.4 on common markers and residual IBD, carrying the pooled
GRDR equation into the fit reduced the standard deviation of the total
from 0.179 to 0.165. Keeping all 12 IBD equations separate gave 0.164.
The comparison used fitted covariance weights and the same pilot for the
ratio. The IBD-only standard deviation was 0.165. The joint analysis
estimates the allocation to measured markers. Its gain over IBD GRDR for
the total can be very small.

The choice of an IBD equation is separate from weighting the **joint**
equations. The joint fit uses a working sibling correlation of 0.2.
``--fitted-score-weights`` also reports estimates using the fitted genomic
covariance when there are more independent equations than parameters.
If the model is exactly identified, reweighting cannot change the point
estimate. SEs treat the fitted equations as fixed for linearization.
If different families have different effects, the choice of weights
can change which projection is estimated.

Reading the output
~~~~~~~~~~~~~~~~~~

Read the files beginning with the prefix passed to ``--out``. For example,
``results/height.joint.fitted_components.tsv`` gives signed fractions of
the residual phenotype variance, their standard errors under a fitted
covariance and approximate normal 95% intervals.

.. list-table:: Estimates in a joint fit
   :widths: 27 73
   :header-rows: 1

   * - Row
     - Interpretation
   * - ``common_snp``
     - Sum over the bins named by ``--common-bins``, conditional on IBD
       and the other bins. For a single common array this is its coefficient.
   * - ``rare_snp``
     - Sum over the bins named by ``--rare-bins``. The allele-frequency
       boundary is defined by the supplied partition.
   * - ``snp_sum``
     - Sum over all fitted variant kernels, including any ungrouped bins.
   * - ``residual_ibd``
     - Additional variance assigned to segment IBD. It may include
       poorly tagged alleles at many frequencies, incomplete LD modeling
       and differences in effects across families.
   * - ``total``
     - Sum of the SNP and residual IBD coefficients. Interpreting this as
       total direct heritability requires the remaining direct covariance
       to have the assumed relationship to segment IBD.
   * - ``snp_only``
     - Sum after dropping the residual IBD kernel and its score with
       ``--also-snp-only``. For a single array compare it with ``common_snp``.
   * - ``conditional_minus_snp_only``
     - Paired change in the SNP sum on adding the IBD term. Its standard
       error includes the covariance of the two estimates.

The fitted tables report the requested sums. When these disjoint groups
span all SNP bins, the program also reports identifiable differences and
residual IBD in a joint fit. Algebraically identical sums can have
a single row. The original ``.estimates.tsv`` includes each individual
``snp:<bin>``, ``snp_sum`` and the native ``ibd_grdr`` comparison.

* For the sampling correlation of common SNP and total heritability, read
  row ``common_snp``, column ``total`` of ``.fitted_correlation.tsv``. The
  corresponding covariance is in ``.fitted_covariance.tsv``. To estimate
  uncertainty in a difference, add the two variances and subtract twice
  this covariance before taking the square root.
* The standard ``.covariance.tsv`` and ``.correlation.tsv`` use the
  sibling working model unless explicitly requesting pedigree deletions.
  The fitted genomic covariance can change component SEs substantially.
  The working tables remain available for checking.
* The IBD GRDR comparison is per unit of raw diploid IBD.
  ``ibd_grdr_unit_scale`` multiplies it by the mean centered diagonal of
  IBD on the retained roster. ``total_minus_ibd_grdr_unit_scale`` is a
  point comparison. Use the separate ``joint12`` working SE for IBD GRDR.
  One-fit output leaves paired uncertainty involving its adaptive weights
  blank. A missing SE is not a zero SE.
* ``.qc.json`` records the complete-case count, response and conditioning
  diagnostics, marker scales and fitted variance coefficients. Components
  can have large SEs even when their sum is well estimated. Inspect the
  smallest response singular values, combine weak bins on genetic grounds
  and rerun if the design cannot distinguish the requested kernels.

.. _rdr_wgs_bins:

Frequency and LD bins for WGS
-----------------------------

For an all-ancestry family sample, use ``--study-ld`` to define a single
panel before selecting on any phenotype. Retain genotyped relatives without
phenotypes. Supply only the intended study samples in the genotype files.
SNIPar counts **all called alleles in those files** for MAF, including parents
and siblings. ``--genotyped`` controls family availability and does not subset
the columns for MAF. Reuse the saved matrices across traits.

For example, ``autosomes.vcf.gz`` contains called GTs phased in the same
copy order as the parental origin intervals. Supply all chromosome files
in order after ``--vcf`` if the panel is split. The following creates eight
groups with breaks at 0.1%, 1% and 10% and divides the rare and common
sums at 1%::

   snipar-rdr snp-grm --vcf autosomes.vcf.gz --pedigree pedigree.tsv \
       --genotyped genotyped.tsv --origins origins.tsv --map autosomes.map \
       --mask mask.tsv --study-ld --maf-breaks .001 .01 .10 \
       --min-maf .0001 --min-call-rate .99 --transmission-qc --out wgs.matrices

   snipar-rdr snp-fit --matrices wgs.matrices --phenotypes traits.tsv \
       --pheno height --covariates age sex pc1 pc2 \
       --design design.sqlite --grm diploid.npz --also-snp-only \
       --rare-bins maf1_ld_low maf1_ld_high maf2_ld_low maf2_ld_high \
       --common-bins maf3_ld_low maf3_ld_high maf4_ld_low maf4_ld_high \
       --between-only --out results/height.wgs

The pooled slope is conditional on the allele coding, cohort and phenotype
scale. A rare-bin coefficient estimates covariance tagged by that bin,
conditional on other kernels. If causal variants have been left out, it can
be positive even if no variant in that bin has a direct effect. The fitted
covariance addresses sampling uncertainty under a model. It cannot correct
a change of estimand caused by heterogeneous effects or tagging.

Estimating LD in a subsample
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Only the split into low and high LD uses the subsample. The full pedigree
contributes to both genotype and transmission matrices, and phenotype
selection takes place at fit time. With ``--study-ld``, SNIPar shuffles
eligible offspring and takes the first child in each distinct pedigree
block up to ``--ld-sample-size 20000`` by default. Put connected families in the same
``block_id``. Use a common roster and ``--ld-seed 87131`` across analyses.
Increasing the cap at the same seed keeps the original panel. If there are
fewer than 20,000 blocks, each available block contributes one child.
For an allele at frequency 0.01%, 20,000 independent diploid samples have
about a 1.8% chance of missing every copy. The expected count is still
only four. Check the observed support in each frequency band.

In one additional scan, the packed hard-call routines in ``snipar.ld``
compute each pair once. The score starts at one and adds
:math:`r^2-(1-r^2)/(n-2)` for other polymorphic SNPs within 500 kb on either
side. The correlation and :math:`n` use jointly called genotypes. Pairs
with fewer than three observations or zero variance contribute zero.
Specify ``--ld-radius BP`` to change the physical radius. Dosage LD uses
no phase information. It uses at most eight threads by default, subject to the
available CPU and Numba limits. Set ``--threads`` for a different limit.

The MAF boundaries apply to the full input. A site on a boundary enters
the higher frequency band. Divide each band at the median supported LD
score across the supplied chromosomes. Retain negative contributions.
Ties and markers without LD scores enter LD-low. A constant SNP in the
panel can still segregate in other families.

* Inspect ``study_ld`` in ``manifest.json`` for sample size, seed, median
  score, number without a score and number with fewer than five minor
  alleles per band. A warning above 5% unsupported is a diagnostic.
  Consider increasing the LD sample if the rarest band has many such SNPs.
* The file ``study_ld.tsv.gz`` records
  ``variant_id maf ld_score ld_mac bin``. MAF is for the full study, and
  ``ld_mac`` is the panel minor allele count. Undefined scores are ``NA``
  and are excluded from medians and neighbours' sums. Keep this file in
  the cohort environment. Use ``--bins study_ld.tsv.gz`` to reuse labels on
  exactly the same input panel, or reuse the saved matrices across traits.
* The LD panel is a computational approximation for grouping SNPs. In
  a mixed population dosage LD also reflects ancestry differences. These
  scores are not calibrated for summary-statistic LD score regression.

.. _rdr_ld_cache:

Reading WGS genotypes once
~~~~~~~~~~~~~~~~~~~~~~~~~~

For ``--vcf`` with ``--study-ld`` or ``--family-ld``, both ``snp-grm`` and
``snp-rhe`` cache passing sites while computing LD. The median score in each
frequency band depends on the full set of sites. Once these medians are
known, SNIPar reads the cache to construct the matrices or randomized
products. A randomized fit with fitted SEs reads the cache a second time.

The cache stores hard calls for **all genotype columns** and the transmitted
allele from the observed parent for each one-parent child when available.
Missing calls and unsupported transmissions have their own codes. The same
phase, scaffold matching and origin rules apply before caching. Automatic
duoHMM inference can use flanking markers that fail the final site filters.
Calls are packed four per byte and compressed in blocks. Only the resulting
matrices and analysis outputs are retained. Reuse the matrix directory for
later traits.

* By default the temporary file is beside ``--out``. Use
  ``--ld-cache-dir DIR`` for an existing private directory on approved local
  scratch. It contains individual-level data. The job closes and discards
  the cache on exit. It cannot be used to resume an interrupted fit.
* The software checks free space while writing and before fitting. On the
  output volume it allows for both float32 matrices per possible bin, plus
  1 GiB of headroom. Allow extra space for the marker index, VCF conversion
  and other jobs. With insufficient space it warns, discards the temporary
  calls and reopens the source. Force that route with ``--no-ld-cache``.
* Check ``study_ld.cache`` or ``family_ld.cache`` in ``manifest.json``.
  When ``used`` is true, ``bytes`` gives the size on disk and ``replays``
  counts reads from scratch. Estimate the full cache from pilot bytes per
  retained marker and the expected genome-wide retained count. Compression
  depends on allele frequencies, missing calls and transmission support.
* BED, BGEN and fixed-bin analyses keep their usual input paths. In Python,
  pass ``ld_cache_dir`` to ``build_snp_grms`` to cache a fully resolved
  marker stream. Supply a repeatable stream or ``reopen`` to allow fallback.

Optional transmission LD
~~~~~~~~~~~~~~~~~~~~~~~~

Use ``--family-ld`` to rank SNPs by LD between observable transmissions
across the full roster. This option uses the same frequency and QC rules.

Two nearby variants often travel together when a parent transmits one
chromosome to a child. For two siblings with neither parent typed, their
genotype difference reveals one such comparison. Both children belong to the
same pedigree and their deviations are negatives of one another. Squaring a
noisy correlation or treating the two deviations as independent overstates LD.

Let :math:`Z_{ij}` be the observed deviation used for the segregation
matrix of marker :math:`j` in child :math:`i`. Sum products within each
pedigree block :math:`f`, then multiply contributions from distinct blocks.

.. math::

   c_{f,jk}=\sum_{i\in f} Z_{ij}Z_{ik},\quad
   U_{jk}=\sum_{f\ne g} c_{f,jk}c_{g,jk},\quad
   \ell_j=\sum_{k\in W_j}\frac{U_{jk}}{\sqrt{U_{jj}U_{kk}}}.

Set ``block_id`` to keep each connected pedigree together. The window
:math:`W_j` includes the focal marker and supported variants within 500 kb
on either side on the same chromosome. ``--family-ld-radius BP`` changes
this distance. Scores from ``family_ld.py`` for FGWAS summary statistics
have different scaling and use different windows. No separate score file
or LD panel is needed here.

* Supply position-sorted variants, keeping each chromosome together.
  The extra scan applies the same callable mask, call-rate and MAF filters
  and parental-origin rules as construction of the matrices. It keeps
  sparse transmissions for a moving window and indexes annotations on disk.
* The LD contribution of a supported SNP to its own score is one. Signed
  estimates for neighbouring SNPs can be negative. A site with nonzero
  deviations in fewer than two blocks has no score. It is excluded from
  other scores and from the median and placed in LD-low by convention.
  Inspect these counts before interpreting a rare group.
* The median is computed across all chromosomes supplied, separately in
  each MAF band. A marker on a MAF boundary enters the higher band.
  Ties at the median enter LD-low. A chromosome pilot has its own medians.
  Check that each requested bin is represented before fitting.
* Inspect ``manifest.json`` under ``family_ld.bands`` and the tab-separated
  ``family_ld.tsv.gz`` with ``variant_id maf ld_score informative_blocks bin``.
  Keep variant-level outputs within the approved environment. Reuse
  ``--bins family_ld.tsv.gz`` only with the same marker and sample inputs.

Cross-block products remove the contribution from estimating both factors
in the same pedigree. The normalization and the cutoffs are still estimated.
Frequency differences between ancestries, sample ascertainment and limited
numbers of transmitting families can affect which variants enter each group.
If fixed labels are available, ``--bins`` accepts ``variant_id bin``.
For replication of earlier analyses, ``--maf-ld`` accepts a nonnegative
external ``variant_id maf ld_score`` table. Both options are mutually
exclusive with ``--study-ld`` and ``--family-ld``. External weighting and the research
heterozygosity contrast still require independent frequencies.

Residual variance and marker distances
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Between-family transmission scores use the centering supplied by Mendelian
segregation. A separate within-family score relates the squared sibling
phenotype difference to the siblings' realized marker distance. Its
conditional mean can track parental heterozygosity. If residual variance
also varies along an ancestry gradient, including a covariate in the mean
model alone may leave this association intact.

* In the absence of validated family variance covariates use
  ``--between-only`` in a mixed-ancestry marker analysis. This removes the
  marker-distance equations. It retains sibling contrasts in the
  between-family marker scores and all available sibling IBD information.
* To include marker distances with adjustment, supply family-constant
  predictors in ``--covariates`` and repeat their names under
  ``--distance-covariates`` to residualize the distances or
  ``--variance-covariates`` to fit additional diagonal covariance kernels.
  A family predictor is fixed across the measured siblings. Leave out one
  reference category and ensure full rank. Use background measurements
  independent of the focal transmissions whenever available. An offspring
  PC can contain transmitted variation.
* Adjustment can only protect against the modeled variation. Keep the
  phenotype definition, scaling and comparison sample fixed when checking
  the effect of adding these equations.

Genotype checks and optional transmission references
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``--transmission-qc`` gives an aggregate ``transmission_qc.tsv``. In a
family with both parents called, temporarily ignore one parent. With the
other parent heterozygous the probability that the child is heterozygous
is one half, conditional on the transmitted allele of the ignored parent,
under fair segregation and complete observation. Inspect departures by
chromosome, call rate and bin, together with the bounds under missing
child calls. The two orientations use the same trios. Do not add their
counts as if they were independent. This is a diagnostic for errors,
selection and family labeling, not a test of a phenotype association.

Two optional constructions change the transmission reference.

* ``--copy-reference`` with ``--sibling-states`` and ``--mask`` uses
  distinct inherited copies where the pattern is recoverable in larger
  sibships. Supply ``--hbd`` to retain the usual mean over autozygous
  regions. With two full siblings the two rules coincide. A parental
  copy never observed in the siblings is not filled from population
  frequencies. Check the reconstruction against masked complete parents
  before using it.
* ``--duo-het-below p`` replaces the typed-parent correction at sites
  with external MAF below p by a child heterozygosity contrast. For a
  heterozygous typed parent the correction is the mean over children of
  the heterozygosity indicator minus one half, multiplied by
  :math:`1-2p_{\rm coded}`. This research option requires ``a1``,
  ``a2`` and ``a1_freq`` on the forward strand in an
  ``--allele-frequencies`` or ``--maf-ld`` file. The response is still
  calculated against the genotype kernel. Reference and genotype
  alleles must agree.

By default the cohort allele frequencies determine scaling, even with
external bins. With ``--reference-weights`` the independent reference
also supplies the denominator in the genotype and transmission features.
This changes the weighting of rare variants. Report the choice.

Sampling errors and weights
---------------------------

By default ``snp-fit`` and ``snp-rhe`` report fitted genomic sampling SEs for
the requested SNP sums and the joint total when IBD is included.
Use ``fitted_se`` in the fitted components table. The older options
``--fitted-component-se`` and ``--fitted-total`` remain valid. No pedigree
deletions are needed.

For a faster check, ``--working-se`` skips the fitted covariance calculation.
The point estimates are unchanged. Read ``se`` in the estimates table for
the working model :math:`W=0.8I+0.2FF^T`, where F gives each offspring's
sibship. This table remains available alongside the fitted results.

The default auxiliary model fits projected phenotype products to the
corresponding projected genetic and residual covariance kernels using
nonnegative least squares. ``--component-covariance scores`` retains the
earlier fit to whitened estimating equations. Both leave the reported
genetic coefficients unrestricted.

Let V denote the fitted covariance divided by the measured phenotype
variance. For score-to-parameter map L, projected score matrices
:math:`A_j`, residual projector P and estimated variance fraction h, the
influence matrix is :math:`B=\sum_j L_j A_j-hP/n`. The covariance of two
fractions is :math:`2\operatorname{tr}(B_1 V B_2 V)` under the Gaussian
model. The common denominator is part of both matrices. The trace is exact
through 128 measured offspring and up to 1,024 when the requested probe
count is at least the number of participants. Larger rosters use shared random sign
vectors. ``--component-se-probes`` defaults to 256 for ``snp-fit`` and 128 for
``snp-rhe``. The option
``--component-se-seed`` controls the seed. Compare ``trace_mcse`` with
``fitted_se``. Increasing the probe count reduces trace noise without
adding data.

With ``--fitted-score-weights``, snipar also reweights the equations using
the fitted genomic covariance. This needs the default phenotype
covariance fit and cannot be combined with ``--working-se``. It shifts each estimate along combinations of
scores whose response to every modeled kernel is zero. The fitted covariance
determines how much to subtract. If the equations are exactly identified
there is no such direction and the estimates are unchanged. Otherwise read

* ``.fitted_weights.tsv`` for the paired estimates, change, SE of the
  change and numerical checks. The SE conditions on estimated weights.
  Recheck a large half-probe difference with more vectors.
* ``.weighted_covariance.tsv`` and ``.weighted_correlation.tsv`` for the
  joint sampling distribution of the reweighted fractions.
* ``.paired_weights_covariance.tsv`` for the full covariance across the
  original and reweighted estimates, including the matched SNP-only fit.

This calculation changes the combination, not the list of eligible pairs.
The weighted estimates remain calibrated to the same fitted kernels. If the
true covariance falls outside this model, their projections can differ.

For a separate delete-group analysis, ``snp-fit --jackknife-groups J``
overrides the default when J is at least three. Omit both SE flags. This repeats the
fit J times, leaving out whole pedigree blocks, and uses a Student interval
with J minus one degrees of freedom. It can overestimate the sampling
variation of quadratic pair statistics. The marker list, calls and allele
frequencies stay fixed. ``.jackknife.tsv`` records one line per fit, just
the full roster in a one-fit run.

Memory and run time
-------------------

* ``snipar-rdr plan`` sizes the inputs before matrix construction.
  Two float32 matrices per bin require :math:`8n_g^2` bytes on disk for
  :math:`n_g` eligible genotyped offspring. For eight bins at 10,000
  offspring this is 6.4 GB. The measured subset can be smaller.
* ``snp-grm`` sizes the marker buffer automatically across bins, up to
  512 MiB. When there are at least 1,024 eligible offspring and the
  requested minimum MAF is below 1%, the program checks whether each
  row can be updated efficiently from carriers, with a centering
  correction. The result is still a reusable dense matrix. Use
  ``--buffer-mib 0`` or ``--no-sparse-updates`` to disable these options.
* ``snp-fit`` reads family-aligned rows. It sizes the row and trace
  workspaces from the available memory and the largest sibship.
  ``--tile-mib`` and ``--probe-buffer-mib`` override the two budgets
  (normally up to 512 and 2,048 MiB, respectively). Smaller probe buffers trade extra matrix
  passes for lower memory. Neither limit covers the native IBD fit,
  genotype reader, BLAS workspace or operating system caches. Integrated
  IBD uses one full measured score and the contrast and trio systems.
* For a single bin and measured siblings, the optional
  ``--family-block-budget-mib`` requests an in-memory SNP-only calculation
  when it fits the given limit. Use one workspace mode at a time.
  ``--tile-mib 0`` with the score covariance model selects the earlier
  disk-backed calculation where compatible. Set ``--work-dir`` to an
  existing directory with sufficient space for that mode.
* For a randomized fit, pass the same directory to ``snp-rhe --matrices``.
  Both the point estimate and fitted SE use the saved K and Q matrices.
  See :ref:`rdr_randomized_matrices` for repeated fits and :doc:`rdr_randomized`
  for the genotype streaming option that avoids storing either matrix.
  Check numerical uncertainty separately from sampling uncertainty.

Converged sibling REML and between-family HE scores
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To use the segment-IBD score from the converged whole-sibship likelihood in a
joint fit, add ``--ibd-anchor sibling``. Each fit estimates the direct
variance coefficient among measured siblings and divides it by the adjusted
phenotype variance on the entire eligible roster. It evaluates the normalized
sibling score at the fitted coefficients and calibrates its responses to
the SNP, residual segment-IBD, individual and sibship covariance matrices.

To combine this score with the sibling–duo, duo–duo and duo–trio transmission
scores, add ``--ibd-anchor sibling_one_parent --ibd-anchor-weights weights.json``.
Use ``sibling_all_between`` to include all six between-family scores. Supply a
fixed-weight manifest in the HE/REML format with the observed QR denominator.
Choose the weights independently of the outcomes being evaluated. The fit
recalculates the sibling likelihood, the HE denominators and the joint SNP
equations on every retained pedigree sample.

The output gives the corresponding IBD-only estimate (``ibd_anchor_only``),
its value on the joint fit's centered IBD scale
(``ibd_anchor_only_unit_scale``) and paired differences from the joint total.
Optional pedigree deletions estimate the uncertainty of both coefficients and their
sum, including their covariance. Compare precision for common-SNP heritability
and total heritability separately.

Python use and resources
------------------------

``snipar.rdr_snp_matrices.build_snp_grms`` accepts an iterator of
``SNPBlock`` with marker-by-sample hard calls, optional phased copies, sample
IDs, pedigree and output directory. ``snipar.rdr_snp_fit.estimate`` accepts the
measured phenotype, fixed covariates without an intercept, family IDs, a list
of named K/Q pairs, genotype-row indices and prohibited family pairs. The
optional IBD input is a diploid matrix and fixed, projected score. Use the
``snp-fit`` entry point to recompute that score for each phenotype roster.

For example, a genotype loader can pass consecutive blocks directly::

   from snipar.rdr_snp_matrices import SNPBlock, build_snp_grms

   blocks = (SNPBlock(ids, chrom, bp, dosage)
             for ids, chrom, bp, dosage in genotype_blocks)
   manifest = build_snp_grms(blocks, sample_ids, "pedigree.tsv", "chip.matrices")

Here each dosage array has one row per marker and columns in the declared
sample order. Use the optional phased haplotypes and origin arguments to
recover typed-parent transmissions for duos. When calibrating several
ancestries together, the fitted fractions refer to the phenotype scale and
kernel standardization on the pooled roster. An ancestry-specific analysis
requires defining the frequency reference and the population for each fit.
