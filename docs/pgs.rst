.. _pgs_analysis:

Polygenic score analysis
========================

``pgs.py`` computes scores for individuals and their relatives, then fits
linear mixed models for a quantitative phenotype. With observed genotypes
alone, the default is robust family analysis, using the designs available
for phased or unphased data. With imputed parental genotypes, it fits a
one-generation and a two-generation model on the same complete cases and
reports the direct/population PGS coefficient ratio and its standard error.

For a binary phenotype coded 0/1, use the :doc:`pgs_binary` workflow with
``pgs.R``. It reuses scores computed by ``pgs.py`` and fits logistic mixed
models with a family random intercept.

To :ref:`project several principal components (PCs) for GRDR <pgs_pc_scores>`,
supply all their SNP weights in one robust scoring command.
For local ancestry tracts, use
:doc:`pgs.py --transmission score <wfadmix>` with phased genotypes and
haplotype-specific ancestry calls.

Compute and reuse scores
------------------------

To compute scores from observed genotypes, imputed parental genotypes, and a
:ref:`weights file <weights>`:

    ``pgs.py scores --bed chr_@ --imp chr_@ --chr_range 1-22 --weights weights.txt``

For BED and BGEN, pass the genotype prefix. For a VCF, pass the filename
with ``--vcf``. BGEN and VCF may be phased or unphased. Use ``--imp`` with
the parental dosage file prefix (without ``.hdf5``). The ``@`` placeholder
expands to each requested chromosome.

For example, after the README quickstart produces ``family_1.hdf5`` from
the bundled chromosome 1 data with ``family.py --impute --out family_@``, compute the scores and fit
the quantitative-trait models in the example directory.

.. code-block:: sh

   pgs.py direct --vcf chr_1.vcf.gz --imp family_@ --chr_range 1 \
       --weights direct_weights.txt --SNP sid --beta_col ldpred_beta \
       --A1 nt1 --A2 nt2 --phenofile phenotype.txt

The score table is ``direct.pgs.txt``, and ``direct.effects.txt`` contains the
coefficient estimates and standard errors. See the
:ref:`phased VCF tutorial <tutorial_phased_vcf>` for the imputation step. If you
followed that tutorial, use its output prefix ``--imp chr_@_vcf``.
The weights file defaults to columns ``SNP``, ``b``, ``A1`` and ``A2``.
The example specifies the corresponding column names from the bundled weights
file. Each weight is defined with respect to ``A1``. For a delimiter other
than whitespace, set ``--sep``.

For analysis with observed genotypes alone, supply a :ref:`pedigree <pedigree>`.
If relationships were inferred with KING, supply ``--king king.kin0 --agesex
agesex.txt`` in place of ``--pedigree pedigree.txt``.

    ``pgs.py scores --bed combined_chr_@ --weights weights.txt --pedigree pedigree.txt``

This command uses the unphased robust designs described below.
``--batch_size`` controls the number of variants read at a time (at most
10,000 by default). SNIPar can reduce this batch size to fit available memory.
``--threads`` defaults to 1.

The result is ``scores.pgs.txt``. To analyse it:

    ``pgs.py analysis --pgs scores.pgs.txt --phenofile phenotype.txt``

Alternatively, add ``--phenofile`` to the score-computation command. A
precomputed ``--pgs`` input requires a phenotype file. Use either the
weights/genotype workflow or the precomputed-score workflow in a command.

Use ``--keep analysis_iids.txt`` to score only a selected set of probands
and restrict any regression to those IIDs. List one IID per line without a
header. Genotyped parents and siblings can contribute to the selected
probands' scores even when absent from the list. The ordinary PGS columns use the
eligible scoring probands for centering. The :ref:`shared columns for GRDR
<pgs_pc_scores>` can use reference frequencies. For generation-model scoring, an
initial assortative-mating adjustment can also use the scoring cohort. With
``--grandpar``, eligible parents can also be scored internally to obtain
grandparental scores. The score file contains only the selected probands.

Without ``--keep``, the genotype workflow writes scores for all eligible
probands. ``--phenofile`` then selects the regression sample. With an
existing ``--pgs`` file, ``--keep`` restricts the regression sample.

.. _pgs_multiple:

Compute several scores together
-------------------------------

With robust family scoring, you can compute several polygenic scores or
PCs in the same run. SNIPar reuses each genotype block across the scores.
When parental origin needs to be inferred, it runs duoHMM once per
chromosome. Markers without weights can still inform parental origin.

If one :ref:`weights file <weights>` contains several columns of per-allele
weights, name the columns after ``--beta_col``. For example, a file with
header ``SNP A1 A2 height BMI`` can supply two polygenic scores.

.. code-block:: sh

   pgs.py study --robust --pedigree pedigree.txt --vcf phased.vcf.gz \
       --weights weights.txt --beta_col height BMI

Alternatively, repeat ``--weights`` for separate files. Each file should
use the same column names. The weight column defaults to ``b``.

.. code-block:: sh

   pgs.py study --robust --pedigree pedigree.txt --vcf phased.vcf.gz \
       --weights height.weights.txt --weights BMI.weights.txt

Both examples write ``study.height.pgs.txt`` and ``study.BMI.pgs.txt``.
Each score has its own set of nonzero weights and its own marker coverage.
With one score, the output remains ``study.pgs.txt``.

Add ``--phenofile`` to fit a separate robust regression for each score.
For joint PC adjustment, omit the phenotype here and give all score
files to :ref:`snipar-rdr joint12 <rdr_pc_scores>`.

PGS input and score columns
---------------------------

The generated :ref:`PGS file <pgs_file>` is space-delimited, with a header
beginning ``FID IID FATHER_ID MOTHER_ID`` followed by score columns. The
precomputed-score reader also accepts files beginning ``FID IID`` without
parental IDs for generation models. Retain the two parental ID fields for
robust analysis, for ``--bpg``, and for estimating the parental correlation
used by ``--h2f`` when ``--rk`` is absent.
Separate fields with whitespace. The generated file uses a single space
between fields.

``FID`` identifies a full-sibling family and ``IID`` identifies the proband.
In generated files, a parental ID is ``NA`` when that parent is not genotyped;
its score can still be available through imputation. Recognised missing score
values include ``nan``, ``NA``, and ``N/A``.

.. list-table:: Score columns
   :header-rows: 1
   :widths: 25 75

   * - Column
     - Meaning
   * - ``proband``
     - The individual's own score.
   * - ``paternal``, ``maternal``
     - Separate observed or imputed parental scores.
   * - ``parental``
     - Sum of the paternal and maternal scores, used when only their sum is available.
   * - ``sibling``
     - Mean score of the proband's siblings, excluding the proband. Computed with ``--fit_sib`` for generation models.
   * - ``sibship``
     - Robust design's mean score across the genotyped siblings, including the proband. Available when at least two siblings have scores.
   * - ``paternal_haplotype``, ``maternal_haplotype``
     - Scores of the two parental haplotypes transmitted to the child. Included for transmission designs.
   * - ``gpp``, ``gmp``
     - Paternal grandfather and paternal grandmother scores.
   * - ``gpm``, ``gmm``
     - Maternal grandfather and maternal grandmother scores.

``--compute_controls`` additionally writes
``.pgs.control_paternal.txt``, ``.pgs.control_maternal.txt``, and
``.pgs.control_sibling.txt`` files for control families. Compute these scores
first, then analyse the required score file with a separate ``--pgs`` command.

.. _robust_pgs_designs:

Robust direct-effect estimation
--------------------------------

For phased genotypes without ``--imp``, the default uses the four family
designs of the `robust GWAS estimator
<https://doi.org/10.1038/s41588-025-02118-0>`_. For unphased genotypes,
it uses the two designs described below. ``--robust`` also selects the
robust analysis explicitly. In its score table, ``paternal`` and ``maternal``
are the full diploid scores of the observed parents. ``sibship`` is the
mean PGS of the genotyped sibship, including the proband. Genotyped siblings
can contribute even if they are outside ``--keep`` or have no phenotype.
Unavailable scores are written as ``NA``.

Phased score tables also include ``paternal_haplotype`` and
``maternal_haplotype`` for the alleles transmitted to the proband. For
phased BGEN or VCF, duoHMM infers parental origin from the observed parent
and child across the chromosome. By default, duoHMM uses the bundled
GRCh38 deCODE map. Supply a :ref:`custom map <common_genetic_map>` with
``--map`` for other builds. Scores
use the same weights and allele frame for diploid and transmitted haplotype
genotypes. Unweighted biallelic markers passing input filters can inform
duoHMM. Only weighted, called and resolved alleles contribute to a
haplotype score. Add ``--parent-origin`` to use paternal-first,
maternal-second haplotypes exported by ``family.py`` alongside any of
the observed genotype formats. Supply the exported ``.bgen``, ``.vcf``,
or ``.vcf.gz`` file, including its haplotype-order declaration. Use ``@``
for chromosome-specific files. Supply ``--map`` only when inferring
parental origin from the observed genotypes.

.. code-block:: sh

   pgs.py scores --vcf chr_@.vcf.gz --chr_range 1-22 \
       --pedigree pedigree.txt --weights weights.txt
   pgs.py analysis --pgs scores.pgs.txt --phenofile phenotype.txt \
       --grm relationships.seg

To use previously labelled haplotypes, add
``--parent-origin origin_@.bgen`` to the scoring command. The phenotype
and GRM can also be supplied during scoring to run both steps together.
When reading a robust score table, ``--pgs`` selects the designs from its
four diploid score columns and parental IDs. Only the literal ``NA`` in
the parental ID fields denotes an ungenotyped parent in a saved score
table. Include both transmitted-haplotype columns to use the phased designs.

.. list-table:: Four designs for phased genotypes or ordered haplotypes
   :header-rows: 1

   * - Genotyped relatives
     - Direct-effect predictor
     - Controls
   * - Siblings, neither parent
     - ``proband``
     - ``sibship``
   * - Both parents
     - ``proband``
     - ``paternal`` and ``maternal``
   * - Father only
     - ``paternal_haplotype``
     - ``paternal``
   * - Mother only
     - ``maternal_haplotype``
     - ``maternal``

The unphased score table contains the four diploid columns ``proband``,
``sibship``, ``paternal``, and ``maternal``. The sibling design uses
offspring with a genotyped sibling and fewer than two genotyped parents.
The trio design uses offspring with both parents genotyped. A single child
with one genotyped parent needs usable transmission scores to contribute.
In the phased analysis a one-parent sibship is assigned to its respective
duo design. A child missing the required haplotype score is omitted from
that fit. With a mixture of phased and unphased chromosome files the
observed-only default uses the two unphased designs, unless ordered
haplotypes are supplied.

Each design has its own intercept and covariate coefficients. The model
estimates common variance components and fits each eligible design by
generalized least squares. It uses the resulting cross-design sampling
covariance in a fixed-effect meta-analysis. With ``--grm``, this covariance
includes relatedness between individuals in different designs. If supplied,
``--scale_pgs`` applies the same proband-based scale to every score in
the regression. The additional ``shared_`` fields in the robust score file
retain their original units for GRDR.

``OUT.effects.txt`` reports the combined ``robust.direct`` estimate, its
standard error, and the fitted coefficients for each design. The trio
regression supplies ``robust.paternal_ntc`` and ``robust.maternal_ntc``
and their standard errors in both workflows. These entries are ``NA``
when the trio regression cannot be fitted.
``OUT.robust.designs.txt`` records each design's sample size, fit status,
and meta-analysis weight. ``OUT.robust.vcov.txt`` contains the sampling
covariance matrix for the included direct-effect coefficients. Designs
with too few complete observations or a collinear model are reported in
the status table. At least one design must be identifiable. The robust
fit estimates a direct effect. To obtain a population coefficient and a
direct/population ratio, request the paired generation models.

.. _pgs_pc_scores:

Project PCs for GRDR
--------------------

A projected PC is a weighted allele count. Fit the PCs in an independent
sample, then use the same weights, allele coding and reference frequencies
for all parents and offspring. A phenotype is unnecessary at this step.

**From PLINK 2.** Start with unrelated reference participants independent
of the study families. Use autosomal biallelic SNPs with unique IDs on
the same build and strand as the phased family genotypes. In this
example ``ref`` contains QC-passing sites common to both data sets
after exclusion of long-range LD regions.

.. code-block:: sh

   plink2 --bfile ref --autosome --maf .05 --geno .01 \
       --indep-pairwise 200 50 .1 --out ld
   plink2 --bfile ref --extract ld.prune.in --freq cols=chrom,ref,alt,altfreq \
       --pca allele-wts 2 approx vcols=chrom,ref,alt --seed 2026 --out p
   pgs.py study --robust --weights p.eigenvec.allele --plink-freq p.afreq \
       --beta_col PC1 PC2 \
       --pedigree pedigree.txt --vcf phased.vcf.gz --map 'map_@.txt'

   snipar-rdr joint12 --design design.sqlite --phenofile traits.txt \
       --pheno height --pc-scores study.PC1.pgs.txt study.PC2.pgs.txt \
       --out height

Both PCs use the same genotype reads and parental origin inference.
Only the independent reference sample enters PCA. Keep the full family
scaffold for phasing. Set a seed for approximate PCA and save the
loadings and allele frequencies for reuse. For a small reference, omit
``approx``.
To report the :ref:`variance of predicted group means <rdr_ancestry_groups>`
as well, add ``--ancestry-groups groups.tsv`` to ``snipar-rdr joint12``.

``--plink-freq`` pairs each SNP's REF and ALT loadings in the PLINK 2
``.eigenvec.allele`` file with its reference ALT frequency in the
``.afreq`` file. Both can be gzip-compressed. The loading table needs
``ID REF ALT A1`` and the selected PC columns. The frequency table needs
``ID REF ALT ALT_FREQS``. The order can differ and extra frequency rows
are ignored. Each selected ID must have one row per allele, matching REF
and ALT and one frequency strictly between 0 and 1.

For ALT frequency :math:`p` the coefficient on centered ALT dosage is
:math:`(w_{\rm ALT}-w_{\rm REF})/\sqrt{2p(1-p)}`. The two standardized
allele counts have opposite signs. Scores can differ from the training
eigenvectors by a scale factor or sign on each axis. The jointly fitted
prediction is invariant to these changes if everyone uses the same weights.

**From per-allele weights.** For a table with columns
``SNP A1 A2 A1_FREQ PC1 PC2`` use ``--weights loadings.txt --beta_col PC1 PC2``
in place of both PLINK file arguments and the column selection above.
For :ref:`separate weight files <pgs_multiple>`, use
``--weights PC1.weights.txt --weights PC2.weights.txt``. Omit
``--plink-freq`` in both cases.

This example assumes a :ref:`prepared IBD design <rdr_design_fit>`.
Use phased genotypes for singleton duos. The PGS map files use
``pposition`` and ``gposition`` columns. If you already have paternal-first
calls from ``family.py``, replace the map argument with
``--parent-origin origin_@.bgen`` and keep the observed genotypes.
The :download:`two-PC example <../examples/wfadmix/docs/pc.md>` includes
the input weights and a check on simulated families.

**Other PCA software.** Let :math:`p_j` be the frequency of
the counted allele ``A1`` in the training sample. If :math:`v_j` is
the right singular vector coefficient for a marker standardized by
:math:`\sqrt{2p_j(1-p_j)}`, use the per-allele weight

.. math::

   b_j = \frac{v_j}{\sqrt{2p_j(1-p_j)}}.

Include the same normalization as in the original projection, for example
an additional factor :math:`1/\sqrt{M}` if the training matrix used that
scale for :math:`M` markers. If the training software already supplied
per-allele coefficients, use them directly. Include the optional
``A1_FREQ`` column with :math:`p_j` for reference centering. Keep the full
set of weighted markers so missing variants count against coverage.

**Check which markers contributed.** Consider a mother and one offspring.
If a marker contributes to the mother's score but its transmission is
unknown, subtracting half her full score from a partial transmitted score
can produce a spurious difference. The ``shared_`` columns in the
:ref:`robust score file <pgs_file>` use a common set of markers within
the family. They exclude sites with missing required genotypes or
unresolved transmissions. GRDR checks both the fraction of markers
and their share of the total squared loading on every PC. For example,
a site weighted only on PC2 counts towards coverage only on PC2.
See :ref:`using PC scores in GRDR <rdr_pc_scores>` for thresholds and
the treatment of older files.

With ``A1_FREQ``, the shared scores sum :math:`b_j(g_j-2p_j)` for a
diploid genotype and :math:`b_j(h_j-p_j)` for the transmitted allele
:math:`h_j`. Otherwise they use the scoring probands' allele frequencies.
Changing the center adds a constant to a diploid score and half that
constant to a haploid score on the same markers. These terms cancel
in the family contrast. When coverage varies between families, the shift
in the child's score can vary too. Use training frequencies to retain
the intended reference scale.

Choose models and samples
-------------------------

``--gen_models`` selects models by number, for example ``--gen_models 2`` or
``--gen_models 1-3``. It explicitly selects the generation models for
observed-only inputs and robust score files. The default with ``--imp``
or a conventional precomputed score table is ``1-2``. For example, to
recover the generation-model comparison on a saved observed-family table,
run the following command.

.. code-block:: sh

   pgs.py paired --pgs scores.pgs.txt --phenofile phenotype.txt --gen_models 1-2

Model 2 requires complete parental scores. On a robust table with
separate parental scores this restricts the paired comparison
to genotyped trios. Generation-model options ``--fit_sib``, ``--parsum``,
``--grandpar``, ``--gparsum``, ``--compute_controls``, ``--h2f`` and ``--rk``
also select that workflow and cannot be combined with explicit ``--robust``.
If ``--robust`` is requested with ``--imp``, the HDF5 file supplies the
pedigree for the four-design analysis. Diploid scores still come from
observed genotypes, and duo contributions require usable transmitted
haplotypes.

.. list-table:: Regression models
   :header-rows: 1
   :widths: 15 45 40

   * - Model
     - Score predictors
     - Interpretation
   * - 1
     - ``proband``
     - Population PGS coefficient.
   * - 2
     - ``proband`` and parental scores; optionally ``sibling``.
     - Direct PGS coefficient and parental non-transmitted coefficients (NTCs).
   * - 3
     - Model 2 predictors plus grandparental scores.
     - Proband, parental, and grandparental coefficients conditional on the included generations.

Every model includes an intercept, any supplied ``--covar`` columns, and a
random effect for residual similarity among siblings. ``--grm`` adds a
:ref:`genetic relationship matrix <GRM>` to model other relatedness;
``--sparse_thresh`` defaults to 0.05.

``--parsum`` uses the sum of paternal and maternal scores in models 2 and 3.
Its coefficient estimates the average parental NTC in model 2. When reading a
precomputed file containing ``parental`` and no ``paternal`` column, the script
selects this option automatically. When computing such scores and fitting a
phenotype in the same command, specify ``--parsum`` explicitly.

To include sibling effects, use ``--fit_sib`` both when computing scores and
when fitting models 2 or 3. Model 1 still uses only the proband score and any
covariates.

Phenotypes and covariates are matched to scores by ``IID`` alone, so each
``IID`` must be unique across families and consistent across the input files.
``FID`` defines sibling groups but is not part of this matching key. Use
``--phen`` to select a case-sensitive phenotype name, or ``--phen_index`` for
its one-based position (default 1). ``--missing_char`` defaults to ``NA``.
``--bpg`` restricts the analysis to individuals with both parents genotyped.
``--scale_phen`` scales the phenotype to unit variance. ``--scale_pgs`` divides
the scores in the regression by the proband-score standard deviation. For regression,
scaling occurs after matching phenotype IDs, before complete-case filtering.

The covariate reader requires a row for every phenotyped individual; missing
IDs cause an error. It mean-centres covariate columns and fills missing entries
with zero, equivalent to imputing the column mean on the original scale.
After this preprocessing, rows with non-finite phenotype values, required
scores, or remaining non-finite covariates are excluded from fitting.
When models 1 and 2 are requested together, model 2 is fitted first,
and model 1 uses exactly the same individuals. A standalone model 1 can
therefore use more observations than model 1 in a paired analysis. Model 3 has
its own complete-case selection; it is not included in the direct/population
ratio calculation.

.. _pgs_ratio:

Direct/population coefficient ratio
-----------------------------------

The paired generation models estimate

.. math::

   R = \widehat\beta_{\mathrm{direct}} / \widehat\beta_{\mathrm{population}},

where the numerator is the ``proband`` coefficient from model 2 and the
denominator is the ``proband`` coefficient from model 1. Both models use the
same phenotype, scaling, and complete cases. No additional option is needed:

    ``pgs.py analysis --pgs scores.pgs.txt --phenofile phenotype.txt --covar covariates.txt --grm relatives.seg --gen_models 1-2``

The delta-method standard error accounts for the sampling covariance between
the two coefficients. The cross-model covariance uses the shared residual
from the full, two-generation model, assuming omitted parental contributions
in the population residual are orthogonal to that residual. Each model's
own marginal coefficient variances are retained. As with the model's GLS
standard errors, uncertainty in estimated variance components is not included.

The ``direct_population_ratio`` row in ``analysis.effects.txt`` contains the
ratio in ``est`` and its standard error in ``SE``. The component estimates
are the ``1.proband`` and ``2.proband`` rows in the same table.
The tab-delimited ``analysis.1_2.cross_vcov.txt`` gives the covariance
between models, with model 1 terms as rows and model 2 terms as columns.
Its ``proband`` row, ``proband`` column entry is the covariance between the
population and direct estimates. The corresponding entries in
``analysis.1.vcov.txt`` and ``analysis.2.vcov.txt`` give their variances.

The terminal reports the ratio status and warns when it is not ``ok``.
The text file represents missing numerical results as ``NA``.
The Python return value also retains the status and method
(``GLS_shared_full_model_residual_delta``); these are not additional columns
in the three-column estimates table. Check the reported status before
interpreting the ratio:

.. list-table:: Ratio status values
   :header-rows: 1
   :widths: 40 60

   * - Status
     - Meaning
   * - ``ok``
     - Ratio and delta-method standard error were computed.
   * - ``weak_denominator``
     - The absolute population coefficient is less than 1.96 times its standard error. A ratio and standard error are reported, but the delta approximation can be unreliable near zero.
   * - ``undefined_zero_denominator``
     - The population coefficient is zero or non-finite; ratio and standard error are ``nan``.
   * - ``invalid_direct_coefficient``
     - The direct coefficient is non-finite; ratio and standard error are ``nan``.
   * - ``invalid_covariance``
     - The joint covariance contains non-finite values or a non-positive marginal variance. The standard error is ``nan``; the ratio can still be reported.
   * - ``inconsistent_marginal_covariance``
     - The joint covariance matrix has a materially negative eigenvalue. The standard error is ``nan``; the ratio can still be reported.

Running only model 1 or model 2 writes that model's rows to the estimates
table, without the ``direct_population_ratio`` row or paired-model covariance
files.

Effect and covariance files
---------------------------

``analysis.effects.txt`` collects all requested estimates in three
tab-separated columns with a header: ``statistic``, ``est``, and ``SE``.
Each generation-model coefficient is named ``N.TERM``, where ``N`` is the model number.
For example, ``1.proband`` is the population effect and ``2.proband`` is the
direct effect; ``2.paternal`` and ``2.maternal`` give separate NTCs, or
``2.parental`` gives the combined parental-score coefficient with ``--parsum``.
Intercepts and covariates follow the same naming convention. Requested model 3
coefficients begin with ``3.``. The ratio row is named
``direct_population_ratio``.

``analysis.N.vcov.txt`` remains the sampling variance-covariance matrix for
model ``N``, with coefficient names labelling rows and columns. Separate
per-model effect tables and a separate ratio estimate file are no longer written.

Assortative mating adjustments
------------------------------

There are two distinct adjustment steps.

**When computing generation-model scores**, the script estimates the correlation between
parents' scores using observed parental and sibling scores under equilibrium.
It adjusts imputed parental scores only when the estimated correlation
divided by its standard error is greater than 1.5. ``--no_am_adj`` skips this
step. Reading an existing ``--pgs`` file does not repeat the adjustment.

.. note::

   In this version, ``--force_am_adj`` is accepted by the command-line parser
   but is not passed to the score-adjustment routine. It currently does not
   override the 1.5 threshold.

**After fitting model 2**, ``--h2f estimate,SE`` requests equilibrium
adjustment of the two-generation results using a heritability estimate from
MZ-DZ comparisons, RDR, or sibling realised relatedness. Supply the parental
score correlation and its standard error with ``--rk estimate,SE``, or let
the script estimate it from individuals with both parents genotyped. An
external ``--rk`` is needed when no such observed parental pairs are available.
``--rk`` alone has no effect; model 2 and ``--h2f`` must also be requested.
``--no_am_adj`` does not disable this post-fit step.

    ``pgs.py adjusted --pgs scores.pgs.txt --phenofile phenotype.txt --h2f 0.42,0.02 --rk 0.10,0.01``

The adjusted estimates are added to ``adjusted.effects.txt`` with names
``am_adj.delta``, ``am_adj.alpha``, ``am_adj.rk``, ``am_adj.k``, ``am_adj.r``,
``am_adj.h2_eq``, ``am_adj.rho``, ``am_adj.alpha_delta``, and
``am_adj.v_eta_delta``. They use the same ``statistic``, ``est``, and ``SE``
columns as the regression coefficients and ratio; no separate adjusted-estimate
file is written. ``am_adj.delta`` and ``am_adj.alpha`` are the standardised
direct coefficient and average parental NTC. ``am_adj.rho`` is the
direct/population ratio predicted from assortative mating alone, distinct from
the empirical ``direct_population_ratio`` row in the same table.
See the :ref:`simulation exercise <simulation>` for interpretation of the
equilibrium quantities.

Grandparental scores and model 3
--------------------------------

Add ``--grandpar`` when computing scores to append ``gpp``, ``gmp``, ``gpm``,
and ``gmm``. These are populated for individuals with both parents genotyped.
The script reuses the parents' parental scores when those parents have rows
in the score data; otherwise it imputes grandparental scores linearly from
the observed parent. Other individuals receive missing grandparental scores.
This step requires separate ``paternal`` and ``maternal`` columns and pedigree
information. With ``--no_am_adj``, the correlation used for this linear
imputation is set to zero.

Fit model 3 from a file containing grandparental scores with, for example:

    ``pgs.py three_gen --pgs grandparent_scores.pgs.txt --phenofile phenotype.txt --gen_models 3 --gparsum``

``--gparsum`` combines ``gpp + gmp`` into ``gp`` (paternal grandparents) and
``gpm + gmm`` into ``gm`` (maternal grandparents). Without it, model 3 fits
four separate grandparental coefficients. The requested score predictors
must contain enough independent variation to fit the model: scores imputed
only as linear functions of parental scores cannot identify additional
grandparental coefficients on their own.

For all command-line options, see :ref:`pgs.py <pgs.py>` or run
``pgs.py --help``.
