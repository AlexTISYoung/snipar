.. _rdr_snp:

Direct genetic variance from SNPs and segment IBD
=================================================

How much direct additive variance does a common array capture, and how precisely
can we estimate total direct variance after accounting for the array? The
first analysis uses observed transmission at typed SNPs. The second fits the
same SNP kernels jointly with genome-wide segment IBD. You can use one array
kernel or several disjoint bins of sequenced SNPs. Both analyses use siblings,
duos and trios, and both report the joint sampling distribution of the estimates.

Prepare the SNP kernels
-----------------------

Start with directly measured, biallelic autosomal hard calls and the
:ref:`GRDR pedigree <rdr_joint12>`. The tab-separated pedigree has columns
``family_id child_id mother_id father_id block_id``. Give each nuclear family its
own family ID. Give all connected nuclear families the same pedigree block ID
for uncertainty estimation. Include a row for each genotyped sibling, even
without a phenotype. Participant IDs must be unique across the cohort. In
PLINK input, snipar uses the IID column. For example::

   snipar-rdr snp-grm --bfile data/chip --pedigree pedigree.tsv \
       --min-maf 0.05 --min-call-rate 0.99 --out chip.matrices

A PLINK prefix refers to a BED, BIM and FAM. The alternative ``--vcf`` takes one
or more VCF or gzipped VCF files with diploid GT and the same sample IDs. Align
all inputs to the same reference build. For a panel restricted to the IBD callable map,
pass ``--mask callable.tsv --map autosomes.map``. The mask has tab-separated
``chrom start_cm end_cm`` columns. It applies the same half-open intervals to
both SNP kernels. Allele frequencies and call rates use
all genotype columns. VCF input retains sites marked PASS or dot. The optional one-column ``--genotyped`` TSV (header ``id``)
controls which genotyped individuals serve as family members. The result is a
reusable directory with offspring IDs, family and block labels, family-pair
exclusions and the K and Q matrices for each SNP bin. Check marker counts and
the number of one-parent family-loci with supported transmission in
``manifest.json``.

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
contributes wherever parental origin is unavailable. For VCF GT whose
haplotypes have already been oriented, pass intervals identifying the child's
copy from the typed parent. If the phase comes from a separate scaffold,
supply both sources::

   snipar-rdr snp-grm --bfile data/chip --pedigree pedigree.tsv \
       --phase-vcf phase/chr1.vcf.gz phase/chr2.vcf.gz \
       --origins typed_parent_origin.tsv --map autosomes.map \
       --out chip.oriented

List all chromosomes to orient. The origin TSV has ``child_id parent_id chrom
start_cm end_cm hap`` or ``start_bp end_bp`` in place of the two cM coordinates.
Intervals are half-open, and ``hap`` is 0 or 1 in the child's phased genotype.
Supply the four-column PLINK map (chromosome, marker, cM, bp) for cM intervals. For a separate scaffold, sort each panel in genomic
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

Prepare a tab-separated phenotype table with header, one row per measured
offspring, an ``id`` column, the trait and numeric covariates. snipar includes
an intercept. First fit the SNP-only model::

   snipar-rdr snp-fit --matrices chip.oriented --common-bins common \
       --phenotypes traits.tsv --trait height --covariates age sex \
       --jackknife-groups 12 --out results/height.snp

For the joint fit, add the native segregation design and observed diploid IBD
GRM made with ``snipar-rdr design`` and ``snipar-rdr reml-grm``, as described
in the :ref:`IBD workflow <rdr_joint12>`. Reuse the same pedigree block IDs,
callable IBD map and sibling IBD source throughout the IBD workflow::

   snipar-rdr snp-fit --matrices chip.oriented --common-bins common \
       --phenotypes traits.tsv --trait height --covariates age sex \
       --design design.sqlite --grm diploid.npz \
       --jackknife-groups 12 --out results/height.joint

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

In the joint model, the IBD equation combines the native IBD scores available
for the family design, with additive and sibling-correlation weighting pilots
fixed at 0.4 and 0.2. In all-singleton duo/trio rosters it follows the native
adjusted-trio policy. Every equation is projected off the fixed covariates and
calibrated against *every* included covariance kernel. The estimator solves
the resulting weighted moment equations using a working sibling correlation
of 0.2. The separate IBD GRDR comparator uses the standard adaptive
``joint12`` weights and its sibling-contrast REML when available.

Reading the output
~~~~~~~~~~~~~~~~~~

* ``.estimates.tsv`` reports heritability, pedigree-block SE and a two-sided
  interval using :math:`t_{J-1}` for :math:`J` delete groups. ``snp:<bin>``
  refers to that bin's coefficient divided by :math:`V_P`. ``common_snp`` sums
  the bins named by ``--common-bins``, and ``snp_sum`` sums all fitted bins.
* The SNP-only sum measures the direct variance represented by the selected
  SNP kernels under the fitted model. In the joint fit, ``residual_ibd``
  measures additional variance assigned to segment IBD after fitting the SNP
  kernels. It can include untyped alleles across the frequency spectrum.
  ``total`` is their sum. Interpreting it as total direct heritability requires
  segment IBD to capture the remaining additive covariance on this roster.
* ``ibd_grdr`` is the native IBD estimate per unit of raw diploid IBD.
  ``ibd_grdr_unit_scale`` multiplies it by the roster's :math:`s_{IBD}` for a
  comparison on the joint participant-variance scale. Read
  ``total_minus_ibd_grdr_unit_scale`` for that difference and its paired SE.
* ``.covariance.tsv`` and ``.correlation.tsv`` contain the full jackknife
  sampling covariance and correlation. For example, row ``common_snp``, column
  ``total`` gives the sampling correlation requested for an array–IBD analysis.
  The point estimates are signed. Closely correlated kernels can leave the
  total much better determined than the individual components.
* ``.jackknife.tsv`` gives the full and leave-group-out estimates and their
  phenotype denominators. The program balances groups by measured offspring
  count and keeps pedigrees intact. Each deletion refits covariates, genetic
  kernel scales, score weights and variance components. The SNP panel,
  genotype calls and allele frequencies stay fixed. ``.qc.json`` records
  score names, fixed-effect ranks, response matrices, working covariance
  and condition diagnostics. A rank failure identifies a design unable
  to distinguish the requested components.

Frequency and LD bins for WGS
-----------------------------

For a prespecified partition supply a tab-separated variant annotation with
columns ``variant_id`` and ``bin``. Each ID may enter only one bin. Set the
minimum frequency to match the rarest class. For example::

   snipar-rdr snp-grm --vcf sequencing/chr1.vcf.gz sequencing/chr2.vcf.gz \
       --pedigree pedigree.tsv --origins typed_parent_origin.bp.tsv \
       --bins maf_ld_bins.tsv --min-maf 0.001 --out sequencing.matrices

   snipar-rdr snp-fit --matrices sequencing.matrices \
       --common-bins common_low_ld common_high_ld \
       --design design.sqlite --grm diploid.npz \
       --phenotypes traits.tsv --trait height --covariates age sex \
       --out results/height.wgs_ibd

Alternatively, ``--maf-ld reference.tsv --maf-breaks 0.01 0.05`` takes
``variant_id maf ld_score`` and splits each reference frequency band at its
median LD score. Values at a MAF boundary enter the higher band. LD ties enter
the lower group. Bin names (for example, ``maf3_ld_low``) are recorded in the
manifest. Supply ancestry-appropriate reference scores and frequencies
calculated before the trait analysis. Each kernel gives its retained SNPs
equal weight after dosage standardization.

Python use and resources
------------------------

``snipar.rdr_snp_matrices.build_snp_grms`` accepts an iterator of
``SNPBlock`` with marker-by-sample hard calls, optional phased copies, sample
IDs, pedigree and output directory. ``snipar.rdr_snp_fit.estimate`` accepts the
measured phenotype, fixed covariates without an intercept, family IDs, a list
of named K/Q pairs, genotype-row indices and prohibited family pairs. The
optional IBD input is a diploid matrix and fixed, projected score. Use the
``snp-fit`` entry point to recompute that score and perform all pedigree deletions.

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

Matrix construction streams marker blocks. Two float32 matrices per bin
require about :math:`8n_g^2` bytes on disk for :math:`n_g` eligible genotyped
offspring. Fitting operates on the measured roster, using several dense
float64 matrices and scratch space for each included kernel and score. At
10,000 measured offspring one such matrix occupies 0.8 GB. Set
``--work-dir`` to an existing directory with adequate free disk space and run
one fit at a time on memory-limited machines.

Exact IBD anchor traces
~~~~~~~~~~~~~~~~~~~~~~~

A joint SNP and IBD fit evaluates sibling-contrast scores at two sets of
variance parameters, the prespecified pilot for the joint score and the
converged REML fit for the IBD-only comparison. For dense between-family
scores, the implementation first forms the contrast operator on the measured
offspring. It evaluates its Frobenius product with each score in row
stripes and includes each score's low-rank correction. It releases the
adaptive operator before constructing the fixed one, then reuses the fixed
matrix for the weighted, covariate-projected IBD anchor.

The crossover uses the number of stored score entries :math:`s`, contrast
rows :math:`r`, residual eigenmodes :math:`m`, and measured offspring
:math:`n`. The dense calculation is selected when
:math:`4sm \\geq r^2m + 2n^2`. This computational heuristic accounts for
sparse mode applications, the additional dense contrast product, and the
two roster matrices. Sparser score sets share a single set of per-mode
quadratics between both pilots. Both routes evaluate the same traces and
normalizations. The native IBD-only command retains its existing evaluation.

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
The pedigree deletions estimate the uncertainty of both coefficients and their
sum, including their covariance. Compare precision for common-SNP heritability
and total heritability separately.

Family-block equations for a single SNP bin
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For SNP-only analyses with one marker bin and measured siblings,
``--family-block-budget-mib N`` permits an in-memory calculation within a
process-wide workspace limit. The code uses the block-diagonal structure of
the sibling and residual equations. Between-family transmission sharing has
zero entries within each measured sibship. These zeros simplify its working
covariances with the block-diagonal equations. A low-rank correction accounts
for fitting the covariates. Each pedigree deletion repeats the calculation
on its measured roster. The QC field ``equation_evaluation`` records
``family_blocks`` when this route is used. The default is the disk-backed fit.

Single-fit uncertainty for sequence analyses
-------------------------------------------

Pass ``--jackknife-groups 0`` to compute a Gaussian working covariance for the
SNP coefficients, sums and joint total in one fit. This mode conditions on the
genetic design, weights and fitted phenotype adjustment. Under the working
model the phenotype covariance is the observed residual variance times
:math:`W=0.8I+0.2FF^T`. For score-to-parameter map :math:`L`, projected
scores :math:`A_j`, residual projection :math:`P` and fitted variance fraction
:math:`h`, the influence operator on standardized phenotypes is
:math:`B=\sum_j L_j A_j-hP/n`. Two reported fractions have working covariance
:math:`2\operatorname{tr}(B_1 W B_2 W)`. The output includes Wald intervals
and the joint covariance of common, sequence-sum, residual IBD and total
fractions. Native IBD comparator and difference rows have unavailable
single-fit uncertainty here. Use the matched native joint12 working SE for
the IBD comparator. WGS interval coverage depends on the phenotype covariance
and has yet to be established in AoU. The command retains its existing
delete-group default for other callers.

Fitted covariance for rare and common WGS intervals
--------------------------------------------------

For one phenotype, request two component intervals directly from the full fit::

   snipar-rdr snp-fit --matrices kernels --phenotypes height.tsv --trait y \
       --design design.sqlite --grm diploid.npz --covariates age male \
       --rare-bins maf1_ld_low maf1_ld_high maf2_ld_low maf2_ld_high \
       --common-bins maf3_ld_low maf3_ld_high maf4_ld_low maf4_ld_high \
       --fitted-component-se --jackknife-groups 0 --out height_joint

The two bin lists must be nonempty and disjoint. Additional modeled bins may
be omitted from both sums. Omit the design and GRM for the SNP-only fit.
Read ``.fitted_components.tsv`` for the two signed sums, fitted SEs,
normal 95% intervals and numerical trace MCSEs. The existing estimates and
covariance tables use the standard working model in this mode.
The QC JSON stores the two-by-two sampling covariance in labeled order,
the fitted standardized variance coefficients, bin lists, probe seed and count.

The covariance fit minimizes the original whitened moment residuals by
nonnegative least squares, after dividing the observed score numerators by
the measured phenotype variance. Each scaled SNP kernel, residual IBD (when
included), individual residual and identifiable sibship covariance enters
this fit. Let C be the resulting covariance on the standardized phenotype
scale. For each aggregate s, the influence B_s combines its projected GRDR
scores and subtracts its estimated fraction times the residual projection
divided by sample size. The sampling covariance of two fractions is
twice the trace of B_s C B_t C, conditional on the genetic design and fitted
weights. The estimator keeps the original signed points. The trace is exact
through 128 measured offspring. Larger rosters use shared Rademacher probes
(default 256), applying the fitted kernels in row stripes. Compare
``trace_mcse`` to the reported SE and increase ``--component-se-probes``
if needed. ``--component-se-seed`` sets the probe seed. Probe memory grows
with both roster size and probe count.
