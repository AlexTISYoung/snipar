.. _input files:

===========
Input files
===========

We describe the input files here. Examples are available in the :ref:`tutorial <tutorial>` data. 

IDs
---

We have followed a typical convention that input files giving individual level information (phenotype, pedigree, etc.) 
tend to have both family ID (FID) and individual ID (IID) columns. Note, however, 
that the Python analysis scripts match individuals using IID, so entries in
the IID column need to be unique. PGS files also use FID to group full-siblings.
The :doc:`binary-outcome R script <pgs_binary>` instead matches input rows by
the pair ``FID, IID`` and uses FID for its family random intercept; both IDs
must agree across its input files.

Observed genotypes
------------------
.. _observed genotypes:

Supply one observed genotype source to :ref:`family.py <family.py>`.

.. list-table::
   :header-rows: 1
   :widths: 24 32 44

   * - Input
     - Command-line argument
     - Available information
   * - PLINK BED, BIM, FAM
     - ``--bed chr_@``
     - Unphased hard calls. The three files share a prefix.
   * - Diploid biallelic BGEN
     - ``--bgen chr_@``
     - Phased haplotypes or unphased genotype probabilities. Supply the
       corresponding ``.sample`` file when sample IDs are stored externally.
   * - VCF with ``GT``
     - ``--vcf chr_@.vcf.gz``
     - Diploid biallelic autosomal calls from plain, gzip, or BGZF files.
       SNIPar determines usable phase from retained genotypes and phase sets.

The :doc:`shared VCF reader <file_formats>` accepts extra FORMAT fields,
including ``GT:DP``. It reads hard calls from GT. The extra fields do
not trigger sample-level depth or genotype quality filtering.

For VCF, an unphased heterozygote or incompatible phase sets within an
individual and chromosome send automatic sibling inference to the dosage
model. Missing and partially missing calls remain missing. For BGEN,
family IBD and imputation call an unphased genotype when its probability
exceeds 0.99. For phased BGEN, an allele must exceed that threshold on
each haplotype for a complete genotype call. Per-variant imputation
quality is screened separately. See the :ref:`phase and filter options <family_input_modes>`.

When the ``bgen-reader`` backend needs an index for genotypes in a read-only
directory, it uses a per-user cache. Set ``BGEN_READER_CACHE_HOME`` to choose
a writable cache directory, for example on a compute cluster.

The *snipar* :ref:`workflow <workflow>` has been tested with high-quality
genotypes on biallelic variants. A recognized VCF INFO or R-squared
annotation, or a quality table supplied with ``--bgen-quality``, enables
the default minimum variant quality of 0.99. A score equal to the
threshold passes. For example, a whitespace-delimited BGEN table can
have columns ``ID`` and ``INFO`` with one row per variant. Named filters,
matching rules and the UK Biobank MFI layout are described in the
:ref:`quality filter reference <imputation_quality_filters>`.
For Hardy–Weinberg equilibrium filtering, retain variants with P > 1e-6
before supplying the genotype files.

For per-chromosome files, use a numeric wildcard such as
``--bgen /path/to/haplotypes/chr_@`` or ``--vcf /path/to/genotypes/chr_@.vcf.gz``.
You can also supply a single VCF with multiple autosomes and use ``--chr_range``
to select chromosomes.

.. _family_genetic_map:

.. _common_genetic_map:

Genetic map
-----------

On GRCh38 autosomes, omit ``--map`` to use the sex-averaged deCODE map
distributed with SNIPar. SNIPar warns when it uses this default. For
sibling IBD, informative BIM cM values take precedence over the bundled
map. An explicit ``--map`` takes precedence over both. Use a map matching
the genome build of your genotypes. SNIPar does not convert coordinates.

The IBD, imputation, GWAS, family LD, PGS and SNP GRDR commands all
accept the same two formats. Use whitespace-delimited text, optionally
gzipped. For one file per chromosome, pass a pattern such as
``--map chr_@.map``. SNIPar replaces ``@`` with the chromosome number.

A headered file describes one chromosome. Give ``pposition`` in base
pairs and ``gposition`` in centimorgans. Extra columns are ignored.

.. code-block:: text

   pposition gposition
   100000    0.12
   200000    0.20

A four-column PLINK file gives chromosome, marker ID, cM and bp in that
order, without a header. It can contain several chromosomes. For example,
pass ``--map autosomes.map`` to use one file for the entire analysis.

.. code-block:: text

   1 rs1 0.12 100000
   1 rs2 0.20 200000
   2 rs3 0.05 100000
   2 rs4 0.18 200000

Within a chromosome, use strictly increasing physical positions and
nondecreasing genetic positions. SNIPar interpolates linearly between
anchors and extends the slope of the nearest interval at either end.
See the :ref:`crossover map options <ibd_transition_maps>` for the
separate paternal and maternal maps used for phased IBD.

Pedigree 
---------
.. _pedigree:

Use whitespace-separated columns ``FID IID FATHER_ID MOTHER_ID`` for
the family ID, individual ID, father and mother. A headerless file uses
the same order. The shared reader also recognizes :doc:`named GRDR
pedigrees <file_formats>`. Use ``0`` for an unknown parent. Where
available, ``--pedigree_nan`` sets an alternative missing value.

Keep the same father and mother IDs on each full sibling's row when the
parents' identities are known. A parent can have an ID without being
genotyped. SNIPar checks the sample IDs in the genotype input to determine
which parents can supply observed alleles or duoHMM evidence. For example,
if only the mother and three children are genotyped, the following rows
define one three-sibling family for ``--joint``.

.. code-block:: text

   FID IID    FATHER_ID MOTHER_ID
   F1  mother 0         0
   F1  child1 father    mother
   F1  child2 father    mother
   F1  child3 father    mother

WARNING: monozygotic (identical) twins, when coded in the pedigree the same way as full-siblings, will cause errors
in IBD inference and imputation. We recommend filtering out one individual from each identical twin pair to
prevent downstream issues. 

.. _observed_king_input:

Using KING in place of a pedigree
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For observed-only ``gwas.py`` and genotype scoring with ``pgs.py``, use
``--king king.kin0 --agesex agesex.txt`` in place of ``--pedigree pedigree.txt``.
Supply both files together and choose a single source of family relationships.
The same files can be used with ``family.py``. Provide an age/sex row for
each endpoint of the inferred relationships and match ``IID`` to the
genotype sample ID. KING ``FS`` pairs form sibships. For a ``PO`` pair, an
age difference of at least 12 years orients the relationship, and the
older individual's sex assigns the paternal or maternal role. Without
sufficient age or sex information that parent cannot be assigned.

KING marks duplicate or monozygotic pairs as ``Dup/MZ``. SNIPar excludes
the first individual (``ID1``) from each flagged pair when reconstructing
families. The unified GWAS estimator (``--impute_unrel``) also excludes
these duplicates from its singleton sample. Other phenotyped, genotyped
singletons can contribute even if they have no entry in the kinship file.

SNIPar reconstructs the pedigree once for the observed run and reuses it
across chromosomes. For analyses with ``--imp``, SNIPar takes the pedigree
from the imputation file even when KING files are also supplied. A saved
robust score file likewise supplies its own family and parental ID columns.

kinship file
------------
.. _kinship: 

Supply a tab-delimited KING relationship table with named columns ``ID1``,
``ID2`` and ``InfType``. Individual IDs must match the genotype samples.
Use ``--king`` to reconstruct families. Use ``--grm`` separately to model
background relatedness in GWAS or PGS.

To produce a ``.kin0`` table covering relatives within your sample, run
`KING --related <https://www.kingrelatedness.com/manual.shtml#RELATED>`_.
KING uses family and parent IDs in its PLINK input when deciding which
pairs to report in ``.kin`` and ``.kin0``. For this workflow, use a copy
of the FAM file with each FID set to the IID and both parent IDs set to zero.

agesex file
-----------
.. _agesex: 

Use one row per individual in a whitespace-delimited table. Its header must
include ``IID``, ``age`` and ``sex`` in any order. The bundled example also
includes ``FID``. Supply ages in years and use ``M`` or ``F`` for sex. For
either ordering of a ``PO`` pair in the :ref:`kinship file <kinship>`, SNIPar
assigns the older individual as the parent when the age gap is at least
12 years and that individual's sex is known.

phenotype file
--------------
.. _phenotype:

Start with ``FID IID`` followed by named phenotype columns. The Python
readers also accept ``IID`` alone before the traits or the GRDR column
``id``. IDs are strings. For :ref:`gwas.py <gwas.py>` and
:ref:`pgs.py <pgs.py>`, select a column by name with ``--pheno height``
or by its one-based index after the IDs with ``--phen_index 1``.
The default is the first phenotype. Use ``NA`` for missing values or
set ``--missing_char`` where supported.

covariate file
--------------
.. _covariates:

The covariate file has the same format as the phenotype file (above). It is a white-space delimited text file with a header. It has columns (in order) for
family-ID, individual-ID, and covariate values for the different covariates. (Note, covariates must be numerical). 
Provide it to :ref:`pgs.py <pgs.py>` with ``--covar covariates.txt``. When both
one- and two-generation PGS models are fitted, they use the same individuals
with finite phenotype, required PGS, and prepared covariate values. The Python
covariate reader centres columns and replaces missing entries with zero
(mean imputation); missing records for phenotyped individuals cause an error.
The :doc:`R script <pgs_binary>` instead excludes rows with missing required
covariates from both models.

genetic relationship (GRM) file
-------------------------------
.. _GRM:

The genetic relationship file is used for modeling correlations between relatives in the :ref:`gwas.py <gwas.py>` and :ref:`pgs.py <pgs.py>` script.
The GRM file can be specified using the --grm option. This file should be a white space or tab delimited text file where 
each row specifies a pairwise relationship. Minimally, it should have columns ID1 and ID2, giving the IDs of the pair, and 
a column named 'PropIBD' or 'relatedness' giving the relatedness coefficient between the pair. 
This is designed to work with the output of the `KING <https://www.kingrelatedness.com/manual.shtml>`_ IBD segment inference with the --ibdseg argument.
But other ways of computing relatedness coefficient can be used, such as from a pedigree. 
Alternatively, one can be specify a `GCTA GRM <https://yanglab.westlake.edu.cn/software/gcta/#MakingaGRM>`_ in the .gz format. 
This can be very slow for large samples since it requires loading all pairs but only pairs related above the 
set threshold (default 0.05) are used to compute a sparse GRM. 

weights file
------------
.. _weights: 

This file is used to input the SNP weights to the :ref:`pgs.py <pgs.py>` script for computation of the PGS. 
The weights file is a plain-text file with columns giving (minimally) the SNP ID, the SNP weight, the 
effect allele, and the alternative allele. The default column names are
``SNP``, ``b``, ``A1``, and ``A2``, respectively. The weight is given with respect
to allele ``A1``. If your weights file has different column names, these can be specified through the command
line arguments of the :ref:`pgs.py <pgs.py>` script:

    '--SNP'
        the column name for the column containing the SNP IDs
    '--beta_col'
        one weight column, or several columns for robust family scoring
    '--A1' 
        the column name for the column with the effect allele
    '--A2'
        the column name for the column with the alternative allele

The tutorial's ``direct_weights.txt`` uses LDpred column names. To read that
file, specify ``--SNP sid --beta_col ldpred_beta --A1 nt1 --A2 nt2``.
Whitespace is the default separator; use ``--sep`` for another delimiter.

For :ref:`multiple robust scores <pgs_multiple>`, select several weight
columns in one file or repeat ``--weights`` with one weight column per
file. In a table with several columns all coefficients in a row refer to
the same ``A1``. Use zero for a variant that contributes only to other
scores. In separate files use the same column names and distinct filenames.
The :ref:`score names <pgs_file>` must be distinct ignoring case. Use letters,
digits, underscores, hyphens and dots, with no leading dot.

For :ref:`PC projections <pgs_pc_scores>`, use per-allele coefficients.
For example, a table headed ``SNP A1 A2 A1_FREQ PC1 PC2`` takes
``--beta_col PC1 PC2``. The optional ``A1_FREQ`` column gives the frequency
of ``A1`` in the training sample. When supplied, frequencies must lie
strictly between 0 and 1 for all nonzero weights. Robust scoring uses them
for the shared scores and loading coverage. A minor allele frequency is
appropriate only when ``A1`` is the minor allele.

Precomputed PGS file
--------------------

Use ``--pgs scores.pgs.txt`` to analyse scores that have already been computed,
together with ``--phenofile``. The :ref:`PGS output format <pgs_file>` can be
read directly. For the :ref:`robust observed-family analysis <robust_pgs_designs>`,
keep the four leading columns ``FID IID FATHER_ID MOTHER_ID`` and the
scores ``proband``, ``sibship``, ``paternal`` and ``maternal``. Use ``NA``
for the ID of each ungenotyped parent. These IDs assign the design. A file
with both ``paternal_haplotype`` and ``maternal_haplotype`` includes the
parent-specific transmission designs. Omit both columns for unphased scores.

For GRDR, retain the complete robust score tables, including the
``shared_`` columns. Supply :ref:`one file per PC <rdr_pc_scores>` to
``snipar-rdr joint12 --pc-scores`` in a single command.

For the generation models, a file can begin with just ``FID IID``, though
``--bpg`` requires the parental IDs. Model 1 requires ``proband``. Model 2
also requires ``paternal`` and ``maternal``, or ``parental`` containing their
sum. Request ``--gen_models 1-2`` explicitly to fit the paired models to a
robust score file with the required columns. See :doc:`pgs` for additional
sibling and grandparental scores.
