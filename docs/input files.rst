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

Genetic map
-----------

For sibling IBD or duoHMM, ``--map chr_@.map`` supplies one map per
chromosome. It is a whitespace-delimited text file (optionally gzipped)
with a header containing ``pposition`` in base pairs and ``gposition``
in centimorgans. Use strictly increasing physical positions, nondecreasing
genetic positions and the same genome build as the genotypes. Additional
columns are ignored. For example, two records in a chromosome map might read

.. code-block:: text

   pposition gposition
   100000    0.12
   200000    0.20

The IBD code assigns positions between anchors by interpolation. Outside
the map it extends the slope of the first or last interval to cover the
input markers. This preserves flanking variants when they pass the usual
genotype and IBD filters.

Pedigree 
---------
.. _pedigree:

This is a white-space delimited text file with header "FID", "IID", "FATHER_ID", "MOTHER_ID", 
corresponding to columns for family-ID (FID), individual ID (IID), father's ID, and mother's ID. 
A '0' in 'father's ID' or 'mother's ID' implies the parent is unknown. 
If the missing value is indicated by something other than '0', be sure to specify it with --pedigree_nan option.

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

Instead of providing a pedigree file, one can provide the results of KING relationship inference 
and age and sex information (see below). 

kinship file
------------
.. _kinship: 

The kinship file is as output by KING: https://www.kingrelatedness.com/manual.shtml#RELATED. WARNING: KING relationship inference behaves differently if the .fam file of the input .bed file has meaningful family IDs (FIDs) and parental IDs; i.e., if your .fam file already contains pedigree/family information, KING will produce a .kin file. We have found the output of KING in this case (the .kin file) to be unpredictable in ways that causes issues with *snipar* analyses. We therefore recommend setting the family IDs (FIDs) to the individual IDs (IIDs) in .fam file input to KING, and removing information on parents (if present), before running KING with the --related command. This will output a .kin0 file containing the sibling and parent-offspring relations needed by *snipar*. 

agesex file
-----------
.. _agesex: 

This is a white-space delimited text file with header "FID", "IID", "sex", "age".
Each row contains the family-ID, individual-ID, age, and sex of one individual. 
Male and Female sex should be represented with 'M' and 'F' respectively.
The age column is used for distinguishing between parent and child in a parent-offspring relationship inferred from the :ref:`kinship file <kinship>`.
ID1 is a parent of ID2 if there is a parent-offspring (PO) relationship between them and 'ID1' is at least 12 years older than ID2.

phenotype file
--------------
.. _phenotype:

The phenotype file is a white-space delimited text file with a header. It has columns (in order) for
family-ID, individual-ID, and phenotype values for the different phenotypes. 
To specify the k'th phenotype for analysis (relevant for :ref:`gwas.py <gwas.py>` and :ref:`pgs.py <pgs.py>`),
add '--phen_index k' to your command; by default, the first phenotype will be used.  
With :ref:`pgs.py <pgs.py>`, you can also select a phenotype by its case-sensitive
column name, for example ``--phen height``. A name supplied with ``--phen`` takes
precedence over ``--phen_index``. Missing values are represented by ``NA`` by
default; use ``--missing_char`` to specify a different value.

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
        the column name for the column with the SNP weights
    '--A1' 
        the column name for the column with the effect allele
    '--A2'
        the column name for the column with the alternative allele

The tutorial's ``direct_weights.txt`` uses LDpred column names. To read that
file, specify ``--SNP sid --beta_col ldpred_beta --A1 nt1 --A2 nt2``.
Whitespace is the default separator; use ``--sep`` for another delimiter.

Precomputed PGS file
--------------------

Use ``--pgs scores.pgs.txt`` to analyse scores that have already been computed,
together with ``--phenofile``. The :ref:`PGS output format <pgs_file>` can be
read directly. A file with only ``FID``, ``IID``, and score columns is also
accepted, but parental IDs are needed to restrict the analysis to individuals
with both parents genotyped using ``--bpg``.

The one-generation model requires a ``proband`` score column. The default
two-generation model also requires ``paternal`` and ``maternal``, or a
``parental`` column containing their sum. See :doc:`pgs` for sibling and
grandparental score columns and model options.
