Shared files across commands
============================

Use the same pedigree, sample IDs, coordinate build and allele definitions
throughout a family analysis. For example, a single file with columns
``FID IID height age`` can supply the outcome to both ``gwas.py`` and
``snipar-rdr``. Select ``--pheno height``. Keep genotyped relatives in
the pedigree even when they have no height measurement.

This page maps each installed command to its inputs and outputs.
See :doc:`input files` and :doc:`output files` for column definitions,
and :doc:`scripts` for the options available on each command.

Genotypes, families and maps
-----------------------------

* ``snipar.genotype_cli`` resolves observed genotype options for family
  commands. ``snipar.vcf`` parses sample order, sites and diploid GT
  fields for direct blocks and conversion. It also writes phased VCF.
  Plain, gzip and BGZF input can contain ``GT``, ``GT:DP`` or longer
  FORMAT fields. A single dot or a partially missing call supplies no
  dosage. A slash-separated heterozygote supplies dosage only. Additional
  fields need no preprocessing.
* ``snipar.read.bed`` handles PLINK BED, BIM and FAM. BIM has chromosome,
  ID, cM, bp, A1 and A2. FAM starts with FID and IID. ``snipar.read.bgen``
  handles phased BGEN blocks using the package BGEN decoders.
  ``snipar.markers.SNPBlock`` carries variants by samples. In GRDR a
  direct VCF block counts ALT, a phased BGEN block counts allele two, and
  a BED block counts A1. VCF conversion puts REF first. Match the
  **counted allele** before comparing dosages or effects. The GWAS and
  genotype array HDF5 table named ``bim`` has five fields (chromosome,
  ID, bp, A1, A2).
* ``snipar.tables`` reads sample lists, pedigrees, phenotypes, covariates,
  PCs and pair tables. Write IDs as strings. Use ``FID IID FATHER_ID
  MOTHER_ID`` in that order and ``0`` for a missing parent. A headerless
  pedigree uses the same order. GRDR tables identify parents by name
  (``family_id child_id mother_id father_id`` with optional ``block_id``).
  A named ``block_id`` column can also follow the four native columns.
  GRDR keeps explicit blocks. ``snipar.rdr_inputs`` groups native pedigree
  rows into families and joins traits by IID. ``snipar.pedigree`` handles
  KING inference using age and sex. For ``--keep`` use one IID per line
  or a named IID column.
* For named phenotype and covariate files use ``FID IID`` followed by
  column names. The Python readers also accept a leading ``IID`` or the
  GRDR identifier ``id``. Use ``NA`` for missing numerical values.
  The regression code and GRDR retain their respective rules for
  missing covariates and for selecting measured individuals. The binary
  PGS command uses an R reader and requires ``FID IID``.
* ``snipar.map`` parses ``--map`` as a headered ``pposition gposition``
  table (bp, cM) or PLINK rows (chromosome, marker ID, cM, bp).
  ``snipar.map_panel`` supplies and exports the bundled GRCh38 map.
  See :ref:`common_genetic_map` for the role of sex-specific maps.

Command inventory
-----------------

.. list-table::
   :widths: 23 35 42
   :header-rows: 1

   * - Command
     - Reads
     - Writes
   * - ``snipar_example_data.py``
     - Packaged example directory
     - A copy of the tutorial inputs
   * - ``snipar-maps export``
     - Bundled map and requested chromosome
     - PLINK map or headered bp and cM table
   * - ``vcf_to_genotypes.py``
     - VCF and optional sample and site filters
     - BED/BIM/FAM or phased BGEN with sample file
   * - ``ibd.py``
     - Observed genotypes, pedigree or KING, maps
     - Sibling segments, pair relatedness and optional marker
       posteriors, origins, LD scores or diagnostic matrices
   * - ``impute.py``
     - Observed genotypes, family data, sibling segments or
       posteriors where applicable, optional origins, maps and PCs
     - Parental genotype HDF5 with variant index and applicable
       transmission information
   * - ``family.py``
     - Family inputs above, including saved sharing or origin files
     - Requested IBD and imputation products, including optional
       paternal-first VCF or BGEN
   * - ``gts_matrix.py``
     - Observed genotypes and imputed parental HDF5 or a pedigree
     - Per-chromosome ``.genoarray.hdf5`` with aligned sample, genotype
       and marker metadata
   * - ``gwas.py``
     - Phenotypes, observed genotypes, pedigree or imputation,
       optional covariates, relatedness, maps and filters
     - GWAS text and/or HDF5, optional variance components
   * - ``correlate.py``
     - Multi-effect GWAS text and LD scores or reference genotypes
     - Correlation, moment and sampling covariance tables, diagnostics
       JSON and optional deletion estimates and LD scores
   * - ``family_ld.py score``, ``h2``, ``rg``
     - Family reference genotypes and pedigree or a saved reference.
       The fits read one or two sets of direct-effect GWAS results.
     - Per-chromosome NPZ reference and/or JSON fit results
   * - ``pgs.py``
     - Alleles and weights plus family genotypes, or a saved score file.
       Fits use phenotypes and optional covariates or relatedness.
     - ``.pgs.txt``, effect and covariance tables, optional robust
       design and assortative mating results
   * - ``pgs.R``
     - Saved family scores, binary phenotypes and optional covariates
     - Effect, covariance and model diagnostic tables
   * - ``simulate.py``
     - Simulation settings and optional phased BGEN founders
     - Pedigree, phenotypes, KING pairs, BED trios, sibling segments,
       optional parental data, variance components and causal effects
   * - ``snipar-rdr``
     - Family, phenotype, marker or segment files and saved designs
     - See the GRDR inventory below.

Reusable results
----------------

**Sharing and origin.** ``snipar.ibd_output`` defines sibling segment
columns and handles the pair summary. Native segments have inclusive
marker coordinates in bp. ``snipar.imputation.ibd_posterior`` and
``snipar.imputation.origin_io`` handle posterior and origin HDF5 inputs.
The latter contains evidence for assigning copies. A GRDR ``--origins``
TSV gives the selected copy on half-open intervals using ``child_id``,
``parent_id``, ``chrom``, ``start_bp``, ``end_bp`` and ``hap`` (0 or 1).
Use ``start_cm`` and ``end_cm`` for intervals in cM. The pair summary,
hard segments, posterior arrays and parental-copy intervals represent
different observations. See :doc:`rdr_ibd_tutorial` for conversion steps.

**Imputation.** ``snipar.imputation.storage`` writes parental genotype
blocks and robust transmissions. Both imputation and simulation write
a pedigree header followed by one row per person. Readers also accept
older simulations that began with the first child. ``snipar.read`` and
``snipar.read.family``
align them to observed samples and markers. ``snipar.genoarray`` writes
assembled family arrays. Keep the imputation HDF5 for downstream commands
that request ``--imp``.

**Effects and LD.** ``snipar.sumstats`` writes and reads GWAS results
and LD scores. Text GWAS output starts with ``chromosome SNP pos A1 A2
freq``. ``direct_Beta`` and ``direct_SE`` supply the direct effect and
standard error. HDF5 identifies fitted effects by ``estimate_cols``.
Use :doc:`family_ld` for robust direct-effect summaries. :doc:`correlate`
requires the effects and sampling covariances for its chosen model.
``pgs.py`` can select named weight columns from text with matching SNP
and allele columns. For :ref:`several robust scores <pgs_multiple>`,
supply several names to ``--beta_col`` or repeat ``--weights``.
The score reader and writer live in ``snipar.pgs``.
Saved scores start with ``FID IID`` and may include both parent IDs.
For :ref:`projected PCs <pgs_pc_scores>`, pass the complete robust
``.pgs.txt`` files directly to ``snipar-rdr joint12 --pc-scores``.
For :doc:`local ancestry <wfadmix>`, pass the ``scores.tsv`` from
``pgs.py --transmission score`` to ``--ancestry-proportions``.

LD scores use gzip TSV with ``CHR SNP BP L2``. Older whitespace files
with recognized column names remain readable. The NPZ cache produced by
``snipar.family_ld_reference`` holds family-specific reference statistics.
For WGS, ``snipar-rdr snp-grm --study-ld`` writes ``study_ld.tsv.gz``
with ``variant_id maf ld_score ld_mac bin``. MAF uses the full study.
The minor allele count and dosage LD score use a random panel with one
child per sampled pedigree block. A constant marker or fewer than three
calls in this panel gives an ``NA`` score.

Alternatively ``snipar-rdr snp-grm --family-ld`` writes ``family_ld.tsv.gz``
with ``variant_id maf ld_score informative_blocks bin``. Here ``NA`` means
fewer than two informative pedigree blocks. This file can be read with
``--bins`` on the same panel. The historical ``--maf-ld`` input is a separate
external annotation format. See :ref:`rdr_wgs_bins`.

GRDR files
----------

The GRDR subcommands share the family and marker readers above.
``snipar.tables`` handles named TSV records. See :doc:`rdr`,
:doc:`rdr_randomized` and :doc:`rdr_correlations` for model outputs.

* ``design`` combines the pedigree, genotyped roster, haplotype segments,
  callable mask and optional origins, HBD and sibling states in a SQLite
  design. ``sibling-hbd`` integrates sibling posteriors. ``add-hbd``
  augments a design. ``pack`` creates a separate losslessly packed copy.
  See ``snipar.rdr_ibd`` and ``snipar.rdr_sibling_hbd``.
* ``reml-grm`` builds diploid IBD and autozygosity from observed sharing.
  ``reml-prepare`` caches a measured design. ``reml``, ``joint12``,
  ``joint`` and ``fit`` use the appropriate design and trait inputs
  to produce estimates, uncertainty and diagnostics. ``balance``,
  ``mask-parents`` and ``axc`` produce design checks or exposure analyses.
* ``plan`` and ``screen`` inventory the family and phenotype design.
  ``standardize`` reads screening results, phenotypes and covariates
  and writes adjusted phenotypes and diagnostics.
* ``snp-grm`` writes a directory with ``manifest.json``, roster arrays,
  ``pedigree.tsv``, ``excluded_families.tsv`` and a pair of NumPy arrays
  per bin. K measures child genotype similarity and Q measures similarity
  of segregation deviations. Keep the directory together.
  ``snipar.rdr_snp_bundle`` validates the roster, exclusions and matrices
  for ``snp-fit``, ``snp-rhe --matrices`` and ``snp-rg``. The randomized
  fit also accepts a direct genotype stream. Joint analyses additionally
  require the matching IBD design and diploid GRM.
* ``sharing-test`` and ``report`` read fitted results and diagnostics.
  ``ibd-meta`` pools site estimates. ``snp-rg-report`` inventories
  trait pairs or exports signed estimates for review. ``snp-rg-meta``
  pools signed variance and covariance estimates using a study manifest.

When adding a command, extend the relevant format module and test a
file written by one command with its downstream reader. Keep model
eligibility, sample selection and statistical transformations in the
analysis that defines them.
