.. _output_files:

============
Output files
============

See :doc:`file_formats` for downstream readers and the files they accept.

We describe the output files here. Examples are produced by working through the :ref:`tutorial <tutorial>`. 

.. _family_output_files:

Files from a family analysis
----------------------------

For a chromosome 1 run of :ref:`family.py <family.py>` with
``--out family_@``, the following files connect IBD inference, imputation
and downstream analysis. The same IBD and imputation formats are used by
the standalone commands.

.. list-table::
   :header-rows: 1
   :widths: 41 59

   * - File
     - Contents and when it is written
   * - ``family_1.ibd.segments.gz``
     - Hard sharing segments for genotyped full-sibling pairs. Pass
       ``--ibd-input family_@.ibd`` to reuse them.
   * - ``family_1.ibd.posterior.hdf5``
     - Marker-level IBD probabilities. Written for sibling IBD with
       ``--posterior``, ``--family-posteriors`` or automatically when
       inferring IBD for imputation.
   * - ``family_1.ibd.origin.hdf5``
     - Transmitted haplotype labels and phase evidence when duoHMM is run
       on genotyped parent–child pairs.
   * - ``family_genome.ibd.relatedness.tsv.gz``
     - One row per sibling pair. ``PropIBD_cM`` and ``PropIBD_Mb`` give
       posterior mean sharing of physical parental homologs weighted
       by genetic and physical distance. With ``--auto-hbd`` or ``--hbd``, the table also gives :ref:`inbreeding, ancestral
       sharing and corrected sharing <family_hbd>`.
   * - ``family_1.hdf5``
     - Imputed parental dosages when eligible families are analyzed with
       ``--impute``. Pass ``--imp family_@`` to GWAS or PGS.
   * - Path given to ``--parent-origin-out``
     - Offspring genotypes with haplotypes ordered paternal then maternal.
       Available for phased VCF or phased BGEN with an observed parent.

**Which sibling file should I use?** ``ibd.py`` and ``family.py --ibd``
each write both the :ref:`pair summary <family_posterior_output>` and
:ref:`local segments <ibd_segments_file>` in one run. Use the summary to
look up overall sharing. For GRDR, the :ref:`phased BGEN or VCF workflow <rdr_ibd_inputs>`
automatically converts the local segments to the intervals needed by
``snipar-rdr design --sibling-states``. With the optional joint HBD model,
:ref:`integrate the posterior <sibling_hbd_design>` on the common mask.

IBD segments file
------------------
.. _ibd_segments_file:

Each row in this tab-delimited gzip file describes one called segment.
With ``--joint``, the pair calls for an eligible three- or four-sibling
family come from a common inheritance path. The column names follow the
file header.

    'ID1'
        Individual ID (IID) of the first sibling in pair
    'ID2'
        Individual ID (IID) of the second sibling in the pair
    'IBDType'
        The IBD type (0, 1, or 2) of the segment
    'Chr'
        The chromosome of the segment
    'start_coordinate'
        The base-pair (bp) position of the start of the segment (inclusive)
    'stop_coordinate'
        The base-pair (bp) position of the end of the segment (inclusive)
    'startSNP'
        The ID of the variant at the start of the segment
    'stopSNP'
        The ID of the variant at the end of the segment
    'length'
        Distance in centimorgans (cM) from the first to the last retained
        marker of this run of identical states. This omits the gap between
        the last marker of one state and the first marker of the next.


.. _family_posterior_output:

IBD probabilities and relatedness
---------------------------------

In the posterior HDF5 file, ``pairs`` gives the two sibling IIDs for each
row and ``positions``, ``variant_ids`` and ``genetic_map_cm`` describe
the retained marker grid. The float32 dataset ``probabilities`` has shape
(number of pairs, number of markers, 3). Its last dimension gives the
probabilities of inheriting the same physical homolog from zero, one
or two parents, in that order. Under joint inference,
these are the pair marginals of the family model. Use the reported segment
calls for a mutually consistent hard assignment to multiple pairs.

The relatedness file has columns ``ID1``, ``ID2``, ``N_CHR``, ``Span_cM``,
``IBD0_cM``, ``IBD1_cM``, ``IBD2_cM``, ``PropIBD_cM`` and the analogous
five columns ending in ``_Mb``. Physical distances use megabases
(1 Mb = 1,000,000 bp). Each state's length is its posterior
probability integrated between successive retained markers and summed over
the analyzed chromosomes. The span runs from the first to last retained
marker on each chromosome. In each unit, the proportion shared equals
``(0.5 * IBD1 + IBD2) / Span``. It is missing for a zero span. A
one-chromosome run therefore summarizes only that chromosome.

With ``--auto-hbd`` or ``--hbd``, ``hbd/sharing`` in the posterior archive
gives the posterior means of F1, F2 and R. R includes **all** matches
by descent, including those between distinct parental homologs.
Consequently ``R_cM`` can exceed ``PropIBD_cM``, even if both siblings
have zero inbreeding. The same distinction applies to Mb. For an example
and the interpretation of ``D_cM``, see :ref:`two_kinds_of_ibd`.
Use the posterior archive for ``snipar-rdr sibling-hbd`` so the estimates
are evaluated on the same intervals as the between-family sharing.

The ``quantity`` attributes distinguish ``shared_parental_homologs``
(``probabilities``), ``ancestral_copy_matches`` (``hbd/sharing``) and
``parental_homolog_dosage`` (``hbd/parental``). Earlier version-1 archives
without these attributes remain readable.

With ``--hbd --family-posteriors``, ``hbd/typed`` holds the
:ref:`parental IBD and phase probabilities <ibd_typed_parents>`
from the joint family model. Use its own ``ids`` to identify the
family. The marker probabilities supplement the separate origin file.

.. _family_origin_output:

Parent-of-origin labels and haplotypes
--------------------------------------

The origin HDF5 file records directed (parent IID, child IID) rows in
``pairs``, together with ``positions`` and ``variant_ids``. For each
duo and marker, ``origin`` gives the child's haplotype slot inherited from
the listed parent. ``parent_copy`` gives the transmitted haplotype slot
in that parent. Slots are indexed 0 and 1 and an unresolved label is -1.
The file includes phase evidence so the imputer can check haplotype order
when reusing labels. Its marker grid precedes the sibling IBD filters.

To use the ordered haplotypes in another program, request
``--parent-origin-out`` in VCF, gzipped VCF, or BGEN format. Each exported sample is an offspring
with at least one genotyped parent. The first allele is paternal and the
second maternal. An unresolved or conflicting heterozygous call is
missing. A fully called homozygote can be exported in either orientation.

imputed parental genotypes file 
--------------------------------
.. _imputed_file:

Parental imputation writes one HDF5 file for each analyzed chromosome
with eligible families. The default floating-point matrices can be read with
Python ``h5py`` and R ``rhdf5``. For *n* imputed families and *L* output variants, the dosage
fields are indexed by family, then variant.

.. _parental_genotype_storage:

Parental genotype storage
~~~~~~~~~~~~~~~~~~~~~~~~~

The default ``--imputation-encoding float`` writes tiled HDF5 matrices with
gzip level 1. To trade storage for full-scan speed on a fast local disk, use
``--output-compression none``. The ``lzf`` option is available for readers
with the LZF filter. ``--output-compression-opts`` sets the gzip level (0–9).
Existing imputation files remain readable. For files with at least 4,096
variants, SNIPar also builds a sorted SNP-ID index when memory and marker
metadata permit. It speeds up matching a short list of scoring variants.

For smaller files, add ``--imputation-encoding allele-count``. For example,
if one parental allele is known to carry the counted allele and the other
is unobserved, the missing parent's estimated dosage is :math:`1+f_j`,
where :math:`f_j` is the counted allele's frequency at marker :math:`j`.
If both parents are missing and three of their four alleles have been
identified, with :math:`a` counted alleles among the three, the estimated
mean parental dosage is :math:`(a+f_j)/2`. A four-bit code can represent
either expression using a frequency shared by every family at that marker.

The writer uses a code only when its decoded value has **exactly the same
stored bits** as the original estimate. Some unphased imputations, IBD
posterior averages, backup estimates, and estimates using family-specific
PC-adjusted frequencies need a literal floating-point value. Each family
and marker can store one of these exceptions. An entire tile can use
literal values when most entries need them. A hard-state dosage can also
refer to the ordinary dosage at the same family and marker when their
stored bits match. Hard-state and expected allele counts remain separate
fields. For robust analyses, use the observed count field to determine
how many parental alleles were observed. A storage code identifies a
numeric value and can agree with more than one transmission history.

Both formats use the same ``--imp`` prefix in ``gwas.py`` and ``pgs.py``.
For custom analyses of either layout, select rows and columns in Python:

.. code-block:: python

   import h5py
   from snipar.read.family import imputed_matrix_shape, read_imputed_matrix

   with h5py.File("chr_1.hdf5") as parents:
       dosage = parents["imputed_par_gts"]
       print(imputed_matrix_shape(dosage))
       panel = read_imputed_matrix(dosage, rows=[0, 2], variants=slice(0, 100))

Older SNIPar releases and tools that directly slice a numerical HDF5 dataset
need the default float layout. The allele-count layout stores a group under
each dosage name. Its ``encoding`` attribute is ``snipar-allele-count-v1``.
The group records the logical shape, dtype, and scale. The ``frequency``
dataset is shared between dosage fields. In ``codes``, each byte stores two
families at the same marker, with the even zero-based row in the low nibble.
For production files the scale is one. Multiply the following values by two
for simulation output that stores the sum of both parents' genotypes.

.. list-table::
   :header-rows: 1

   * - Code
     - Decoded dosage
   * - 0–4
     - :math:`c/2` for code :math:`c`
   * - 5–8
     - :math:`(c-5+f_j)/2`
   * - 9–11
     - :math:`(c-9)/2+f_j`
   * - 12
     - :math:`2f_j`
   * - 13
     - Missing (NaN)
   * - 14
     - Same value in the referenced dosage field
   * - 15
     - Original value in the indexed ``literals`` dataset

Storage benchmarks
^^^^^^^^^^^^^^^^^^

The table gives complete imputation file sizes in decimal MB, including
four family-by-marker fields, identifiers, pedigree, and marker metadata.
Both runs reused fixed IBD segments, posterior probabilities and parent-of-origin
calls so that every writer received the same imputation results.

.. list-table::
   :header-rows: 1

   * - Input
     - Previous uncompressed file
     - Gzip float
     - Gzip allele-count
     - Ordinary dosages stored as a formula or missing code
   * - Tutorial, 2,000 families × 1,000 markers
     - 17.02 MB
     - 3.24 MB
     - 0.99 MB
     - 99.77%
   * - Chromosome 9, 64 families × 12,000 markers
     - 8.08 MB
     - 1.32 MB
     - 1.01 MB
     - 88.54%

The chromosome 9 benchmark used two-offspring families simulated from
1000 Genomes European founder haplotypes, one genotyped parent, and a
statistical-phasing switch rate of 0.01 per cM before duoHMM. All four
fields decoded bit for bit, including missing values. On a local arm64 Mac,
reading ordinary dosages in 256-marker batches from a warm filesystem cache
took 17.7 ms for gzip floats and 15.6 ms for allele counts in the tutorial.
On chromosome 9 the same scan took 6.9 ms and 23.9 ms, respectively
(medians of five runs). The benchmark driver
``benchmarks/profile_imputation_storage.py`` accepts files from the same
analysis and checks exact recovery before timing full scans and sparse reads.

With two family-level PCs derived from tutorial genotypes at 64 markers,
74.0% of ordinary dosages required a literal at the stored precision. The
remaining exact matches and the ability to copy 98.9% of hard-state dosages
still reduced the complete file from 5.89 MB (gzip floats) to 3.40 MB
(allele-count encoding). All four fields matched exactly.

In a whole-chromosome benchmark with 594 observed 1000 Genomes families
and 36,569 SNPs on chromosome 22, the complete file used **15.20 MB** with
gzip floats and **6.52 MB** with allele counts. Reading ordinary dosages for
24 families at 256 scattered SNPs took 58 and 30 ms, respectively. A full
scan took 109 and 174 ms. In a second benchmark with 2,048 simulated
two-child families and 24,000 chromosome 9 SNPs, the files used **59.41 MB**
and **36.79 MB**. See the
`whole-chromosome storage benchmark <https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/benchmarks/IMPUTATION_STORAGE.rst>`_
for cohort construction, timings and reproduction commands.

Imputation fields
~~~~~~~~~~~~~~~~~

    'imputed_par_gts'
        [n x L] Ordinary parental dosage. This estimates the missing parent's
        allele count when one parent is missing or the mean of the two
        parental counts when both are missing. For two siblings, ordinary
        imputation can average over compatible IBD states using their
        marginal probabilities.

    'num_observed_parental_alleles'
        [n x L] Count of parental alleles observed under the hard-state
        imputation. Robust GWAS uses this count.

    'robust_imputed_par_gts'
        [n x L] Hard-state parental dosage retained when IBD posteriors
        are supplied. Robust GWAS reads this field when present. In a
        hard-call-only imputation the hard dosage is in ``imputed_par_gts``.

    'robust_transmissions'
        Phased imputation with parental-origin inference stores the
        flank-only duoHMM calls used in robust GWAS. The datasets
        ``ids`` and ``parent_ids`` identify each offspring and typed parent.
        Each row of ``packed`` contains four variants per byte in BIM order,
        starting at the least significant two bits. Values 0 and 1 give
        the transmitted first-allele count. Value 2 denotes a missing call.
        A missing group identifies a file without these transmissions.

    'num_expected_observed_parental_alleles'
        [n x L] Expected observed allele count when posteriors are supplied.
        It can be fractional where two-sibling posterior averaging succeeds.

    'posterior_num_sibships'
        [L] Number of successful two-sibling posterior imputations at each
        variant, written when posteriors are supplied.

    'pos'
        [L] vector of base pair (bp) position of variants (in the order of appearance in genotypes)

    'families'
        [n] vector of family (sibship) ids of the imputed parents (in the order of appearance in genotypes); these are used internally by *snipar* and are distinct from FIDs in input files

    'parental_status'
        [n x 3] Indicator columns ``has_father``, ``has_mother`` and ``single_parent`` in the order of the ``families`` rows.

    'sib_ratio_backup'
        [L] vector giving the ratio of backup imputation (not using IBD information) among families with 2 or more genotyped siblings for each variant.

    'parent_ratio_backup'
        [L] vector giving the ratio of backup imputation among parent-offspring imputations for each variant.

    'mendelian_error_ratio'
        [L] vector giving ratio of mendelian errors among parent-offspring pairs for each variant

    'estimated_genotyping_error'
        [L] estimated genotyping error rate for each variant 

    'ratio_ibd0'
        [L] vector giving the fraction of sibships with an observed IBD0 pair

    'bim_columns'
        [k] vector giving the column names of the 'bim' file (table containing information similar to a PLINK .bim file)

    'bim_values'
        [L x k] matrix of variant-level information (see 'bim_columns')

    'pedigree'
        pedigree with columns family ID, individual ID, father ID, mother ID, has_father, has_mother. 
        the family ID here corresponds to the family ID in the 'families' dataset, which 
        indexes the rows of 'imputed_par_gts'. 'has_father' and 'has_mother' denotes whether a genotyped father
        or genotyped mother (respectively) was used in the imputation

    'non_duplicates'
        [L] vector of indexes of the unique snps; imputation is restricted to these SNPs

    'standard_f'
        Whether the allele frequencies are just population average instead of MAFs estimated using PCs

    'MAF_*'
        info about the MAF estimator if MAF estimator is used.
    

text summary statistics
-----------------------
.. _sumstats_text:

By default :ref:`gwas.py <gwas.py>` writes one whitespace-delimited,
gzipped summary statistics file per chromosome. The rows follow the
observed genotype input used for the analysis. Records removed during VCF
preparation are absent. Variants retained in the input can still have
``nan`` estimates, for example after a GWAS allele-frequency or missingness
filter, or when the data cannot identify an effect at that SNP.

For a model with proband, maternal and paternal genotypes the columns include

    'chromosome'
        The chromosome of the variant
    'SNP'
        The ID of the variant
    'pos'
        The base-pair (bp) position of the variant
    'A1'
        The effect allele
    'A2'
        The alternative allele
    'freq'
        The frequency of the 'A1' effect allele
    'direct_N'
        The effective sample size for estimation of the direct effect
    'direct_Beta'
        The estimated direct effect
    'direct_SE'
        The standard error of the direct effect estimate
    'direct_Z'
        The Z-score of the direct effect estimate
    'direct_log10_P'
        The negative log10 P-value for a non-zero direct effect

Parental-effect columns are present when the GWAS model estimates them.
Sibling-difference and robust GWAS report the direct effect only.
For the default GWAS with phased observed genotypes, ``direct_Beta`` and
``direct_SE`` combine the informative family regressions at that SNP. In a one-parent
sibship the joint regression estimates one DGE shared by the two parental
sides. ``direct_N`` is an effective sample size derived from the standard
error. The chromosome log gives the number of offspring assigned to each
design before marker-specific missingness and transmission checks.

    'paternal_N'
        The effective sample size for estimation of the paternal non-transmitted coefficient (NTC)
    'paternal_Beta'
        The estimated paternal NTC
    'paternal_SE'
        The standard error of the paternal NTC estimate
    'paternal_Z'
        The Z-score of the paternal NTC estimate
    'paternal_log10_P'
        The negative log10 P-value for a non-zero paternal NTC
    'maternal_N'
        The effective sample size for estimation of the maternal non-transmitted coefficient (NTC)
    'maternal_Beta'
        The estimated maternal NTC
    'maternal_SE'
        The standard error of the maternal NTC estimate
    'maternal_Z'
        The Z-score of the maternal NTC estimate
    'maternal_log10_P'
        The negative log10 P-value for a non-zero maternal NTC
    'avg_NTC_N'
        The effective sample size for estimation of the average non-transmitted coefficient (NTC): average of maternal and paternal NTCs
    'avg_NTC_Beta'
        The estimated average NTC
    'avg_NTC_SE'
        The standard error of the average NTC estimate
    'avg_NTC_Z'
        The Z-score of the average NTC estimate
    'avg_NTC_log10_P'
        The negative log10 P-value for a non-zero average NTC
    'population_N'
        The effective sample size for estimation of the population effect: sum of direct effect and average NTC
    'population_Beta'
        The estimated population effect
    'population_SE'
        The standard error of the population effect estimate
    'population_Z'
        The Z-score of the population effect estimate
    'population_log10_P'
        The negative log10 P-value for a non-zero population effect
    'r_direct_avg_NTC'
        The sampling correlation between the direct effect and average NTC estimates
    'r_direct_population'
        The sampling correlation between the direct effect and population effect estimates
    'r_paternal_maternal'
        The sampling correlation between paternal and maternal NTC estimates

Note that, if using parental genotypes imputed from siblings (without any observed parents),
then separate maternal and paternal NTCs cannot be estimated, so only the average NTC will appear 
in the summary statistics output. Also, if '--fit_sib' is used to include an indirect effect from siblings,
this will be included in the output. 

HDF5 summary statistics 
------------------------
.. _sumstats_hdf5:

The :ref:`gwas.py <gwas.py>` script outputs one HDF5 file per chromosome containing the summary statistics for variants in the input. 
This is to allow for easier access, compared to the text file, of the parameter vector estimate along with its sampling variance-covariance matrix for each SNP. 
Variants that have been filtered out (by having an MAF below the threshold, too much missingness, or missing IBD/genetic map information)
will appear but the summary statistics will be 'nan'. For a chromosome with L variants, the HDF5 file contains the following datasets: 

    'bim'
        [L x 5] matrix of variant level information with columns: chromosome, SNP ID, base-pair (bp) position, Allele 1, Allele 2
    'estimate'
        [L x k] matrix of effect estimates for each SNP. The effects estimated depend on the model.
    'estimate_cols'
        [k] vector giving the names of the effects estimated for each SNP (corresponding to columns of 'estimate' dataset)
    'estimate_covariance'
        [L x k x k] array giving the [k x k] sampling variance-covariance matrix for the effect estimates for each SNP
    'estimate_ses'
        [L x k] matrix giving the standard errors for each effect estimate for each SNP
    'freqs'
        [L] vector giving the estimated allele frequencies (of allele 1) for each SNP
    'sigma0'
        scalar giving the MLE of the first residual variance from the linear-mixed model
    'sigma1'
        scalar giving the MLE of the second residual variance from the linear-mixed model

If neither '--no_sib_var' or '--no_grm_var' is used, then 'sigma0' is the residual variance of the sib component and 
'sigma1' is the residual variance of the GRM component. If either flag is provided, only 'sigma0' will be present and will be
the residual variance of the remaining component.

PGS file
--------
.. _pgs_file: 

``pgs.py`` writes ``<out>.pgs.txt`` for a single score.
For :ref:`multiple robust scores <pgs_multiple>` it writes one
``<out>.<name>.pgs.txt`` per score. With one weights table, ``<name>``
is the selected weight column. With separate files, SNIPar uses the
filename after removing the directory, an optional ``.gz`` suffix and
one of ``.weights.txt``, ``.weights.tsv``, ``.weights``, ``.txt`` or
``.tsv``. For example, ``PC1.weights.txt`` gives ``<out>.PC1.pgs.txt``.
A phenotype fit uses the same prefix for each score's regression output.

Each file is a space-delimited table. The first four fields are
``FID IID FATHER_ID MOTHER_ID``. ``IID`` identifies the proband, and
an ungenotyped parent's ID is written as ``NA``.

* **Observed-only robust scores.** The diploid columns are ``proband``,
  ``sibship``, ``paternal`` and ``maternal``. ``sibship`` averages the genotyped
  full siblings, including the proband, when at least two have scores.
  Parental scores are observed diploid scores. With phased genotypes or
  an ordered haplotype export, ``paternal_haplotype`` and ``maternal_haplotype``
  give the scores for the alleles transmitted to the child. Missing scores
  appear as ``NA``. Keep the parental ID columns when reusing this file.
* **Robust columns for GRDR.** ``shared_proband``, ``shared_paternal`` and
  ``shared_maternal`` use the same markers within a nuclear family. For
  phased scores the file also includes ``shared_paternal_haplotype`` and
  ``shared_maternal_haplotype``. The ordinary PGS fit uses the original
  score columns. Keep both sets for :ref:`PC adjustment <rdr_pc_scores>`.
* **Marker coverage.** ``shared_n`` counts retained markers out of
  ``shared_total`` nonzero weights. ``shared_mass`` is the retained fraction
  of the sum of :math:`2p(1-p)b^2` when the weights include ``A1_FREQ``
  (``shared_metric`` is ``loading``), or of :math:`b^2` otherwise
  (``shared_metric`` is ``weight``).
* **Generation-model scores.** ``proband``, ``paternal`` and ``maternal`` give
  the offspring and separate observed or imputed parental scores. When only
  the sum is available, ``parental`` gives the combined score. ``--fit_sib``
  adds ``sibling``, the mean for siblings *excluding* the proband.
  ``--grandpar`` adds grandparental columns. ``--compute_controls`` with
  imputation also produces ``.pgs.control_paternal.txt``,
  ``.pgs.control_maternal.txt`` and ``.pgs.control_sibling.txt``.

PGS effects
-----------
.. _pgs_effects:

``<out>.effects.txt`` is tab-separated with columns ``statistic``, ``est``
and ``SE``. Missing estimates and standard errors are written as ``NA``.

For the default observed-only :ref:`robust analysis <robust_pgs_designs>`,
``robust.direct`` is the combined direct effect across identifiable family
designs. ``robust.paternal_ntc`` and ``robust.maternal_ntc`` are the parental
non-transmitted coefficients from trios. They are missing when the trio
design cannot be fitted. Additional rows give the individual fits, for
example ``robust.siblings.proband`` and ``robust.paternal_duo.paternal_haplotype``.

``<out>.robust.designs.txt`` lists ``design``, ``n``, ``status`` and
``meta_weight`` for each candidate design. ``n`` counts offspring with
complete data for that design. A status of ``ok`` identifies a fitted
design. A skipped design has a missing weight. ``<out>.robust.vcov.txt``
gives the sampling covariance between the direct estimates of the fitted
designs, with their names as row and column labels.

For the generation models, ``1.proband`` is the population effect,
``2.proband`` is the direct effect, and ``2.paternal`` and ``2.maternal`` are
the parental NTCs. With ``--parsum``, ``2.parental`` gives the combined parental
score coefficient. Intercepts and covariates use the same ``MODEL.TERM`` naming
convention. ``--gen_models`` selects which models are included; a requested
three-generation model contributes rows beginning with ``3.`` to the same file.
When models 1 and 2 are fitted together, ``direct_population_ratio`` is an
additional row with the direct/population coefficient ratio and its standard
error. Separate per-model effect and ratio estimate files are not written.

PGS effects sampling covariance
-------------------------------
.. _pgs_vcov:

Each fitted generation model also writes ``<out>.<generation>.vcov.txt``, containing the
sampling variance-covariance matrix of its regression coefficients, with
coefficient names labelling rows and columns.

Direct/population PGS ratio
---------------------------
.. _pgs_ratio_files:

When both one- and two-generation models are fitted, read the
``direct_population_ratio`` row of ``<out>.effects.txt``. Its ``est`` is
``2.proband`` divided by ``1.proband``, and ``SE`` accounts for covariance
between those estimates. The rows of ``<out>.1_2.cross_vcov.txt`` are
one-generation coefficients and the columns are two-generation coefficients.
The entry at row ``proband`` and column ``proband`` gives the covariance
between the population and direct estimates. The corresponding entries
of the two per-model covariance files give their individual variances.

Check the ratio status printed in the terminal before interpreting the ratio. A
``weak_denominator`` means the population effect is too close to zero for
the usual ratio approximation to be reliable; other diagnostic statuses can
leave the ratio or its standard error missing in the table. See :ref:`pgs_ratio` for
the output columns, statuses, and the standard-error calculation.

Assortative-mating-adjusted PGS effects
---------------------------------------

When ``--h2f`` is supplied and the two-generation model is fitted, the
``<out>.effects.txt`` table also contains the adjusted estimates and
standard errors in rows beginning with ``am_adj.``, such as ``am_adj.delta``
and ``am_adj.rho``. The model-prefixed coefficient rows and
``direct_population_ratio`` row retain the unadjusted model results.
No separate adjusted-estimate file is written. See :doc:`pgs` and the :ref:`simulation exercise
<simulation>` for the required inputs and interpretation.

Correlations between effects
-----------------------------

Start with ``<out>_corrs.txt`` for estimates and ``<out>_diagnostics.json``
for the SNP count, input mode, and fit warnings. The table has columns
``correlation`` (the statistic name), ``est``, and ``SE``. The first eight
rows give two correlations, two regression slopes, three variances and the
direct/population variance ratio. The remaining nine rows give three pairwise
covariances and six directed standard deviation ratios. The revised
manuscript's population/direct magnitude ratio is
``sqrt_var_ratio_population_direct``.

``<out>_moments.tsv`` lists each distinct fitted variance and covariance for
the input effects and for direct, average NTC and population effects. Its
columns are ``moment``, ``est`` and ``SE``. ``<out>_sampling_covariance.tsv`` is
a single square matrix covering the estimates in both the results table and
the moments table. The diagonal gives their jackknife sampling variances and
the off-diagonal entries give their sampling covariances.

With ``--save_delete``, ``<out>_delete.txt`` contains one row per omitted
block. Each row starts with the ``block`` label, followed by the 17
statistics in ``<out>_corrs.txt`` order and the fitted input moments
(``moment_<name>``). Use ``--common-weight`` to include
raw input moments (``common_weight_moment_<name>``) in the moments table,
the sampling covariance matrix and, if requested, the deletion table.
See :ref:`correlation_outputs` for worked examples and interpretation of
``NA`` values.

Binary-outcome PGS results
--------------------------

The :ref:`pgs.R <pgs.R>` script uses the same main output suffixes for its
one- and two-generation logistic mixed models. Its single tab-separated
``<out>.effects.txt`` table has columns ``statistic``, ``est``, and ``SE``.
``1.proband`` and ``2.proband`` are on the log-odds scale, and the
``direct_population_ratio`` row is calculated from those coefficients.

The effect standard errors and covariance files use a family-cluster
sandwich calculation. The R script prints each model's family
random-intercept variance and SE and saves them with sample counts and fit
diagnostics in ``<out>.model_info.tsv``.
See :ref:`binary_pgs_outputs` for the complete output reference.
