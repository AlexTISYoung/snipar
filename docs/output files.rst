.. _output_files:

============
Output files
============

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
       ``--posterior``, or automatically when inferring IBD for imputation.
   * - ``family_1.ibd.origin.hdf5``
     - Transmitted haplotype labels and phase evidence when duoHMM is run
       on genotyped parent–child pairs.
   * - ``family_genome.ibd.relatedness.tsv.gz``
     - One row per sibling pair summarizing its sharing over the chromosomes
       analyzed in this run.
   * - ``family_1.hdf5``
     - Imputed parental dosages when eligible families are analyzed with
       ``--impute``. Pass ``--imp family_@`` to GWAS or PGS.
   * - Path given to ``--parent-origin-out``
     - Offspring genotypes with haplotypes ordered paternal then maternal.
       Available for phased VCF or phased BGEN with an observed parent.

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
        The length of the segment in centi Morgans (cM)
    


.. _family_posterior_output:

IBD probabilities and relatedness
---------------------------------

In the posterior HDF5 file, ``pairs`` gives the two sibling IIDs for each
row and ``positions``, ``variant_ids`` and ``genetic_map_cm`` describe
the retained marker grid. The float32 dataset ``probabilities`` has shape
(number of pairs, number of markers, 3). Its last dimension gives the
probabilities of IBD0, IBD1 and IBD2 in that order. Under joint inference,
these are the pair marginals of the family model. Use the reported segment
calls for a mutually consistent hard assignment to multiple pairs.

The relatedness file has columns ``ID1``, ``ID2``, ``N_CHR``, ``Span_cM``,
``IBD0_cM``, ``IBD1_cM``, ``IBD2_cM``, ``PropIBD_cM`` and the analogous
five columns ending in ``_Mb``. Each state's length is its posterior
probability integrated between successive retained markers and summed over
the analyzed chromosomes. The span runs from the first to last retained
marker on each chromosome. In each unit, the proportion shared equals
``(0.5 * IBD1 + IBD2) / Span``. It is missing for a zero span. A
one-chromosome run therefore summarizes only that chromosome.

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
with eligible families. Python can read it with ``h5py`` and R with
``rhdf5``. For *n* imputed families and *L* output variants, the dosage
fields are indexed by family, then variant.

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

The :ref:`pgs.py <pgs.py>` script can be used to compute polygenic scores for genotyped individuals
along with the parental polygenic scores based on observed and/or imputed parental genotypes. 
The :ref:`pgs.py <pgs.py>` script will output a PGS file, which is a white-space delimited text
file with a header and columns ``FID``, ``IID``, ``FATHER_ID``, ``MOTHER_ID``,
``proband``, ``paternal``, and ``maternal``.
(If the PGS has been computed from parental genotypes imputed from siblings alone, it will output the imputed parental PGS,
the sum of paternal and maternal PGS values, instead of the paternal and maternal PGS values separately.)

Here, the family ID is the same as used internally by *snipar*, so that individuals who share a family
ID are full-siblings. The FATHER_ID and MOTHER_ID columns are set to NA when the parents are not genotyped. 
The proband PGS column gives the PGS value for the individual given by the IID in that 
row. The paternal and maternal PGS columns give the PGS values of the individual's father and mother respectively,
and these values can be computed from either imputed or observed parental genotypes. 

If the PGS was computed with the '--fit_sib' option, the output will include a column
named ``sibling`` for the average of the proband's siblings' PGS values.
With ``--grandpar``, grandparental score columns are also included; see
:doc:`pgs` for their names and availability. With ``--compute_controls``,
additional score files have suffixes ``.pgs.control_paternal.txt``,
``.pgs.control_maternal.txt``, and ``.pgs.control_sibling.txt``.

PGS effects
-----------
.. _pgs_effects:

The :ref:`pgs.py <pgs.py>` script can be used to compute the direct and population effects of the PGS
along with the non-transmitted coefficients (NTCs). By default, the script will fit both a one-generation
model (regression of phenotype onto proband PGS, which estimates the population effect of the PGS) 
and a two-generation model (regression of phenotype
onto proband, paternal, and maternal PGS; or proband and combined parental PGS). 

When both models are requested, they are fitted on the same individuals with
finite observations for the two-generation model after covariate preparation.
All fitted models write their estimates to one tab-separated file,
``<out>.effects.txt``, with the header ``statistic``, ``est``, ``SE``.
Coefficient names have a model prefix: ``1.proband`` is the population effect,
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

Each fitted model also writes ``<out>.<generation>.vcov.txt``, containing the
sampling variance-covariance matrix of its regression coefficients, with
coefficient names labelling rows and columns.

Direct/population PGS ratio
---------------------------
.. _pgs_ratio_files:

When both one- and two-generation models are requested (the default), read the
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
leave the ratio or its standard error as ``nan``. See :ref:`pgs_ratio` for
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
