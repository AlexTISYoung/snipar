.. _guide:

=====
Guide
=====

Introduction
------------

*snipar* (single nucleotide imputation of parents) is a Python package for inferring identity-by-descent (IBD) segments shared between siblings, imputing missing parental genotypes, and for performing
family based genome-wide association and polygenic score analyses. *snipar* provides a script for estimating the different effects estimated by family-GWAS. 
*snipar* also contains a module for simulating traits affected by assortative mating with and without indirect genetic effects. 

*snipar* can perform family-GWAS and family-PGS analyses with and without imputed parental genotypes.

*snipar* can impute missing parental genotypes for any samples who have at least one genotyped full-sibling and/or parent.

The imputation method and the family-based GWAS and polygenic score models are described in `Young et al. 2022 <https://www.nature.com/articles/s41588-022-01085-0>`_.

A method for adjusting family-PGS analyses for assortative mating is described in `Young et al. 2023 <https://www.biorxiv.org/content/10.1101/2023.07.10.548458v1>`_.

Additional family-GWAS estimators that maximize power by inclusion of samples without genotyped first-degree relatives 
and for samples with strong structure and/or admixutre (the robust estimator) are described in `Guan et al. 2025 <https://www.nature.com/articles/s41588-025-02118-0>`_.
This paper also describes the linear mixed model implemented in *snipar* for family-GWAS and PGS analyses: this 
models correlations between siblings and between other relatives using a sparse genetic relationship matrix, :ref:`GRM <GRM>`.

Installation
------------

SNIPar requires Python 3.11.5 through 3.14. Python 3.12 is a suitable choice on
Linux, Windows and macOS, including Apple Silicon. On Intel macOS, Python 3.11
and 3.12 have prebuilt dependencies.

Installing Using pip
~~~~~~~~~~~~~~~~~~~~

Create an environment for SNIPar and activate it before installing the package.

    ``conda create -n snipar python=3.12 pip``

    ``conda activate snipar``

    ``python -m pip install --upgrade pip``

    ``python -m pip install snipar``

To run the binary-trait models in ``pgs.R``, also install R and its ``lme4`` package.

    ``conda install -c conda-forge r-base r-lme4``

Installing From Source
~~~~~~~~~~~~~~~~~~~~~~

A source build requires a C++ compiler and the OpenMP runtime. Use GCC on
Linux, Microsoft C++ Build Tools on Windows, or Xcode Command Line Tools and
Homebrew's ``libomp`` on macOS. Then run this command from the directory
containing ``pyproject.toml``.

    ``python -m pip install .``

Running tests
~~~~~~~~~~~~~
To check that the code is working properly and that the C modules have been compiled, you can run the tests using this command:

    ``python -m unittest snipar.tests``

Workflow
--------
.. _workflow:

.. _family_workflow_figure:

.. figure:: snipar_flowchart.*
   :alt: Observed genotypes and family relationships feed family.py for sibling IBD or parental imputation. GWAS and PGS use observed genotypes with either the imputation file or a pedigree.
   :align: center
   :width: 100%

   SNIPar family analysis workflow. Follow the dashed arrow to analyze observed
   families directly. The imputation route also saves IBD segments and posterior
   probabilities when siblings are available. On phased data with a genotyped
   parent, add ``--parent-origin-out`` to export the child's ordered haplotypes.

Start with :ref:`observed genotypes <observed genotypes>` and a
:ref:`pedigree <pedigree>`. In this one-chromosome VCF example,
:ref:`family.py <family.py>` imputes the missing parents and
:ref:`gwas.py <gwas.py>` reads the results using the same prefix.

.. code-block:: sh

   family.py --vcf chr_@.vcf.gz --chr_range 1 --pedigree pedigree.txt \
       --map chr_@.map --impute --out family_@
   gwas.py phenotype.txt --vcf chr_@.vcf.gz --chr_range 1 \
       --imp family_@ --out gwas_@

The first command uses siblings and any genotyped parent to impute missing
parental genotypes. It infers sibling IBD automatically. The second reads
``family_1.hdf5``, including its pedigree. Use the same ``--imp family_@``
prefix when computing a family PGS. For an analysis based solely on observed
genotypes, supply the pedigree directly to GWAS or PGS. The :ref:`tutorial
<tutorial>` walks through the family workflow with bundled data. The
:ref:`simulation exercise <simulation>` compares family designs using known
simulated genotypes and effects.

Inputting multiple chromosomes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.. _multichrom:

In genotype, map and output paths, ``@`` stands for the chromosome number.
For example, ``--bed chr_@ --chr_range 1-9`` selects PLINK BED prefixes
``chr_1`` through ``chr_9``. For VCF, supply chromosome files with
``--vcf chr_@.vcf.gz`` or a single file containing several autosomes. Use an
output pattern such as ``--out family_@`` to make the chromosome-specific
filenames explicit. The genome-wide relatedness summary replaces ``@``
with ``genome``.

Choosing a sibling IBD model
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:ref:`family.py <family.py>` recognizes full siblings from their shared
parent IDs, or accepts sibling pairs from :ref:`KING <kinship>`. Supply
:ref:`age and sex <agesex>` along with KING when imputing parents or when
parent–offspring roles are needed for phasing. Choose a run according to
the genotype data and the sharing information you need.

* **Unphased BED, BGEN or VCF.** The default fits a three-state dosage
  hidden Markov model to each sibling pair. IBD0, IBD1 and IBD2 mean
  the siblings share zero, one or two parental chromosome copies.
* **Phased BGEN or VCF.** With consistent phase along the chromosome,
  SNIPar follows the offspring haplotypes. When a genotyped parent is
  available, duoHMM first labels which child haplotype the parent
  transmitted. Confident labels guide both sibling IBD and parental
  imputation. Use ``--phased-ibd`` to require usable phase,
  ``--unphased-ibd`` to select dosage IBD, or ``--no-duohmm`` to disable
  parental labeling.
* **Three or four genotyped full siblings.** Add ``--joint`` to fit one
  inheritance path for the whole sibship. This resolves contradictions
  between independently fitted pairs. For example, if A shares two
  parental copies with B and two with C, B and C must also share two.
  The model uses haplotypes and available parental labels on phased input,
  or dosages on unphased input. Joint fitting takes longer, particularly
  for four offspring with parental labels. SNIPar uses pairwise fitting
  for two siblings, sibships of more than four, and incomplete sets of
  reported sibling pairs.

The map must use the same genome build as the genotypes. With
``--map``, SNIPar interpolates at typed markers and linearly extends
the nearest terminal interval beyond each end. Without this option it
uses informative BIM cM positions when available, otherwise the bundled
GRCh38 deCODE map. For the HMM observation error, ``family.py`` estimates
a rate from informative parent–offspring genotypes or falls back to 0.001.
Set ``--p_error`` to provide a known rate. See the
:ref:`map format <family_genetic_map>` and :ref:`IBD options <ibd.py>`.

Inferring IBD and imputing parents
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use ``family.py --ibd`` for sharing alone. Add ``--posterior`` to save
per-marker probabilities in addition to hard segments and genome-wide
relatedness. Use ``family.py --impute`` to infer IBD for genotyped sibling
pairs, save their probabilities, and impute missing parents in one run.
One offspring with a genotyped parent can be imputed without sibling IBD.

For two genotyped siblings, ordinary imputation averages compatible
parental estimates over the IBD probabilities where available. With
three or more siblings it uses hard IBD states. Passing ``--joint``
carries the mutually consistent segment calls into imputation for eligible
sibships. One missing parent gives an estimate for that parent's genotype.
With both missing, the dosage estimates their mean. See the
:ref:`HDF5 field definitions <imputed_file>`.

**Reusing existing segments.** To apply IBD inferred on a high-quality
array panel to a denser set of variants on the same genome build, or to
rerun imputation on existing segments, supply the segment prefix. For a
file named ``array_1.ibd.segments.gz``, the command is

.. code-block:: sh

   family.py --vcf dense_@.vcf.gz --chr_range 1 --pedigree pedigree.txt \
       --impute --ibd-input array_@.ibd --out dense_family_@

Matching SNIPar posterior and parental-origin sidecars are picked up next
to the segments. To reuse parental-origin labels the current genotypes
must have matching ordered haplotypes. Add ``--ibd-is-king`` for KING
segments. In the older two-command workflow the corresponding option was
``impute.py --ibd PREFIX``. Both standalone commands remain available.

**Recomputing v0.0.24 results.** In one-parent pedigrees, that release
could omit a genotyped parent from the rows loaded for imputation when
the parent was recorded as a founder. The current reader includes the
typed parent explicitly. For affected families, rerun imputation from the
observed genotypes and pedigree. The command above can reuse the original
segments. To fit a new joint sharing path, run ``--impute --joint`` with
the genotypes and pedigree.

Family-based genome-wide association analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Family-based GWAS is performed by the :ref:`gwas.py <gwas.py>` script. 
This script estimates direct genetic effects and (when using designs with observed/imputed parental genotypes) and non-transmitted coefficients of the input variants — the population effects, as estimated by standard GWAS.
The phenotype specified in the :ref:`phenotype file <phenotype>`. (If multiple phenotypes are present in the :ref:`phenotype file <phenotype>`,
the phenotype to analyse can be specified by its column name using the '--phen' argument and by its column index using the '--phen_index' argument, where '--phen_index 1' corresponds to the first phenotype.)

If imputed parental genotypes are not provided, the default behaviour of the :ref:`gwas.py <gwas.py>` is to perform a meta-analysis of samples with genotyped siblings but without both parents genotyped —
using the sib-difference estimator — and samples with both parents genotyped — using the trio design. This should achieve something close to optimal power for family-GWAS
without imputed parental genotypes. However, improved power can be achieved by using designs that take advantage of
imputed parental genotypes. 

When imputed parental genotypes are provided, the default behaviour of the :ref:`gwas.py <gwas.py>` the script performs a regression of an individual's phenotype onto their genotype,
their (imputed/observed) father's genotype, and their (imputed/observed) mother's genotype. This estimates
the direct genetic effect of the variant, and the paternal and maternal non-transmitted coefficients (NTCs). See
`Young et al. 2022 <https://www.nature.com/articles/s41588-022-01085-0>`_ for more details. 

If no parental genotypes are observed, then the imputed maternal & paternal genotypes become perfectly correlated.
In this case, to overcome collinearity, gwas.py will perform a regression of an individual's phenotype onto their genotype,
and the imputed sum of their parents' genotypes. This will estimate the direct effect of the SNP, and
the average NTC. One can include the '--parsum' argument to manually enable this option.

If one wishes to model indirect genetic effects from siblings, one can use the '--fit_sib' option to add the genotype(s)
of the individual's sibling(s) to the regression. 

To improve power when imputed and/or observed parental genotypes are available, the '--impute_unrel' argument can be used to
include samples without genotyped parents/siblings through linear imputation of parental genotypes. 
This can increase the effective sample size by up to 50% when very large samples without genotyped relatives are available.
See the discussion of the unified estimator in `Guan et al. 2025 <https://www.nature.com/articles/s41588-025-02118-0>`_ for more details.
If applied to the full sample for which standard GWAS would be applied, this method will give estimates of population effects
of equivalent power to standard GWAS along with direct genetic effect estimates.

Methods with imputed parental genotypes can be susceptible to population stratification when samples are strongly structured (Fst > 0.01)
or when parents are admixed between similarly differentiated groups.
To maximize power in these cases, one can use the '--robust' argument to use the robust estimator. 
Pass the imputation prefix with ``--imp``. Phased input allows
parent-of-origin information to identify transmitted parental alleles in
one-parent families. The robust reader uses the hard-state parental estimate
when present and the count of observed parental alleles. The ordinary
posterior-weighted dosage and expected allele count have different meanings.
See :ref:`imputation output <imputed_file>` and the :ref:`tutorial <tutorial>`.
The default behaviour of the gwas.py script is also appropriate for strongly structured samples, but will
generally have reduced power compared to the robust estimator. See `Guan et al. 2025 <https://www.nature.com/articles/s41588-025-02118-0>`_ for more details 

By default the :ref:`gwas.py <gwas.py>` script estimates a variance component model that models the phenotypic correlation
between siblings after accounting for the covariates. Modelling correlations between siblings is important to ensure statistically efficient
estimates of direct genetic effects are obtained from samples with siblings. If a :ref:`GRM <GRM>` is provided, 
an additional variance component will be added that models the correlation between individuals with genetic relatedness passing a chosen threshold 
specified by the '--sparse_thresh' argument (default is 0.05). 

Note that if no imputed parental genotypes are input, a :ref:`pedigree file <pedigree>` is required. 
(A pedigree input is not needed when inputting :ref:`imputed parental genotypes <imputed_file>`.)

GWAS processes chromosome files sequentially. Within a chromosome,
``--cpus`` limits concurrent workers and ``--threads`` limits native threads
per worker. The planner takes the available memory and CPUs into account
when sizing batches. GWAS selects eligible probands and the relatives
needed to construct their genotype design. For direct VCF input,
:ref:`early site filtering and sample selection <large_vcf_filters>` reduce
unnecessary decoding when the analysis cohort is small.

The script outputs summary statistics in both gzipped :ref:`text format <sumstats_text>` and
:ref:`HDF5 format <sumstats_hdf5>`.

Family-based polygenic score analyses
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

As in previous work (e.g. Kong et al. 2018: https://www.science.org/doi/abs/10.1126/science.aan6877), parental polygenic scores can be used as 'controls'
to estimate the within-family association between phenotype and PGS, which only reflects direct genetic effects. 
In `Young et al. 2022 <https://www.nature.com/articles/s41588-022-01085-0>`_, we showed how this can be done using parental PGSs
computed from imputed parental genotypes. *snipar* provides a script, :ref:`pgs.py <pgs.py>`,
that can be used for computing and analysing PGSs using observed/imputed parental genotypes. 

The :ref:`pgs.py <pgs.py>` script takes similar inputs to the :ref:`gwas.py <gwas.py>` script. 
The main addition is that in order to compute a PGS, a :ref:`weights file <weights>` must be provided. 

By default, if no :ref:`phenotype file <phenotype>` is provided, the :ref:`pgs.py <pgs.py>` script will compute
the PGS values of all the genotyped individuals 
for whom :ref:`observed <observed genotypes>` or :ref:`imputed parental genotypes <imputed_file>` are available. 
The script will output a :ref:`PGS file <pgs_file>`, 
including the imputed/observed PGS values for each individual's parents, 
facilitating family-PGS analyses. 

If the '--fit_sib' argument is provided, the :ref:`PGS file <pgs_file>` 
will include a column corresponding to the average PGS value of the individual's sibling(s). 

To estimate the direct and population effects as well as the non-transmitted coefficients (NTCs) of the PGS on a phenotype, 
input a :ref:`phenotype file <phenotype>` to :ref:`pgs.py <pgs.py>`. 
One can first compute the PGS and write it to :ref:`file <pgs_file>`, 
and then use this as input to :ref:`pgs.py <pgs.py>` along with a :ref:`phenotype file <phenotype>`.

By default, the script fits both a one-generation model (proband PGS only) and
a two-generation model (proband and parental PGS). These models use the same
individuals with finite phenotype, required PGS, and prepared covariate values,
so their estimates can be compared directly. Use ``--gen_models 1`` or
``--gen_models 2`` to fit only one of these models.
See :ref:`covariate inputs <covariates>` for the handling of missing covariates.

The direct effect and NTCs of the PGS are estimated as fixed effects in a linear mixed model that includes
a random effect that models (residual) phenotypic correlations between siblings.
By providing a :ref:`GRM <GRM>`, correlations between other relatives can also be modelled. The population effect is estimated
from a separate regression model that includes only the proband PGS (no control for parental PGS). 
The estimates and their standard errors are output to the :ref:`table <pgs_effects>`
``<out>.effects.txt``, with columns ``statistic``, ``est``, and ``SE``, along with a separate
:ref:`file <pgs_vcov>` giving the sampling variance-covariance matrix of the regression coefficients.

When both models are fitted, the script also reports the ratio of the direct
effect to the population effect, with a standard error that accounts for the
sampling covariance between the two estimates. The ``direct_population_ratio``
row in ``<out>.effects.txt`` contains the ratio and its standard error alongside
the ``1.proband`` population and ``2.proband`` direct coefficient rows.
See :ref:`PGS ratio results <pgs_ratio>` for interpretation, including cases where the
population effect is too close to zero for a reliable ratio.

For individuals with both parents genotyped, ``--grandpar`` can add observed
or imputed grandparental scores when computing PGS. These can be used in a
three-generation model with ``--gen_models 1-3``. See :doc:`pgs` for the
required score columns and examples.

See the :ref:`simulation exercise <simulation>` for an example of how to use the :ref:`pgs.py <pgs.py>` script.
This also shows how the PGS script can be used to adjust the results of family-PGS analysis for the impact of assortative mating. 
Adjustment of imputed parental scores during score computation and adjustment
of two-generation effect estimates using ``--h2f`` are separate steps;
:doc:`pgs` explains when each is applied.

For a binary phenotype coded 0/1, use :doc:`pgs.R <pgs_binary>` with
precomputed PGSs. It fits one- and two-generation logistic mixed models with
a family random intercept and reports the ratio of their proband log-odds
coefficients. The R script requires ``lme4`` and does not compute scores from
genotypes; scores produced by ``pgs.py`` can be used as input.

Estimating correlations between effects
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The revised manuscript by Tan et al., *Family-GWAS reveals effects of
environment and mating on genetic associations* (20 November 2026), asks
how closely population effects align with direct genetic effects and how large
they are relative to one another. Figure 1 and Supplementary Table 4 report
three quantities defined in Supplementary Note §§2.1–2.3:

* The direct–population correlation measures how consistently SNPs with
  larger direct effects also have larger population effects.
* The direct–average-NTC correlation measures how direct effects covary,
  on a standardised scale, with the average non-transmitted coefficient.
* The population/direct SD ratio compares the root-mean-square magnitudes
  of population and direct effects across SNPs. A ratio of 1 means equal
  magnitudes, and a ratio above 1 means larger population effects. The
  population-on-direct regression slope is the direct–population correlation
  multiplied by this ratio.

:ref:`correlate.py <correlate.py>` takes family-GWAS :ref:`summary statistics
<sumstats_text>` and fits a single positive semidefinite signal covariance
matrix. The fit accounts for each SNP's sampling variances and covariances.
It uses the identity population effect = direct effect + average NTC to
derive all three statistics from the same effects and retained SNPs. Inverse
LD-score weighting reduces the contribution of SNPs that tag many neighbours.
The estimates describe marginal SNP effects, which can include the influence
of population stratification on population effects.

By default, a 200-block genomic jackknife refits the covariance matrix and
its precision weights after each deletion. The fit diagnostics flag estimates
at a boundary, where ordinary normal confidence intervals can be unreliable.
For a worked example with the supplied data, see the :ref:`tutorial
<correlations_tutorial>`. See :doc:`correlate` for input modes, effect scales,
and the full set of statistics.
