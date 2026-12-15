.. _guide:

=====
Guide
=====

See :doc:`file_formats` to check which outputs can be reused as inputs in the next analysis.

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
and for samples with strong structure and/or admixture (the robust estimator) are described in `Guan et al. 2025 <https://www.nature.com/articles/s41588-025-02118-0>`_.
This paper also describes the linear mixed model implemented in *snipar* for family-GWAS and PGS analyses: this 
models correlations between siblings and between other relatives using a sparse genetic relationship matrix, :ref:`GRM <GRM>`.

.. _installation:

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
   :alt: A compares FGWAS and FPGS estimators. B shows phased BGEN or VCF for IBD, marker GRDR, joint SNP–IBD estimation and the family LD analysis of robust FGWAS summary statistics.
   :align: center
   :width: 100%

   **A** Read across the row for your genotype inputs to see the
   :ref:`default FGWAS and FPGS estimators <family_estimator_choice>`.
   **B** Follow either genotype input for an individual-level analysis
   or use the FGWAS results from A with a within-family LD reference.
   The central box combines measured SNPs and residual IBD.

.. _family_variance_routes:

**Which inputs do I need for heritability and genetic correlation?**

* **IBD alone.** :ref:`Start with phased BGEN or VCF <rdr_ibd_inputs>`.
  SNIPar supplies local sibling sharing. The chromosome script prepares
  VCF for duoHMM and hap-IBD. Both inputs enter ``snipar-rdr design``.
  Use ``joint12`` for total heritability. For GRCh38 the default map
  is bundled. See :doc:`reference panels, crossover maps and the
  optional IBD and HBD model <ibd_hbd>`.
* **SNPs alone.** Use ``snp-grm`` with BED, :ref:`phased BGEN
  <rdr_phased_bgen>` or VCF. Reuse the matrices for :doc:`SNP
  heritability <rdr_snp>` or :doc:`genetic correlation <rdr_correlations>`.
* **SNPs and IBD jointly.** In the :doc:`worked example <rdr_joint_tutorial>`
  add ``--design design.sqlite --grm diploid.npz`` to ``snp-fit``.
  For trait pairs, ``snp-rg`` accepts the same inputs and a target such
  as ``snp_sum`` or ``total``. For single-trait analyses ``snp-rhe``
  can :doc:`stream genotypes or reuse saved matrices <rdr_randomized>`.
* **FGWAS summary statistics.** Use direct-effect estimates and SEs
  from robust observed-family FGWAS. Build a matched reference with
  ``family_ld.py score`` from genotyped relatives or reuse its cache.
  The :doc:`two-trait tutorial <family_ld_tutorial>` shows how to run
  ``family_ld.py h2`` and ``family_ld.py rg``.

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
genotypes, give GWAS or PGS either the pedigree or the
:ref:`KING relationships and age/sex files <observed_king_input>`. The :ref:`tutorial
<tutorial>` walks through the family workflow with bundled data. The
:ref:`simulation exercise <simulation>` compares family designs using known
simulated genotypes and effects.

.. _family_estimator_choice:

Choosing an FGWAS or FPGS estimator
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For family GWAS (FGWAS), give :ref:`gwas.py <gwas.py>` a phenotype.
For family polygenic score analysis (FPGS), give :ref:`pgs.py <pgs.py>`
SNP weights to calculate scores and ``--phenofile`` to fit a quantitative
outcome. Omit the phenotype to save scores for later. For a binary
outcome see :doc:`pgs_binary`.

**Observed genotypes only.** With PLINK BED, unphased BGEN or VCF, or a
mixture of phased and unphased chromosomes, the default FGWAS combines
trio and sibling-difference estimates. Robust FPGS uses the corresponding
trio and sibling score designs. A child with one genotyped parent can
contribute through a genotyped full sibling.

With all selected chromosomes phased, both commands can also use a
parent–offspring duo with no genotyped sibling. In a one-parent sibship,
**FGWAS** can combine the typed parent's transmission with the sibling
difference on the untyped side at the same SNP. **FPGS** assigns the
child to the father–offspring or mother–offspring design and uses that
parent's transmitted score. See the :ref:`FGWAS example <tutorial_observed_gwas>`
and :ref:`FPGS designs <robust_pgs_designs>`.

**With imputed parents.** Adding ``--imp`` changes both defaults.
FGWAS fits the Young et al. regression on offspring and parental
genotypes. FPGS fits one- and two-generation models on the same people
to estimate population and direct PGS effects and their ratio.

.. list-table:: FGWAS and FPGS options by family design
   :class: estimator-options
   :header-rows: 1
   :widths: 16 30 54

   * - Command
     - Option
     - When to use it
   * - ``gwas.py``
     - ``--trios-sibs``
     - Use the trio and sibling-difference estimator on phased observed data.
   * - ``gwas.py``
     - ``--sib_diff``
     - Use only differences between genotyped full siblings.
   * - ``gwas.py``
     - ``--impute_unrel``
     - Include people with no genotyped first-degree relative using the unified estimator.
   * - ``gwas.py``
     - ``--robust`` with ``--imp``
     - Use within-family contrasts, including transmissions and parental genotypes that can be recovered from the family.
   * - ``gwas.py``
     - ``--hybrid``
     - Combine phased contrasts with :ref:`selective imputation in sibships of three or more <hybrid_gwas>`. Supply the full pedigree and selective ``--imp`` files.
   * - ``pgs.py``
     - ``--gen_models 1-2``
     - Compare population and direct effects using observed scores when parental scores are available.
   * - ``pgs.py``
     - ``--robust`` with ``--imp``
     - Use observed family scores. The imputation file supplies pedigree information. Duos require resolved haplotype scores.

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

* **Related parents.** The GRDR workflow automatically checks for long
  homozygous tracts and additional sharing between siblings. Select
  ``--auto-hbd`` in standalone inference to do the same. Use ``--hbd`` to
  fit the general model throughout. The :doc:`worked example <ibd_hbd>`
  explains how to read both types of sharing.
* **A genotyped father or mother.** Phased inference uses
  :ref:`sex-specific maps <ibd_sex_maps>` by default on GRCh38. Haplotype order in
  the input can change along the chromosome.

**Working with a few families?** Supply frequencies and LD weights
from a larger, ancestry-matched sample of unrelated people with
``--ibd-reference``. SNIPar can :ref:`prepare both from genotypes
<ibd_reference_panel>`. Estimating them in just a few families can
severely underestimate sharing, particularly with unphased genotypes.
The warning uses the number of full-sib groups in each caller batch.

The map must use the same genome build as the genotypes. With
``--map``, SNIPar interpolates at typed markers and linearly extends
the nearest terminal interval beyond each end. Without this option it
uses informative BIM cM positions when available, otherwise the bundled
GRCh38 deCODE map with a warning. Supply a pair of :ref:`custom crossover
maps <ibd_transition_maps>` to change the transition probabilities, or
use ``--sex-averaged`` to use the common map for both transmissions.
For the HMM observation error, ``family.py`` estimates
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
On phased data with a genotyped parent, ``--parent-origin-out`` exports
ordered haplotypes for reuse with ``pgs.py --parent-origin``.

To measure sharing by **parental transmission**, use ``PropIBD_cM`` or
``PropIBD_Mb`` in the :ref:`pair summary <family_posterior_output>`.
When the parents are related, :ref:`ancestral sharing <two_kinds_of_ibd>`
can be higher. Run ``--auto-hbd`` or ``--hbd`` for ``R_cM`` and ``R_Mb``.
The :ref:`GRDR workflow <rdr_ibd_inputs>` uses the marker-level posteriors
of ancestral sharing and autozygosity on the common callable mask.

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

Use :ref:`gwas.py <gwas.py>` to estimate direct genetic effects. The
regression with parental genotypes also estimates non-transmitted
coefficients. Select a trait in the :ref:`phenotype file <phenotype>`
by column name (``--pheno`` or ``--phen``) or index (``--phen_index``, starting at 1).

Without an imputation file, the genotype phase determines the default GWAS.
When all selected inputs are consistently phased VCF or BGEN, GWAS estimates
the direct effect using trios, siblings and parent–offspring duos. It fits
parent-specific contrasts jointly in one-parent sibships. With BED, unphased
genotypes, or a mix of phased and unphased chromosomes, GWAS combines
trio estimates with sibling-difference estimates across all selected
chromosomes. Use ``--trios-sibs`` to request this latter design explicitly
on phased data. An explicit ``--robust`` requests the transmission model
and requires phased inputs throughout an observed-only analysis.

.. _hybrid_gwas:

Selective imputation for larger sibships
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a phased direct-effect GWAS, you can reserve sibling IBD inference and
parental imputation for families with **three or more genotyped full siblings**.
With two siblings, observing both copies of a missing parent gives a 1:1
split. With three or more siblings, unequal transmission counts can reveal a
parent's genotype even when the mean transmitted allele differs from the
parental midpoint. The imputation-based estimator can use that information.

.. code-block:: sh

   family.py --bgen chr_@ --chr_range 9 --pedigree pedigree.txt --map map_@.txt \
       --impute --min-sibship-size 3 --out large_@
   gwas.py phenotype.txt --bgen chr_@ --chr_range 9 --pedigree pedigree.txt \
       --map map_@.txt --hybrid --imp large_@ --out hybrid_@

Supply the same phased genotypes and full pedigree to both commands. You can
replace ``--bgen chr_@`` with ``--vcf chr_@.vcf.gz``, or replace the pedigree
with ``--king king.kin0 --agesex agesex.txt``. Count siblings from the
genotyped offspring on each chromosome, including siblings without phenotypes.
Full siblings are identified by their shared paternal and maternal IDs.
These IDs can identify parents who have no genotype.
The GWAS phenotype and ``--keep`` determine which offspring contribute outcomes.
Sibling pairs, complete trios and isolated parent–offspring duos can contribute
through the phased contrasts. In one-parent pairs, duoHMM still infers the
typed parent's transmissions. Larger sibships with missing parents use the
imputation-based robust contrasts. GWAS fits the null model on the combined
sample and reports a single ``direct_Beta`` and ``direct_SE`` per variant.
If a marker has no allele-compatible imputed genotypes, eligible phased
families can still contribute. A chromosome with no eligible larger sibships
gets an empty parental HDF5 file and uses the phased estimator throughout.
The selective parental files can be reused for additional phenotypes.

To compare against full imputation, omit ``--min-sibship-size 3`` in the first
command and write to a different prefix. Run ``gwas.py --robust --imp`` with
that prefix and the same observed genotypes, phenotype, map, QC and covariance
settings.

When imputed parental genotypes are provided, the default GWAS regresses an individual's phenotype onto their genotype,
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
The ``--robust`` estimator combines within-family estimates of the direct
genetic effect (DGE). With phased VCF or BGEN and no ``--imp``, GWAS uses
the following family contrasts.

#. **Both parents genotyped.** Fit the offspring genotype conditional on the two parental genotypes.
#. **One parent and at least one full sibling genotyped.** When parental origin is known in the proband and at least one typed sibling, fit a joint regression with a common per-allele DGE. On the typed parent's side, the contrast is the transmitted allele minus half the parental dosage. On the untyped parent's side, it is the offspring's other allele minus the mean of that allele across origin-called siblings, including the offspring. Adjust for the typed parent's dosage and the sibship mean on the untyped side. A typed sibling can contribute to this mean without a phenotype or outside the ``--keep`` list.
#. **A full sibling and neither parent genotyped.** Fit the offspring genotype conditional on the mean genotype of the typed sibship.
#. **Exactly one parent genotyped and no typed full sibling.** Fit the allele transmitted by the typed parent conditional on that parent's genotype. Fit father–offspring and mother–offspring duos separately.

At SNPs with insufficient origin calls for the joint fit, a proband in a
one-parent sibship can still contribute an ordinary sibling contrast, a
typed-parent transmission contrast, or both. When estimates use the same
offspring their covariance includes that person's residual variance, as
well as any shared family or GRM component. To compare the designs, use
``--sibling-transmission-model overlap`` for separate covariance-weighted
sibling and typed-parent transmission regressions, or
``--no-sibling-transmissions`` for the original sibling-only treatment of
one-parent sibships. All three modes retain transmissions in isolated duos.

In a pedigree, give full siblings the same two parental IDs, including
IDs for ungenotyped parents. An unnamed second parent still permits the
duo design. Two records with an unknown parent and one matching parent
do not by themselves establish full siblinghood.

For each child of a typed parent in the transmission designs, duoHMM uses flanking markers to identify the child's haplotype
inherited from the genotyped parent. GWAS requires origin probability of at
least 0.99 using flanking evidence, and drops missing or incompatible
transmissions at that marker. By default, distances come from SNIPar's
GRCh38 deCODE map. Supply :ref:`--map <common_genetic_map>` for another
build or a custom map. The HMM can use flanking
variants that later fail GWAS MAF or missingness filters. VCF site filters
and a BGEN quality table apply before inference, so restricting the input
to an isolated SNP removes the flanking evidence needed for duos. Each SNP's DGE
combines the identifiable design estimates using their covariance matrix.
For independent groups this gives inverse-variance weighting.
With a sparse GRM, SNPs that exclude different people from a correlated
group can require separate covariance factorizations. Runtime in that
setting also depends on the pattern of missing data.
The :ref:`tutorial <tutorial_observed_gwas>` works through a phased example.

Some BGEN files leave the chromosome field empty. For a file containing one
chromosome, use a numbered input pattern (for example ``--bgen chr_@ --chr_range 1``)
or supply that chromosome with ``--chr_range`` when using a literal prefix.
This identifies the chromosome in the output and selects the corresponding map
when the map filename contains ``@``.

With ``--robust --imp``, the estimator uses the hard-state parental estimate
and the discrete number of observed parental alleles. Sibling IBD can then
recover both alleles of a missing parent at some SNPs in one-parent
sibships, adding information beyond the sibling contrast. This route also
supports unphased genotype input. When three parental alleles are observed
and one parent is typed, the regression adjusts for that parent's genotype
and the allele transmitted by the missing parent. To identify the latter,
SNIPAR uses a child-specific transmission from the typed parent, with
parental origin called at probability 0.99 or greater from flanking markers.
Phased imputation files produced with parental-origin inference now save
these calls. For an older file, supply phased observed BGEN or VCF and GWAS
will infer them. Where calls are unavailable, one-parent offspring contribute
through the sibling contrast if they have a genotyped sibling. An isolated
duo contributes no estimate at that SNP. See :ref:`imputation output <imputed_file>`
and `Guan et al. (2025) <https://www.nature.com/articles/s41588-025-02118-0>`_.

By default the :ref:`gwas.py <gwas.py>` script estimates a variance component model that models the phenotypic correlation
between siblings after accounting for the covariates. Modelling correlations between siblings is important to ensure statistically efficient
estimates of direct genetic effects are obtained from samples with siblings. If a :ref:`GRM <GRM>` is provided, 
an additional variance component will be added that models the correlation between individuals with genetic relatedness passing a chosen threshold 
specified by the '--sparse_thresh' argument (default is 0.05). 

Observed-only GWAS accepts a :ref:`pedigree <pedigree>` or the two files
``--king king.kin0 --agesex agesex.txt``. KING's full-sibling and
parent–offspring calls define the family groups. Age and sex assign the
parental roles. With ``--imp``, the :ref:`imputation file <imputed_file>`
supplies the pedigree.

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

Compute family scores from genotypes and a :ref:`weights file <weights>` with
:ref:`pgs.py <pgs.py>`. Without a :ref:`phenotype file <phenotype>`, the command
writes a :ref:`score file <pgs_file>` for later use. To fit a quantitative
trait, supply ``--phenofile`` during scoring or use ``--pgs FILE --phenofile FILE``
to analyse saved scores.

**Observed genotypes.** With ``--weights`` and either ``--pedigree``
or ``--king`` plus ``--agesex``,
the default estimates a common direct PGS effect from the available
families. Unphased genotypes support trios and offspring with a genotyped
sibling. A one-parent family contributes to the sibling design if at least
two offspring are genotyped. Consistently phased BGEN or VCF also supports
parent–offspring duos. Each offspring with exactly one genotyped parent
enters that parent's transmission design, which uses the inherited
haplotype score and controls for the observed parent's diploid score.
The reference explains :ref:`how the robust designs are assigned and combined
<robust_pgs_designs>`. Read ``robust.direct`` in ``<out>.effects.txt`` and check
the counts and weights in ``<out>.robust.designs.txt``.

**Imputed parental genotypes or an explicit generation model.** With
``--imp``, the default estimates the population coefficient from the proband
PGS and the direct coefficient from the proband and parental scores. Both
fits use the same complete cases. To request this comparison with observed
genotypes, supply ``--gen_models 1-2``. Model 2 then requires complete
parental scores. The :ref:`estimates table <pgs_effects>` reports
``1.proband``, ``2.proband``, and their :ref:`direct/population ratio <pgs_ratio>`
with its covariance-adjusted standard error. For generation models,
``--fit_sib`` adds a sibling score, ``--grandpar`` can supply grandparental
scores for model 3, and ``--h2f`` requests an assortative-mating adjustment
after fitting model 2. See :doc:`pgs` for the individual options.

Both quantitative workflows can include :ref:`covariates <covariates>` and
a :ref:`GRM <GRM>` for relatedness beyond full siblings. The :ref:`tutorial
<tutorial>` uses the bundled genotypes, and the :ref:`simulation exercise
<simulation>` compares analyses on simulated families. For a binary trait,
:doc:`pgs.R <pgs_binary>` reads saved scores and fits one- and two-generation
logistic mixed models with a family random intercept.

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
