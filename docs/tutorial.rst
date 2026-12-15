.. _tutorial:

========
Tutorial
========

The two workflows below use the :doc:`same family files <file_formats>`.
Use ``FID IID FATHER_ID MOTHER_ID`` for the pedigree and ``FID IID``
followed by named trait columns for the phenotype file.

Use the bundled chromosome 1 data to infer sibling sharing, impute missing
parental genotypes, and run family GWAS and PGS analyses. The first workflow
uses unphased PLINK BED. A second workflow uses the same genotypes in phased
VCF and carries parental transmission information through to imputation. For
analysis directly from observed genotypes, see :ref:`tutorial_observed_gwas`
or :ref:`tutorial_observed_pgs`. Install SNIPar and activate its environment
before starting.

.. _example_genotypes:

Test data
---------

Copy the example data to a working directory and run the remaining commands
from that directory.

.. code-block:: sh

   snipar_example_data.py --dest example_data
   cd example_data

The 3,000 simulated families include 1,000 with two genotyped siblings and
no genotyped parent, 1,000 with one genotyped parent, and 1,000 with both
parents genotyped. About half the families in each of the last two groups
also have a genotyped sibling. The chromosome has 8,014 genotyped people
and 1,000 SNPs. Choose one representation of the
:ref:`observed genotypes <observed genotypes>`.

* ``chr_1.bed``, with its BIM and FAM files, supplies allele counts.
* ``chr_1.bgen`` and ``chr_1.sample`` supply phased haplotypes and sample IDs.
* ``chr_1.vcf.gz`` is a BGZF-compressed VCF containing the same haplotypes,
  samples and SNPs as the BGEN.

The :ref:`phenotype file <phenotype>` ``phenotype.txt`` contains a quantitative
trait simulated with direct, paternal and maternal SNP effects. Together
these effects explain 80% of the trait variance, and their pairwise
correlations are 0.5. Genotype subsets such as ``chr_1_trios_sibs.bgen``
let you fit different GWAS designs later in the tutorial.

.. _tutorial_family_workflow:

Inferring IBD between siblings
------------------------------

Run :ref:`family.py <family.py>` with ``--impute`` to infer IBD wherever
both siblings have genotypes and use the results immediately for parental
imputation. The command also imputes eligible single children with a
genotyped parent. Use the BED data and KING relationships for the main
example. Request LD scores here for the subsequent effect-correlation
analysis.

.. code-block:: sh

   family.py --bed chr_@ --king king.kin0 --agesex agesex.txt \
       --map genetic_map.txt --impute --out chr_@ --threads 4 --ld_out

The ``@`` in an input or output prefix stands for the chromosome number.
Use ``--chr_range 1-10`` to restrict a multichromosome analysis.
The :ref:`KING kinship <kinship>` and :ref:`age and sex <agesex>` files
identify siblings and assign parental roles. You can instead supply
``--pedigree pedigree.txt``. The map gives physical and genetic positions.
SNIPar interpolates between anchors and linearly extends the end slopes
to flanking input variants. For BED, informative BIM positions in cM can
supply the map. The bundled fallback map uses GRCh38 coordinates, so provide
a map for your genome build. The command estimates per-SNP genotype error
from informative parent–offspring pairs when available and otherwise assumes
0.001. Set ``--p_error`` to supply a rate or ``--max_error`` to change the
maximum SNP error rate (default 0.01).

Find the :ref:`hard sharing segments <ibd_segments_file>` in
``chr_1.ibd.segments.gz`` and marker-level probabilities for IBD0, IBD1
and IBD2 in ``chr_1.ibd.posterior.hdf5``. ``chr_genome.ibd.relatedness.tsv.gz``
summarizes the expected lengths of the three sharing states across the
analyzed chromosomes, here just chromosome 1. Inspect one pair using
Python in the same environment.

.. code-block:: python

   import gzip
   import h5py

   with h5py.File("chr_1.ibd.posterior.hdf5") as ibd:
       print(ibd["pairs"].asstr()[0])
       print(ibd["probabilities"].shape)
       print(ibd["probabilities"][0, 0])

   with gzip.open("chr_genome.ibd.relatedness.tsv.gz", "rt") as summary:
       print(summary.readline().strip())
       print(summary.readline().strip())

The probability array has shape ``(2014, 1000, 3)``. The three values for
the first pair and marker sum to one up to rounding. For each sibling pair,
``PropIBD_cM`` and ``PropIBD_Mb`` give its sharing proportion weighted by
genetic and physical length respectively. ``--ld_out`` also writes
``chr_1.l2.ldscore.gz`` with the LD scores used to weight the HMM.

Imputing missing parental genotypes
-----------------------------------

The same command writes ``chr_1.hdf5``, the :ref:`parental imputation file
<imputed_file>` used by the GWAS and PGS examples below. Inspect the output
dimensions in Python.

.. code-block:: python

   import h5py

   from snipar.read.family import imputed_matrix_shape

   with h5py.File("chr_1.hdf5") as parents:
       print(imputed_matrix_shape(parents["imputed_par_gts"]))
       print(parents["num_observed_parental_alleles"].shape)

Both datasets have 2,000 family rows and 1,000 variant columns. The ordinary
dosage estimates give the missing parent's genotype when one parent is
genotyped, or the mean of the parental genotypes when both are missing. For
two-sibling families with usable IBD posteriors, ordinary imputation averages
over compatible sharing states. The separate ``robust_imputed_par_gts`` and
``num_observed_parental_alleles`` datasets retain the hard-call estimates
and observed allele counts for ``gwas.py --robust``.

To save disk space, add ``--imputation-encoding allele-count`` to the
imputation command above. The GWAS and PGS commands below use the same
``--imp chr_@`` argument with either encoding. To inspect individual
dosages, use the example in :ref:`parental_genotype_storage`.

.. _tutorial_phased_vcf:

Using the phased VCF
~~~~~~~~~~~~~~~~~~~~

Now use the pedigree and the phased VCF. This time also export offspring
haplotypes in paternal, then maternal order.

.. code-block:: sh

   family.py --vcf chr_@.vcf.gz --pedigree pedigree.txt --map genetic_map.txt \
       --impute --out chr_@_vcf --threads 4 --parent-origin-out chr_@.oriented.vcf.gz

SNIPar detects usable phase and fits the phased sibling HMM. For children
with a genotyped parent, duoHMM first identifies confident parent-of-origin
labels. The sibling HMM uses available labels, and parental imputation
reuses them from ``chr_1_vcf.ibd.origin.hdf5``. The output includes
``chr_1_vcf.ibd.segments.gz``, ``chr_1_vcf.ibd.posterior.hdf5`` and
``chr_1_vcf.hdf5``. The exported ``chr_1.oriented.vcf.gz`` contains 3,014
offspring with at least one genotyped parent. Unresolved heterozygous calls
are missing. Use a filename ending in ``.bgen`` for BGEN export.

To reuse the same segments, pair probabilities and origin labels in a later
imputation, point to the saved files and use a fresh output prefix.

.. code-block:: sh

   family.py --vcf chr_@.vcf.gz --pedigree pedigree.txt --map genetic_map.txt \
       --impute --ibd-input chr_@_vcf.ibd --ibd-posterior chr_@_vcf.ibd.posterior.hdf5 \
       --parent-origin chr_@_vcf.ibd.origin.hdf5 --out reused_@ --threads 4

Using the saved files gives identical ``imputed_par_gts`` and
``robust_imputed_par_gts`` in ``reused_1.hdf5`` and ``chr_1_vcf.hdf5``.

Use ``--ibd`` for IBD inference alone. Add ``--posterior`` to keep the
per-marker probabilities. This example reads the phased BGEN.

.. code-block:: sh

   family.py --bgen chr_@ --pedigree pedigree.txt --map genetic_map.txt \
       --ibd --posterior --out bgen_@ --threads 4

Unphased BGEN and unphased VCF work with the same respective input options
and select the dosage HMM. A VCF with inconsistent phase across retained
heterozygotes also takes the dosage route. ``--phased-ibd`` requires usable
phase and ``--unphased-ibd`` selects dosage IBD explicitly. For a pedigree
with three or four genotyped full siblings, add ``--joint`` to either
``--ibd`` or ``--impute``. All pair segments in each eligible sibship
then come from a single inheritance path. Larger-family imputation uses
these hard segments alongside available origin labels. The largest genotyped
sibship in the bundled tutorial has two children. The
:ref:`simulation exercise <sibling_sharing_exercise>` demonstrates the joint
model in families with three or four children.

Filtering variants before reading genotypes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To try a smaller run on the supplied VCF, take the first 100 BIM variant
IDs. Keep passing records and use the VCF allele counts to skip variants
with minor allele frequency below 1% before reading genotype columns.

.. code-block:: sh

   awk 'NR <= 100 {print $2}' chr_1.bim > first100.snps
   family.py --vcf chr_@.vcf.gz --pedigree pedigree.txt --map genetic_map.txt \
       --ibd --posterior --out subset_@ --threads 4 --vcf-variants first100.snps \
       --vcf-pass-only --vcf-min-info-maf .01

``subset_1.ibd.posterior.hdf5`` now contains probabilities for the same
2,014 sibling pairs at 100 markers.
The early MAF filter uses frequencies from the VCF annotation cohort.
The example VCF supplies ``AC`` and ``AN``. On imputed data with a recognized
numeric variant quality tag, the default minimum is 0.99 inclusive. To select
a particular VCF tag use, for example, ``--min-quality R2=0.99`` when
``R2`` is present. For BGEN supply the provider's variant quality table using
``--bgen-quality FILE``. The 0.99 cutoff then applies to the selected quality
column. See :ref:`family.py <family.py>` and :doc:`input files` for additional
filters and the quality-table format.

.. _tutorial_imputed_gwas:

Family-based GWAS with imputed parental genotypes
-------------------------------------------------

Use :ref:`gwas.py <gwas.py>` to fit a family-based GWAS. Keep the observed
genotype prefix and the prefix of the parental estimates from the same run
together. The BED examples below use ``chr_1.hdf5`` from the main workflow.

The default design with imputed parental genotypes is described in Young et al. (2022) (https://www.nature.com/articles/s41588-022-01085-0).
This regresses the proband's phenotype jointly onto the proband's genotype, the father's imputed or observed genotype, and the mother's imputed or observed  genotype.
The regression produces variant level summary statistics on the direct genetic effect of the proband's genotype, the non-transmitted coefficient (NTC) for the father's genotype, and the NTC for the mother's genotype.
Fit this design on the bundled BED data.

    ``gwas.py phenotype.txt --bed chr_@ --imp chr_@ --chr_range 1 --cpus 1 --out chr_@_young``

The linear mixed model accounts for phenotypic correlations between siblings.
It takes sibling relationships from the :ref:`imputation output <imputed_file>`.
The 'sibling variance component' output is the phenotypic variance explained by mean differences between sibships. 
``--cpus`` sets the maximum number of GWAS workers and ``--threads`` caps
native threads per worker. SNIPar chooses a batch size from available memory.

To use the .bgen file instead, use this command:

    ``gwas.py phenotype.txt --bgen chr_@ --imp chr_@ --cpus 1 --out chr_@_bgen_young``

To run the same design with the VCF and its imputed parental genotypes, use

    ``gwas.py phenotype.txt --vcf chr_@.vcf.gz --imp chr_@_vcf --cpus 1 --out chr_@_vcf_young``

The gwas.py script enables the use of different regression designs described in Guan et al. (https://www.nature.com/articles/s41588-025-02118-0).
For the homogeneous ancestry samples typically used in GWAS, you can increase statistical power for estimation of direct genetic effects by inclusion
of individuals without genotyped first-degree relatives (i.e., singletons) in the analysis. This also produces estimates of population effects (as estimated by standard GWAS)
that are almost identical to performing a standard GWAS in a linear mixed model framework. This is why we called this approach the 'unified estimator' in Guan et al. 
We give an example command here: 

    ``gwas.py phenotype.txt --bgen chr_@_trios_singletons --imp chr_@ --cpus 1 --impute_unrel --out chr_@_unified``

The ``--impute_unrel`` flag instructs *snipar* to linearly impute parental genotypes of singletons and include them into the analysis.

Approaches relying on imputed parental genotypes can be biased in strongly structured (Fst>0.01) and/or admixed samples. 
In Guan et al., we develop a 'robust' estimator that maximises power in such samples without introducing bias. 
The HDF5 file contains the hard-state parental genotypes and allele counts. When generated from phased
input with parental-origin inference, it also stores child-specific transmissions. Fit it to the observed BED data using

    ``gwas.py phenotype.txt --bed chr_@ --imp chr_@ --cpus 1 --robust --out chr_@_robust``

With a legacy HDF5 file, use ``--bgen`` or ``--vcf`` with phased observed genotypes to infer the transmissions.
With unphased observed genotypes and a file lacking saved calls, one-parent offspring with three observed
parental alleles use their genotyped siblings when available. Isolated duos contribute at a SNP only when
their transmission is available.

Without ``--out``, the script outputs summary statistics in a :ref:`gzipped text file <sumstats_text>` named
``_chr_1.sumstats.gz`` and an :ref:`HDF5 file <sumstats_hdf5>` named ``_chr_1.sumstats.hdf5``
(note the leading underscore). Use ``--out chr_@`` to write ``chr_1.sumstats.gz`` and ``chr_1.sumstats.hdf5`` instead.
Alternatively, you can specify the output filename using the ``--out`` command: for example, with ``--out chr_@_X``, the script will
output the results to chr_1_X.sumstats.gz and chr_1_X.sumstats.hdf5; if '@' is not in the output suffix, e.g., ``--out gwas``, the results will
be stored in gwas_chr_1.sumstats.gz and gwas_chr_1.sumstats.hdf5.

Now we have estimated SNP effects. To compare the Young et al. (or robust or unified) estimates to the true effects, run
    
    ``python estimate_sim_effects.py chr_1_young.sumstats.hdf5 phenotype.effects.txt``

This should print estimates of the bias of the effect estimates.

The bias estimates for direct, paternal NTCs, maternal NTCs, and average NTCs should not be statistically significantly different from 
zero (with high probability). Population effects (as estimated by standard GWAS) are biased estimates of direct effects for this simulated 
phenotype because they also include indirect genetic effects and other confounding factors not modelled here. 

.. _tutorial_observed_gwas:

Family-based GWAS without imputed parental genotypes
----------------------------------------------------

For observed-only GWAS, supply a pedigree or KING relationships with ages
and sexes. With consistently phased VCF or BGEN on every selected chromosome,
the default robust estimator also includes offspring whose only genotyped
relative is a parent. Run this example directly after unpacking the data.

.. code-block:: sh

   gwas.py phenotype.txt --vcf chr_1.vcf.gz --pedigree pedigree.txt \
       --map genetic_map.txt --out observed_@

For phased BGEN, replace ``--vcf chr_1.vcf.gz`` with ``--bgen chr_@``.
You can also substitute ``--king king.kin0 --agesex agesex.txt`` for the pedigree.
Adding ``--robust`` explicitly requests the same estimates and requires
phased genotypes on every selected chromosome. Use the supplied map for
this simulated example. On GRCh38 autosomes, omit ``--map`` to use the
bundled deCODE map. See :ref:`common_genetic_map` for both file formats.
Offspring with two typed parents enter the trio regression. In one-parent
sibships, duoHMM identifies the allele from the typed parent. The joint
regression also uses the difference between each child's other allele and
the sibship mean on that parental side. Offspring with siblings and no
typed parent enter the ordinary sibling regression. Isolated duos can
still use transmission from their one typed parent.
Each SNP's combined direct effect and standard error appear in
``direct_Beta`` and ``direct_SE`` in ``observed_1.sumstats.gz``.
For a comparison using the same people, rerun with a new output prefix and
``--no-sibling-transmissions`` or ``--sibling-transmission-model overlap``.
The first uses whole-genotype sibling contrasts in one-parent sibships.
The second combines those contrasts with typed-parent transmission estimates
using their sampling covariance. The default joint regression uses parental
origin to define the contrast on each side.

To compare the two robust estimates on exactly the same phased BGEN,
run the imputation and association in sequence.

.. code-block:: sh

   family.py --bgen chr_@ --chr_range 1 --pedigree pedigree.txt --map genetic_map.txt \
       --impute --out comparison_family_@
   gwas.py phenotype.txt --bgen chr_@ --chr_range 1 --imp comparison_family_@ \
       --robust --out comparison_imputed_@

On the bundled phenotype, both routes used 5,014 offspring and returned
finite estimates at all 1,000 SNPs. Their allele-aligned DGEs correlated
at 0.99987. Mean SNP standard errors were 0.022933 for the observed-only
joint estimator and 0.022932 with corrected imputation. Both files report
the effect of ``A1``. Earlier imputation-based robust estimates from versions
0.0.23 and 0.0.24 used the wrong one-parent adjustment. Regenerate the
parental file with the phased command above to store which allele each
typed parent transmitted, then rerun GWAS.

If your cohort includes sibships with three or more genotyped children,
follow the :ref:`selective imputation walkthrough <hybrid_gwas>`. It uses
the same phased inputs, a smaller parental file and one GWAS for the full
phenotyped sample. A genotyped sibling still counts toward the threshold
when their phenotype is missing.

To reproduce the trio and sibling-difference design on the tutorial subset,
use ``--trios-sibs``. This design is the default for unphased input.

    ``gwas.py phenotype.txt --out trios_sibs --bgen chr_@_trios_sibs --pedigree pedigree.txt --trios-sibs --cpus 1``

The example also contains the corresponding KING relationships and ages
and sexes. Run the same analysis with these two files as the relationship
source. SNIPar uses full-sibling and parent–offspring pairs to reconstruct
the pedigree. Phenotype and genotype IDs refer to the same individuals in
both runs; the generated family labels can differ.

.. code-block:: sh

   gwas.py phenotype.txt --out king_trios_@ --bgen chr_@_trios_sibs \
       --king king.kin0 --agesex agesex.txt --trios-sibs --cpus 1

Two further options are available for observed genotypes:

- ``--sib_diff``: individuals with sibling genotypes will be used in a 'sib-GWAS' design using genetic differences between siblings, and those without will not be considered for the analysis;
- ``--impute_unrel``: individuals with both parents' genotypes and singletons will be used; individuals with sibling genotypes but incomplete parental genotypes will be ignored.

For example:

    ``gwas.py phenotype.txt --out sibs --bgen chr_@_trios_sibs --pedigree pedigree.txt --cpus 1 --sib_diff``

    ``gwas.py phenotype.txt --out trios_sibs_singletons --bgen chr_@_trios_sibs_singletons --pedigree pedigree.txt --cpus 1 --impute_unrel``

.. _correlations_tutorial:

Correlations between effects
----------------------------

How closely do population effects track direct effects across SNPs? Are they
also similar in magnitude? We can answer both questions with the family-GWAS
results from the earlier step (``chr_1_young.sumstats.gz``) and the LD scores
from the BED ``family.py --ld_out`` run (``chr_1.l2.ldscore.gz``). In the ``example_data`` directory, run

    ``correlate.py chr_@_young effect --ldscores chr_@ --save_delete``

The first argument, ``chr_@_young``, identifies the summary-statistic files.
The script replaces ``@`` with each chromosome number. The second argument,
``effect``, is your choice of output prefix. This run creates five files
beginning with ``effect_`` in the current directory. To save them under
another name and directory, replace ``effect``
with, for example, ``results/height``. The estimates will then be in
``results/height_corrs.txt``.

Check the input filenames printed in the terminal. In this example they are
``chr_1_young.sumstats.gz`` and ``chr_1.l2.ldscore.gz``. The filtering summary
shows how many SNPs were retained and gives the reasons for any exclusions.
The tutorial summary statistics contain direct, paternal and maternal estimates
and their pairwise sampling correlations, so the script selects ``parental``
mode automatically. It fits their covariance jointly, averages the two parental
NTCs, and adds that average to the direct effect to obtain the population
effect. Every statistic below uses the same fitted covariance matrix.

The terminal shows all 17 estimates alongside their standard errors, starting
with the three statistics reported in the revised manuscript. To retrieve
those three results from ``effect_corrs.txt`` by row name, run

    ``awk 'NR == 1 || $1 == "r_direct_population" || $1 == "r_direct_avg_NTC" || $1 == "sqrt_var_ratio_population_direct"' effect_corrs.txt``

Here is an example from a fresh run of the BED and unphased-imputation commands
above, using all 1,000 tutorial SNPs. The first two rows describe alignment
and the third describes relative magnitude. Alternate BGEN or imputation
runs and LD-weight sampling can give slightly different estimates.

.. list-table::
   :header-rows: 1

   * - Statistic
     - Estimate
     - SE
   * - ``r_direct_population``
     - 0.895
     - 0.025
   * - ``r_direct_avg_NTC``
     - 0.470
     - 0.115
   * - ``sqrt_var_ratio_population_direct``
     - 1.521
     - 0.079

Direct and population effects track one another closely across these SNPs.
Direct effects also correlate positively with average NTCs, as expected in
this simulation. The ratio of 1.521 means the population effects are about
52% larger on the root-mean-square scale. The order of the names matters:
``sqrt_var_ratio_direct_population`` is the reciprocal (0.658 here), and
``var_ratio_direct_population`` is the square of that reciprocal (0.432).

The estimates use all retained SNPs. To calculate their standard errors,
the analysis omits each of 200 genomic blocks in turn and refits the weights
and covariance matrix. Each output file answers a different question.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - File
     - How to read it
   * - ``effect_corrs.txt``
     - The 17 effect statistics and their standard errors. Look up ``r_direct_population`` to see how closely direct and population effects track each other across SNPs.
   * - ``effect_moments.tsv``
     - The fitted variances and covariances and their standard errors. For example, find ``var_paternal`` to see how much the paternal NTC varies across SNPs in this simulation.
   * - ``effect_sampling_covariance.tsv``
     - A matrix showing how estimates vary together across jackknife refits. For the sampling covariance between the two reported correlations, read the ``r_direct_population`` row at the ``r_direct_avg_NTC`` column. Diagonal entries give squared standard errors.
   * - ``effect_diagnostics.json``
     - Input and fit details. Check the retained SNP count and input mode, then look for warnings about boundary fits or undefined standard errors.
   * - ``effect_delete.txt``
     - One row for each omitted ``block``, saved by ``--save_delete``. Read down the ``r_direct_population`` column to see how the correlation changes as each block is left out. The other statistics and the fitted input moments appear alongside it.

You can also compare the fit with raw moments that use the same weight for
every effect pair at a SNP. Add ``--common-weight`` to the command above to
include these estimates in the moments, sampling covariance and deletion tables.

If you skipped the LD-score output in the IBD step, replace ``--ldscores chr_@``
with ``--bed chr_@`` to calculate LD scores from the tutorial genotypes.
See :doc:`correlate` for alternative input formats and :ref:`correlation_outputs`
for the full output definitions.

.. _tutorial_imputed_pgs:

Polygenic score analyses
------------------------

The :ref:`pgs.py <pgs.py>` script can compute PGSs for individuals and their
parents and estimate their effects on a phenotype in the same run.

Using imputed parental scores
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The tutorial includes ``direct_weights.txt``, where the weights are the true
direct SNP effects used to simulate the phenotype. This file uses LDpred column
names, which we specify explicitly. After the imputation step above, run:

    ``pgs.py direct --bed chr_@ --imp chr_@ --weights direct_weights.txt --SNP sid --beta_col ldpred_beta --A1 nt1 --A2 nt2 --phenofile phenotype.txt``
    
For the phased VCF workflow, pair the source VCF with the matching family imputation prefix and write a separate score file.

.. code-block:: sh

   pgs.py direct_vcf --vcf chr_@.vcf.gz --imp chr_@_vcf --weights direct_weights.txt \
       --SNP sid --beta_col ldpred_beta --A1 nt1 --A2 nt2 --phenofile phenotype.txt

The BED run writes the family scores to ``direct.pgs.txt``, and the VCF run writes ``direct_vcf.pgs.txt``. The ``--phenofile`` option
also fits both models and writes ``direct.effects.txt`` and the covariance
files in the current directory. Parental scores use observed
genotypes where available and imputed genotypes otherwise. If you skipped
imputation, use the :ref:`observed-only PGS walkthrough <tutorial_observed_pgs>`.

If you already computed ``direct.pgs.txt`` without supplying a phenotype,
run the following command from ``example_data`` to produce the regression files
from those saved scores:

    ``pgs.py direct --pgs direct.pgs.txt --phenofile phenotype.txt``

For these scores computed with ``--imp``, the default fits two linear mixed
models on the same individuals. The
one-generation model estimates the population effect from the individual's
own PGS. The two-generation model includes parental scores to estimate the
direct effect and parental NTCs. Both account for residual similarities
between siblings.

Start with the single estimate table:

    ``column -t direct.effects.txt``

This tab-separated file has columns ``statistic``, ``est``, and ``SE``.
Read its rows by name:

* ``1.proband`` gives the population effect.
* ``2.proband`` gives the direct effect; ``2.paternal`` and ``2.maternal``
  give the parental NTCs.
* ``direct_population_ratio`` gives the direct effect divided by the
  population effect, with a standard error accounting for covariance between
  the estimates.

Intercepts and covariates use the same ``MODEL.TERM`` naming convention.
The terminal reports the ratio status; check for warnings before interpreting
it. A ``weak_denominator`` means the population coefficient is too close to
zero for the usual ratio approximation to be reliable.

In this example, the direct coefficient should be close to 1 because the
score uses the true direct effects. The population coefficient also reflects
the association with parental indirect effects. The ratio helps compare these
two estimates; it is a ratio of PGS regression coefficients, rather than the
SNP-effect variance ratio produced by ``correlate.py``.

The script also writes covariance matrices; see :ref:`PGS output files
<pgs_effects>` and :ref:`pgs_ratio` for details. To fit only one model, add
``--gen_models 1`` or ``--gen_models 2``; a single-model run writes that model's
rows to the same table and omits the ratio row and paired-model covariance
files. If parental scores are imputed from siblings alone, use
``--parsum`` to fit their sum and estimate the average NTC. A precomputed
file containing only a ``parental`` score column selects this automatically.

For a longer exercise exploring indirect effects and assortative mating,
continue to the :ref:`simulation exercise <simulation>`.

.. _tutorial_observed_pgs:

Using observed genotypes alone
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

From ``example_data``, use the observed genotypes, pedigree, and the same
direct-effect weights. You can start here immediately after copying the
bundled data. With ``--weights`` and ``--pedigree``, the default fits robust
family designs for the quantitative phenotype. First run the unphased BED.

.. code-block:: sh

   pgs.py observed_bed --bed chr_@ --pedigree pedigree.txt --weights direct_weights.txt \
       --SNP sid --beta_col ldpred_beta --A1 nt1 --A2 nt2 --phenofile phenotype.txt

The same observed-only PGS analysis accepts the two relationship files in
place of the pedigree. On these data the reconstructed families give the
same design counts and direct-effect estimate.

.. code-block:: sh

   pgs.py observed_king --bed chr_@ --king king.kin0 --agesex agesex.txt \
       --weights direct_weights.txt --SNP sid --beta_col ldpred_beta \
       --A1 nt1 --A2 nt2 --phenofile phenotype.txt

Now use the phased VCF. Supplying the tutorial map lets duoHMM assign
parental origin across chromosome 1. The corresponding option for a phased
BGEN is ``--bgen chr_@``.

.. code-block:: sh

   pgs.py observed_phased --vcf chr_@.vcf.gz --pedigree pedigree.txt --weights direct_weights.txt \
       --SNP sid --beta_col ldpred_beta --A1 nt1 --A2 nt2 --map genetic_map.txt \
       --phenofile phenotype.txt

Inspect the sample sizes and meta-analysis weights in each design table.
Counts are phenotyped offspring. Every offspring enters at most one design.

.. list-table:: Observed-only fits on the bundled genotypes
   :header-rows: 1

   * - Input
     - Siblings
     - Trios
     - Father–child duos
     - Mother–child duos
     - Direct effect (SE)
   * - BED
     - 3,036
     - 1,496
     - —
     - —
     - 1.007 (0.030)
   * - Phased VCF
     - 2,000
     - 1,496
     - 780
     - 738
     - 1.012 (0.032)

The BED sibling fit uses each offspring's score conditional on the mean
score of their genotyped sibship, including the offspring. It includes
siblings with zero or one observed parent. With phase, offspring with one
observed parent enter the appropriate duo fit, including those without a
genotyped sibling. The predictor is the score of the haplotype transmitted
by the observed parent, conditional on that parent's full score. In both
runs, genotyped trios supply the paternal and maternal non-transmitted
coefficients. The combined estimate, ``robust.direct``, is close to the
simulated value of one. It uses the design-specific estimates and their
sampling covariance.

.. code-block:: sh

   column -t observed_bed.robust.designs.txt
   column -t observed_phased.robust.designs.txt
   column -t observed_phased.effects.txt

The phased score table adds ``paternal_haplotype`` and ``maternal_haplotype``
to the four diploid columns ``proband``, ``sibship``, ``paternal``, and
``maternal``. Reusing this file selects the four robust designs automatically.
To estimate the paired population and direct effects from observed trios,
explicitly request ``--gen_models 1-2``. Try both analyses from saved scores.

.. code-block:: sh

   pgs.py observed_refit --pgs observed_phased.pgs.txt --phenofile phenotype.txt
   pgs.py observed_paired --pgs observed_bed.pgs.txt --phenofile phenotype.txt --gen_models 1-2

The first run reproduces the robust effect table to the precision of the
saved scores. The second writes the ``direct_population_ratio`` from the
paired generation regressions. If you completed the
:ref:`haplotype export <tutorial_phased_vcf>`, another way to fit the four
designs is to add ``--parent-origin chr_@.oriented.vcf.gz`` to the observed
BED command and choose a new output prefix. This uses the exported
paternal-first, maternal-second haplotypes alongside the observed genotypes.

Binary outcomes
~~~~~~~~~~~~~~~

The fourth column of ``phenotype.txt``, ``case_status``, is 1 when the
quantitative phenotype exceeds the sample median and 0 otherwise. The file
contains 3,000 cases and 3,000 controls. The Python examples above still use
the quantitative phenotype by default.

The R script matches on both family ID (``FID``) and individual ID (``IID``).
The tutorial's IBD step can assign new family IDs. Since each individual ID
is unique in this example, you can copy the family IDs from the scores into
a new phenotype file. Run this from ``example_data``. If both IDs already
match in your own files, use your phenotype file directly.

    ``awk 'NR==FNR {family[$2]=$1; next} $2 in family {$1=family[$2]; print}' direct.pgs.txt phenotype.txt > matched_phenotype.txt``

With R and ``lme4`` installed, select the binary outcome by name. This
command fits both generations on the same individuals. Each model includes a
family random intercept to account for the similarity between relatives.

    ``pgs.R direct_binary --pgs direct.pgs.txt --phenofile matched_phenotype.txt --phen case_status``

Read the estimates and standard errors from the single effects table.

    ``column -t direct_binary.effects.txt``

* ``1.proband`` gives the change in log odds of being a case per one-unit
  increase in the individual's PGS in the one-generation model.
* ``2.proband`` gives the corresponding change holding both parental scores
  fixed. ``2.paternal`` and ``2.maternal`` give the association with each
  parent's score holding the other scores fixed. For any of these score
  coefficients, ``exp(est)`` gives the conditional odds ratio per score unit.
* ``direct_population_ratio`` divides the two-generation proband log-odds
  coefficient by the one-generation coefficient. Its ``SE`` accounts for
  the two estimates coming from the same families.

With the scores from this BED-based run, ``1.proband`` is about 4.63 and
``2.proband`` is about 3.59. Their ratio is 0.777 (SE 0.023), so the proband
coefficient is about 22% smaller on the log-odds scale after including
parental scores. Alternate imputation runs can change these numbers slightly.

The terminal also reports the family random-intercept variance. This is the
remaining variation in baseline log odds across families after accounting for
the fitted scores. Here it is about 2.18 (SE 0.36) in the one-generation
model and 2.44 (SE 0.45) in the two-generation model, in squared log-odds
units. The diagnostics table saves these estimates alongside the sample
counts and ratio status.

    ``column -t direct_binary.model_info.tsv``

For this run, both rows report 2,494 cases and 2,520 controls across 3,000
families, with ``ratio_status`` equal to ``ok``. A ``weak_denominator``
status means that the one-generation
coefficient is too close to zero for a reliable ratio approximation.
See :ref:`binary_pgs_outputs` for the covariance files and
:ref:`binary_pgs_ratio` for details of the ratio calculation.

Heritability and genetic correlation from robust GWAS
-----------------------------------------------------

Continue with the :ref:`family LD tutorial <family_ld_tutorial>` to reuse
your direct-effect summary files with a genotype-only LD reference.
