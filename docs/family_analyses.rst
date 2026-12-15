Family-GWAS and polygenic score analyses
==========================================

The :ref:`bundled example <example_genotypes>` follows the same 3,000
simulated families from their genotypes to association estimates. The
observed-only analyses can start directly from the unpacked genotypes.

:ref:`Choose an estimator for your genotypes <family_estimator_choice>`
   Compare the defaults for unphased genotypes, phased transmissions
   and imputed parents. Check which options use each type of family.

.. rubric:: Family GWAS

:ref:`Infer sibling IBD and impute parents <tutorial_family_workflow>`
   Start from PLINK BED, KING relationships and ages and sexes. Read the
   inferred segments and use the parental dosages in a
   :ref:`GWAS with imputed parents <tutorial_imputed_gwas>`.

:doc:`Calibrate sibling IBD and model autozygosity <ibd_hbd>`
   Build an independent allele-frequency and LD panel, choose population
   maps and compare physical and ancestral sharing in a simulated family.

:ref:`Orient haplotypes from a phased VCF <tutorial_phased_vcf>`
   Use a pedigree and a recombination map to infer parental origin with
   duoHMM. Export paternal and maternal transmissions and inspect the
   calls left unresolved.

:ref:`Run a GWAS using observed relatives <tutorial_observed_gwas>`
   Estimate direct effects from phased offspring and relative genotypes.
   Check how a genotyped parent contributes when a sibling is absent.

:ref:`Compare direct, parental and population effects <correlations_tutorial>`
   Use the GWAS results and LD scores to estimate correlations between
   sets of SNP effects. See :doc:`correlate` for the output definitions.

.. rubric:: Polygenic scores

:ref:`Compute and analyze a polygenic score <tutorial_imputed_pgs>`
   Combine SNP weights with offspring and imputed parental genotypes.
   Fit successive generations' scores together and read the coefficients.

:ref:`Estimate PGS effects from observed relatives <tutorial_observed_pgs>`
   Compare unphased allele counts with phased transmissions in the same
   families. See :doc:`pgs` for model choices and score scaling.

:ref:`Project PCs with robust PGS weights <pgs_pc_scores>`
   Score multiple PCs together in offspring and parents, then pass the files to GRDR.

:doc:`Estimate effects of inherited ancestry <wfadmix>`
   Use haplotype-specific ancestry calls to measure transmissions in
   trios and duos, and compare siblings with one another.

:doc:`Binary traits in R <pgs_binary>`
   Fit case–control models, check the case counts and read the direct to
   population coefficient ratio and its uncertainty.

.. rubric:: Simulations with known inheritance

:doc:`Simulate family GWAS and polygenic scores <simulation>`
   Generate a pedigree with specified genetic effects and compare
   within-family estimators, imputation and adjustment for assortative mating.

:ref:`Check sibling sharing against known transmissions <sibling_sharing_exercise>`
   Compare independent pair fits with a joint model for three or four siblings.
   Check both inheritance states and the accuracy of imputed parents.

For the heritability of a trait or its genetic correlation with another
trait, continue to :doc:`heritability_analyses`.

.. toctree::
   :hidden:
   :maxdepth: 2

   Family workflow and GWAS <tutorial>
   Reference panels and sibling HBD <ibd_hbd>
   Polygenic scores <pgs>
   Inherited ancestry <wfadmix>
   Binary traits in R <pgs_binary>
   Correlations of SNP effects <correlate>
   Simulations and IBD checks <simulation>
