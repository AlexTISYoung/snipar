SNIPar documentation
====================

SNIPar analyzes offspring and parental genotypes in families. Start with the
:ref:`worked family workflow <tutorial_family_workflow>` to infer sibling
identity by descent (IBD), impute missing parents and run a family GWAS on the
bundled data. The :ref:`phased VCF walkthrough <tutorial_phased_vcf>` shows how
to use a genotyped parent to identify the parental origin of an offspring's
haplotypes and export them.

For GWAS or polygenic scoring directly from observed relatives, supply either
a pedigree or :ref:`KING relationships with ages and sexes <observed_king_input>`.
The :ref:`observed-only GWAS walkthrough <tutorial_observed_gwas>` uses the
default joint transmission model for one-parent sibships on phased genotypes.
The :ref:`observed-only PGS walkthrough <tutorial_observed_pgs>` shows how the
default direct-effect estimate uses different family members when the same
genotypes are supplied as unphased BED or phased VCF.

For families with three or four genotyped siblings, the
:ref:`joint IBD simulation exercise <sibling_sharing_exercise>` compares
independently fitted pairs with a single family inheritance model using known
transmissions. The :ref:`workflow figure <family_workflow_figure>` in the guide
shows how input phase and available relatives determine the route from observed
genotypes to family GWAS and polygenic scores.

For heritability and genetic correlation from segregation, start with
:doc:`rdr` to count informative relatives and estimate total heritability
from IBD. Use :doc:`rdr_snp` to add measured variants, :doc:`rdr_randomized`
for a fit without storing SNP matrices, or :doc:`rdr_correlations` to
analyze multiple traits on existing marker matrices.

The :ref:`family LD tutorial <family_ld_tutorial>` estimates direct-effect
heritability and genetic correlation from existing robust GWAS files, then
combines two cohorts using their own transmission LD. The
:ref:`all-ancestry biobank walkthrough <family_ld_biobank>` applies the same
commands to 22 autosomes for height and BMI.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   tutorial
   guide
   input files
   output files
   scripts
   rdr
   rdr_working_covariance
   rdr_snp
   rdr_randomized
   rdr_correlations
   family_ld
   family_ld_tutorial
   family_ld_biobank
   simulation
   pgs
   pgs_binary
   correlate

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
