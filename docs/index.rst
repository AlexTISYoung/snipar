SNIPar documentation
====================

SNIPar analyzes offspring and parental genotypes in families. Start with the
:ref:`worked family workflow <tutorial_family_workflow>` to infer sibling
identity by descent (IBD), impute missing parents and run a family GWAS on the
bundled data. The :ref:`phased VCF walkthrough <tutorial_phased_vcf>` shows how
to use a genotyped parent to identify the parental origin of an offspring's
haplotypes and export them.

For families with three or four genotyped siblings, the
:ref:`joint IBD simulation exercise <sibling_sharing_exercise>` compares
independently fitted pairs with a single family inheritance model using known
transmissions. The :ref:`workflow figure <family_workflow_figure>` in the guide
shows how input phase and available relatives determine the route from observed
genotypes to family GWAS and polygenic scores.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   tutorial
   guide
   input files
   output files
   scripts
   simulation
   pgs
   pgs_binary
   correlate

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
