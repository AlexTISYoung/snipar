Heritability and genetic correlation analyses
=============================================

If you have genotypes or phased segments for relatives, start with the
examples for generalized relatedness disequilibrium regression (GRDR).
If you already have robust family GWAS results and genotypes to estimate
within-family LD, see :ref:`the summary-statistic examples <summary_examples>`.

See :ref:`panel B of the workflow <family_workflow_figure>` for the
IBD, marker, joint and summary-statistic analyses.

.. rubric:: Segment IBD and measured variants

:ref:`Prepare IBD calls from phased genotypes <rdr_ibd_inputs>`
   Start from phased BGEN or VCF. Combine SNIPar full-sibling states
   with hap-IBD segments on a common map. Build a single ``design.sqlite`` for all traits.

:ref:`Choose a reference panel and sibling model <ibd_reference_panel>`
   Calibrate the caller in a small sample. Learn when
   :ref:`native sibling HBD <sibling_hbd_design>` can replace within-family tract calls.

:doc:`Estimate heritability from segment IBD <rdr_ibd_tutorial>`
   Use a simulated pedigree with siblings, duos and trios. Count the
   informative relatives, fit GRDR and check how the family comparisons
   contribute to the estimate. The script supplies the phased segments.

:doc:`Compare sources of sharing and pool cohorts <rdr_sharing>`
   Estimate heritability within and between families, test the paired
   difference and combine independent studies under both models.

:doc:`Test modification by a family characteristic <rdr_axc>`
   Use a measured environment or a predicted parental score to test
   whether genetic effects vary across families.

:doc:`Combine SNPs and segment IBD <rdr_joint_tutorial>`
   Fit the same simulated phenotype with an array alone and jointly with
   IBD. Work through the total, the residual IBD coefficient and their
   standard errors. The script supplies a VCF and matched segments.

:ref:`Group WGS variants by allele frequency and LD <rdr_wgs_bins>`
   Construct disjoint bins for sequenced markers. Report common and rare
   sums and their covariance with the residual IBD estimate.

:doc:`Analyze SNPs without saving dense matrices <rdr_randomized>`
   Read the genotypes in batches. Check the error from randomized traces
   and learn when the fitted covariance requires a second pass.

:doc:`Estimate correlations for one or many trait pairs <rdr_correlations>`
   Reuse the marker matrices across traits, report genetic covariance even
   when a correlation is poorly determined, and pool summaries from two
   independent samples.

:doc:`Adjust phenotypes and analyze binary outcomes <rdr_binary>`
   Fit trait means and variances using ancestry PCs. Compare automatic
   and supplied prevalences for two simulated case indicators and check
   the scales of the SNP and IBD results.

.. _summary_examples:

.. rubric:: Family GWAS summary statistics

:doc:`Analyze robust GWAS results <family_ld_tutorial>`
   Build transmission LD scores in 720 simulated sibling pairs. Estimate
   heritability and genetic correlation and combine two independent samples.

:doc:`Analyze height and BMI across 22 autosomes <family_ld_biobank>`
   Check the map, weights and sample labels on one chromosome before
   analyzing an all-ancestry cohort.

.. note::

   Check the scale before comparing estimates. The family LD output
   ``seg_h2_1`` uses the transmission variance in one offspring.
   GRDR uses the diploid variance coefficient, which is twice that
   variance under the outbred additive model with matching genetic
   targets. The common factor cancels in a genetic correlation.

.. rubric:: Method guides

* :doc:`IBD inputs, design checks and estimates <rdr>`
* :doc:`Marker matrices and joint estimation <rdr_snp>`
* :doc:`Alternative covariance weights and standard errors <rdr_working_covariance>`
* :doc:`Family LD equations and outputs <family_ld>`

.. toctree::
   :hidden:
   :maxdepth: 2

   First IBD analysis <rdr_ibd_tutorial>
   Sharing and meta-analysis <rdr_sharing>
   Family exposures and parental scores <rdr_axc>
   Array plus IBD example <rdr_joint_tutorial>
   WGS and marker matrices <rdr_snp>
   Without SNP matrices <rdr_randomized>
   Genetic correlations <rdr_correlations>
   PC adjustment and binary traits <rdr_binary>
   Robust GWAS example <family_ld_tutorial>
   Height and BMI <family_ld_biobank>
   IBD method and workflow <rdr>
   Covariance and uncertainty <rdr_working_covariance>
   Family LD method <family_ld>
