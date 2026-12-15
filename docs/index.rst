SNIPar documentation
====================

SNIPar analyzes genotypes and phenotypes in families. Choose an analysis
below. Each section lists worked examples, the data they use and the
results you can expect. Start with :ref:`installation` for a new environment.

.. rst-class:: analysis-paths

* :doc:`family_analyses`

  Infer sibling IBD, identify parental transmissions, impute unobserved
  parents, run a family GWAS or estimate the effects of a polygenic score.

* :doc:`heritability_analyses`

  Estimate direct genetic variance and genetic correlation using segment
  IBD, measured variants or summary statistics from a robust family GWAS.

.. toctree::
   :maxdepth: 3
   :hidden:

   family_analyses
   heritability_analyses

.. toctree::
   :maxdepth: 2
   :hidden:
   :caption: Reference

   Installation and workflow <guide>
   Shared files <file_formats>
   Input files <input files>
   Output files <output files>
   Commands <scripts>
   Within-family admixture <wfadmix>
   Sibling IBD release notes <sibling_release>

Reference
---------

Use the :doc:`guide` to check which relatives and file types you need.
The :doc:`input files` and :doc:`output files` pages describe the columns
in each file. See :doc:`scripts` for command options or :ref:`search` for a
particular estimator. See :doc:`sibling_release` for the new sibling calls.
The :doc:`within-family admixture release <wfadmix>` includes a
:download:`one-page overview <../examples/wfadmix/docs/WFAdmix-release-note.pdf>`
and a :download:`worked guide <../examples/wfadmix/docs/WFAdmix-guide.pdf>`.
