.. _family_ld_biobank:

Height and BMI across 22 autosomes in an all-ancestry biobank
=============================================================

This example starts after two SNIPar robust family GWAS. It uses one
phased genotype reference for the eligible relatives, computes segregation
heritability for each trait, then estimates their segregation genetic
correlation. The paths illustrate an All of Us analysis layout. Run the
commands in your study's analysis environment.

Install the branch and record the revision
------------------------------------------

Use a supported Python environment (3.11.5 through 3.14) and the native
build dependencies described in the project's installation guide.

.. code-block:: bash

    git clone --branch development/audit-performance --single-branch https://github.com/AlexTISYoung/snipar.git
    python -m pip install ./snipar
    git -C snipar rev-parse HEAD
    family_ld.py score --help

Copy ``snipar/docs/examples/family_ld_biobank.sh`` into your study directory,
or :download:`download the Bash script <examples/family_ld_biobank.sh>`.
Keep the printed commit with the analysis log. Run the remaining commands
from the directory that contains the following inputs.

.. code-block:: text

    genotypes/chr1.bgen             … genotypes/chr22.bgen
    genotypes/chr1.sample           … genotypes/chr22.sample  (when needed)
    stats/height/chr1.sumstats.hdf5 … stats/height/chr22.sumstats.hdf5
    stats/bmi/chr1.sumstats.hdf5    … stats/bmi/chr22.sumstats.hdf5
    families/pedigree.txt
    families/probands.txt
    phenotypes.tsv
    family_ld_biobank.sh

Use BGEN files with the same sample identifiers, genome build and alleles
used in GWAS. When BGEN files lack embedded sample IDs, place the matching
Oxford ``.sample`` file beside each BGEN with the same prefix. Keep genotyped parents and siblings in these files even when
they lack a phenotype. The pedigree has columns ``FID IID FATHER_ID MOTHER_ID``.
``families/probands.txt`` lists the eligible offspring IIDs, one per line.
The script's ``--keep`` applies to proband rows. A KING pair table can include
multiple rows for the same person. Count each
person once and preserve the ancestry composition of the intended analysis.

This example assumes both GWAS used the same eligible set and compatible
family designs. If eligibility differs materially, compute a reference for
each GWAS for the univariate fits. For a two-trait analysis using this
single-reference workflow, one option is to rerun both GWAS on the common
eligible set and scope the interpretation to it. Merely intersecting IIDs
after two different GWAS leaves their marginal effects unchanged.

Time one chromosome
-------------------

For isolated parent–offspring duos, phased genotypes allow the duo HMM to
infer transmission. An isolated unphased duo contributes no reference row.
The program also uses complete trios and full-sib families. To group relatives
across nuclear families, supply the KING IBD segment file and relatedness
cutoff used for the sparse GRM. The example below uses 0.05. With pedigree
grouping alone, omit the two GRM exports.

.. code-block:: bash

    export GRM_SEG=families/relatives.seg GRM_THRESHOLD=0.05
    export REFERENCE_MODE=split THREADS=2 PROBE_BLOCK=32
    export FAMILY_LD_SCRATCH=scratch
    bash family_ld_biobank.sh score 22

The script points both ``TMPDIR`` (including duo HMM temporary files) and
``--tmpdir`` (contrast scratch) at the selected disk. It saves the reusable cache in ``analysis/split/chr22.npz``.
``analysis/split/chr22.log`` records elapsed seconds (``real``), input genotype
records, retained background SNPs (``n_causal``), genotyped people, informative
proband rows (``n_rows``), counts by family type and reference-half sizes.
Retain the machine type, scratch volume, branch revision, BLAS thread settings, probe batch size and source genotype encoding with the pilot.
For measured timings and disk sizing see :ref:`family_ld_runtime`. The duo
HMM can scan input loci that a downstream scale manifest excludes.

To infer pedigrees from KING, set ``KING_FILE=families/relationships.kin0``
and ``AGESEX_FILE=families/agesex.txt`` in the environment. The kin0 relationship
file and the optional segment file serve different purposes. If all probands
belong to a single connected component, set ``REFERENCE_MODE=pooled`` and
repeat the pilot. This writes to ``analysis/pooled`` and estimates a squared
transfer from the full reference, which includes finite-sample LD noise.
Either reference mode permits the underlying GWAS to retain its sparse GRM.

Score the autosomes and fit both traits
---------------------------------------

The default scalar cache supports single-cohort fits. For shared-effect
meta-analysis across cohorts, agree on the background SNPs, allele scales,
reference mode, probe count and seed first. Set ``SHARED_SCALES`` to the common
scale manifest. The runner then passes ``--scale-file`` and ``--save-projections``.
Set ``PROBES`` and ``PROBE_SEED`` to the agreed values and regenerate the pilot
with those settings. See :ref:`family_ld_meta` for the manifest format and
matching requirements.

Keep the same settings as the successful pilot. The following command reuses
the completed chromosome 22 cache and scores the other 21 autosomes.

.. code-block:: bash

    bash family_ld_biobank.sh score {1..21}

Report each trait on the scale of its GWAS coefficients. For height in cm,
supply a variance in cm². For BMI in kg/m², supply a variance in (kg/m²)².
The example assumes one complete phenotype row per eligible person, equal
person weights and these raw GWAS units. Compute the observed marginal
variances in the reporting population. If the GWAS used a transformed trait,
use its corresponding phenotype column and scale. A variance of 1 applies
to a trait standardized to variance 1 in that reporting population.

.. code-block:: bash

    python - <<'PY' > phenotype_variances.txt
    import pandas as pd

    ids = pd.read_csv("families/probands.txt", header=None, dtype=str)[0]
    ph = pd.read_csv("phenotypes.tsv", sep="\t", dtype={"IID": str}).set_index("IID", verify_integrity=True)
    observed = ph.loc[ids, ["height_cm", "bmi_kg_m2"]]
    if ids.duplicated().any() or observed.isna().any().any():
        raise ValueError("Expected one complete height and BMI measurement per eligible IID")
    print(*observed.var(ddof=0))
    PY
    read -r HEIGHT_VARIANCE BMI_VARIANCE < phenotype_variances.txt
    export HEIGHT_VARIANCE BMI_VARIANCE
    bash family_ld_biobank.sh fit {1..22}

The fit uses 22 explicit cache paths and 22 native HDF5 summary files per
trait. Inspect ``height.h2.json``, ``bmi.h2.json`` and ``height-bmi.rg.json``
in the selected mode's output directory. ``n_test`` gives the number of
informative common tests, and ``matched`` counts allele mismatches. Verify
``n_blocks`` reflects the informative autosomes. In the bivariate output,
inspect ``seg_variance1``, ``seg_variance2``, ``seg_covariance`` and ``rg``
together with their delete-autosome SEs. Nonpositive genetic variance makes
the correlation undefined. The two ``seg_h2`` fractions quantify additive
variance from segregation within the observed parents divided by the chosen
phenotype variance.
