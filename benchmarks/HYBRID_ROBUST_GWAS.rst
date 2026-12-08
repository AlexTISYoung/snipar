Selective sibling imputation for phased GWAS
============================================

We compared full imputation with reserving sibling IBD inference and parental
imputation for families with at least three genotyped full siblings. Both
pipelines fit the robust direct genetic effect using the same phased BGEN,
map, pedigree, genotype QC and phenotypes. The full route used
``family.py --impute`` followed by ``gwas.py --robust --imp``. The hybrid route used
``family.py --impute --min-sibship-size 3`` followed by ``gwas.py --hybrid --imp``.
The latter command takes the full pedigree and fits the phased contrasts in
smaller families. It combines the estimates using their sampling covariance.

The whole-chromosome simulation contained 12,000 common HapMap3 variants
spanning 166.2 cM of chromosome 9. We generated founder gametes from 388
European 1000 Genomes reference donors and simulated 768 two-child, 128
three-child and 128 four-child families. Half had one typed parent and half
had neither. Half of each family type had a single phenotype, yielding 1,728
phenotyped offspring among 2,944 genotyped people. The input included 0.01
switch errors per cM and an independent 0.0005 chance of allele miscoding.
Both fits used the generating family and individual residual variances of
0.30 and 0.70.

Power and calibration
---------------------

Both pipelines estimated all 12,000 variants. The ratio of summed inverse
variances (hybrid/full) was 0.99986. The 10th and 90th percentiles of the
individual SNP ratios were 0.9954 and 1.0047. The two sets of direct-effect
estimates correlated at 0.9953 on the same simulated phenotype.

At 48 map-spaced loci we saved the true dosage before introducing errors.
For each locus, we set the causal effect to give full imputation 80% power
at a two-sided threshold of 5 × 10⁻⁸. Each paired fit received the same
effect and residual draws. We verified the production regression weights by
reproducing each association coefficient and its reported standard error.

.. list-table::
   :header-rows: 1

   * - Measure
     - Full
     - Hybrid
   * - Exact conditional power
     - 80.00%
     - 79.70%
   * - Power in 30,000 paired simulations
     - 80.03%
     - 79.72%
   * - Type I error at nominal 5%
     - 4.996%
     - 5.000%
   * - Empirical SD / reported SE
     - 1.0000
     - 1.0001

The paired power difference was −0.303 percentage points (Monte Carlo SE
0.011 points). The largest exact loss at the 48 loci was 1.78 points.
The mean coefficient response to a unit effect of the true genotype was
0.9966 for full and 0.9955 for hybrid, which helps explain the small power
difference despite nearly identical average nominal information. These power
estimates condition on this genotype panel and family mix.

We also compared the two imputation runs within the 256 shared large families.
The number of recovered parental alleles agreed in 99.957% of 3,069,842
family-by-SNP comparisons with a count in both files. Where both runs recovered
all four alleles, the robust parental dosage agreed in 99.988% of 2,240,797
comparisons. Restricting the preprocessing sample can therefore change some
large-family calls as well as the families that undergo imputation.

Runtime
-------

The selective run processed 1,152 sibling pairs across 256 large families.
Full imputation processed 1,920 pairs across 1,024 families. Parental HDF5
storage fell from 17.10 to 4.24 MiB. These file sizes exclude posterior and
other intermediate files. Timing includes the sibling HMM, parental imputation,
GWAS transmission inference and summary-statistic output. The input BGEN,
pedigree and map had already been prepared.

.. list-table:: Wall-clock seconds on Apple silicon, two native threads and one GWAS worker
   :header-rows: 1

   * - Stage
     - Full
     - Hybrid
   * - Sibling IBD and parental imputation
     - 27.24
     - 13.43
   * - GWAS
     - 9.54
     - 8.83
   * - End to end
     - 36.96
     - 22.31

Values are medians from three runs of each pipeline after warm-up, with
order reversed on the second repetition. Each total is measured for a complete
run. The full pipeline took 36.51–39.09 seconds and the hybrid pipeline
took 21.79–23.53 seconds. The median reduction was 39.6%, a 1.66-fold
speedup. Most of the saving came from preprocessing, which can be reused
across traits. The `machine-readable summary <results/chr9_hybrid_summary.json>`_,
`stage timings <results/chr9_hybrid_timings.tsv>`_ and
`paired power results <results/chr9_hybrid_power.tsv>`_ provide the numerical comparisons.

Reproduce the experiment
------------------------

Use the public inputs listed in the `founder panel manifest
<results/chr9_hybrid_founders.json>`_. Extract
``1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.9.l2.ldscore.gz``
from the HapMap3 archive and supply that chromosome 9 table as ``--hm3``.
Set ``VCF``, ``PANEL``, ``PEDIGREE``, ``MAP`` and ``HM3`` to those local paths.
From the SNIPar development checkout with its Python dependencies installed:

.. code-block:: bash

   export PYTHONPATH="$PWD:$PWD/benchmarks${PYTHONPATH:+:$PYTHONPATH}"
   export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=2
   WORK=$(mktemp -d)
   python benchmarks/prepare_hybrid_founders.py --vcf "$VCF" --panel "$PANEL" \
       --pedigree "$PEDIGREE" --map "$MAP" --hm3 "$HM3" --out "$WORK/input"
   bench=benchmarks/compare_hybrid_chr9.py
   python "$bench" --stage prepare --work "$WORK" --founders "$WORK/input/founders.npz"
   for rep in 0 1 2 3; do
       order=(full hybrid)
       if [ "$rep" -eq 2 ]; then order=(hybrid full); fi
       for mode in "${order[@]}"; do
           python "$bench" --stage pipeline --work "$WORK" --mode "$mode" --repeat "$rep"
       done
   done
   for mode in full hybrid; do
       python "$bench" --work "$WORK" --stage power --mode "$mode"
   done
   python "$bench" --work "$WORK" --stage report --output "$WORK/results"
