SNIPar audit and performance
============================

The `whole-chromosome parental genotype storage benchmark <IMPUTATION_STORAGE.rst>`_
compares four-bit allele-count encoding with compressed floating-point HDF5
using observed 1000 Genomes families and a simulated sibling cohort.

The `observed and imputation-based robust GWAS benchmark <OBSERVED_ROBUST_GWAS.rst>`_
compares direct effect estimates against simulated effects, family-design
coverage and end-to-end timings on the phased tutorial data.

The `hybrid GWAS chromosome 9 benchmark <HYBRID_ROBUST_GWAS.rst>`_ compares the
power and runtime of imputing only larger sibships with imputing every family.

The baseline is ``154573ad189021692418c6a4422e1bdb1fead6d3`` on ``master``.

Family LD score construction
----------------------------

The `family LD timing series <results/family_ld_reference_timings.tsv>`_ contains 33 runs of
``family_ld.py score``. The synthetic pedigree has 45% sibling rows, 50% isolated duos and
5% complete trios. At 36,000 probands the phased BGEN contains 57,600 genotyped individuals.
The BED comparison uses the same genotypes and retains 18,000 probands because isolated duos
require phase. ``source_sites`` counts loci available to the duo HMM; ``n_causal`` counts loci
retained for the LD calculation. Each row records the input size and total wall time. Profiled
rows also separate the duo HMM, dosage reads and the projection kernel.

With 256 probes and two threads, the 16,384-site BGEN took 181.4 s with the default probe
block of 32, and 71.0 s with a block of 128. The two calculations agreed to within
:math:`2\times10^{-15}` for the full LD scores. These single-chromosome measurements used a
16-GiB Apple M2 Pro and local storage. Available memory, BLAS, genotype encoding and working
disk throughput affect extrapolation. The `run environment <results/family_ld_reference_timings.json>`_
records the package versions and timing conventions. Wall times include CLI startup and exclude
the synthetic file generation. The first run may include JIT compilation.

From the repository root on Linux or macOS, use the Python environment where ``family_ld.py``
is installed. ``--work`` keeps fixtures, score caches and logs for the comparisons. Use a fresh
timing table when starting a new series. These commands reproduce the configurations above.

.. code-block:: sh

   run_dir="${TMPDIR:-/tmp}/snipar-family-ld-benchmark"
   bench() { python benchmarks/benchmark_reference_cli.py --work "$run_dir" --out "$run_dir/timings.tsv" "$@"; }
   bench
   bench --rows 36000 --sites 8192 16384 --formats bgen --repeats 1
   bench --rows 36000 --sites 8192 --formats bgen --score-sites 2048 --repeats 1
   bench --rows 36000 --sites 2048 --formats bgen --bits 8 --repeats 1
   bench --rows 36000 --sites 2048 --formats bgen --extra-people 144000 --repeats 1
   bench --rows 36000 --sites 16384 8192 --formats bgen --probe-block 128 --repeats 1
   bench --rows 36000 --sites 2048 --direct-only --repeats 1

For a quick installation check, run ``bench --rows 400 --sites 128 --probes 16 --repeats 1``.
Repeat it with ``--direct-only`` to compare every cached array with the uninstrumented CLI.

Reproducing the command profiles
--------------------------------

Use the same Python environment for both checkouts. Compile the extensions in
both source trees with ``python setup.py build_ext --inplace``, or use unpacked
wheels as source trees. Install R, ``lme4`` and ``numDeriv`` for the binary PGS
workload. PLINK is used by the documented workflow tests and is independent of
the profiler.

.. code-block:: sh

   python benchmarks/profile_cli.py --source /path/to/master --output /tmp/snipar-master
   python benchmarks/profile_cli.py --source /path/to/audit --output /tmp/snipar-audit
   python -m pstats /tmp/snipar-audit/gwas.prof

The profiler runs every installed command and two Python example helpers. It
uses bundled tutorial inputs and generates a seeded BED trio dataset for the
RDR command. It performs a warm-up, three timed subprocess runs, and a separate
``cProfile`` or ``Rprof`` run. Each output directory contains the arguments,
timings, exit codes, logs, and profiler files. Run the two series on an idle
machine for a controlled comparison. Compiled code executes inside the caller
recorded by ``cProfile``.

Selected workload results
-------------------------

These are individual Apple Silicon measurements on Python 3.12, using the same
input, command, and threads for each row. Wall-time results are warm medians.
Uncertainty and scaling depend on the cohort, file format, genotype layout,
and model. The cold-profile entries include Python and JIT startup costs.

.. list-table::
   :header-rows: 1
   :widths: 55 15 15 15

   * - Workload
     - Baseline
     - Audit
     - Speedup
   * - IBD and LD export, 2,014 sibling pairs by 1,000 variants, 2 threads
     - 9.76 s
     - 0.62 s
     - 15.8×
   * - Unphased imputation, 2,000 families by 1,000 variants, 10 chunks
     - 1.85 s
     - 0.91 s
     - 2.0×
   * - Forward simulation, 3,000 families, 1,000 loci and five AM generations
     - 15.70 s
     - 2.04 s
     - 7.7×
   * - Sibling-difference GWAS, 4,028 people by 1,000 variants, one worker
     - 5.12 s
     - 2.35 s
     - 2.2×
   * - Genotype matrix export, 1,200 probands by 1,200 variants
     - 12.01 s
     - 1.54 s
     - 7.8×
   * - Quantitative PGS with BED, observed pedigree and the default AM fit
     - 6.97 s
     - 2.04 s
     - 3.4×
   * - Binary PGS, 1,496 complete cases
     - 1.93 s
     - 1.62 s
     - 1.2×
   * - Correlation on 15,000 variants with common sampling covariance
     - 2.03 s
     - 1.51 s
     - 1.3×
   * - Correlation including LD from real BED, 1,000 variants, cold profile
     - 47.62 s
     - 6.86 s
     - 6.9×
   * - RDR GCTA export, 1,500 observed trios by 1,000 variants
     - 1.04 s
     - 0.88 s
     - 1.2×

For the first row, run the tutorial IBD command with ``--threads 2 --p_error
.001``. The imputation workload uses its BED and IBD output with 10 chunks.
The simulation command uses ``--nfam 3000 --n_am 5 --r_par 0.5 --impute
--save_par_gts``. The GWAS row uses the bundled tutorial BED, phenotype and
pedigree files, with ``--sib_diff --vc_list 0.5 0.5 --cpus 1 --threads 1``.
For the genotype matrix row, generate 600 families with two parents and two
children at 1,200 variants, and run ``gts_matrix.py`` with the BED and the
pedigree. The PGS comparison uses the same bundled tutorial BED, pedigree,
weights and phenotype as inputs and includes the paired regression with AM
adjustment.

The branch improves the compiled heterogeneous-covariance correlation kernel.
For 900,000 variants the two-effect kernel took 49 ms on baseline and 35 ms on
the branch. The three-effect kernel took 104 ms and 97 ms. End-to-end timing on
15,000 heterogeneous variants varied under concurrent tests, with medians of
2.57 s on baseline and 2.97 s on the branch and identical estimates. A
separate comparison using identical tutorial summary statistics and LD scores
gave 1.49 s on both branches over five timed runs per checkout. The data copy
command is dominated by the operating
system's native copy at about 55 ms end to end. The tutorial effect
comparison helper took about 166 ms in each run. The BED phenotype
example completed in 0.70 s after the master command failed on an obsolete
import.

Output throughput trades some disk space for CPU time. The genotype matrix
benchmark grew from 1.13 MB to 1.67 MB with gzip level 3 and shuffle. The
simulation segments in the larger benchmark grew from 9.7 MB to 12.0 MB. The
RDR HDF5 path now completes, and the GCTA path writes the variant-count files
alongside the relatedness matrices. Row-blocked Gram products bound temporary
matrix memory. A pre-audit HDF5 run failed while serializing the pedigree, so
it has no successful baseline wall time. The benchmark script also measures
the tutorial's effect comparison helper and the repaired BED phenotype example.

Audit coverage
--------------

* Genotype readers and I/O. Regressions cover sample order, ID zero padding,
  duplicate SNPs, BED chromosome metadata, imputation controls, fixed-width and
  UTF-8 strings, phased and unphased dosages, current-but-corrupt BGEN indexes,
  and native backend fancy indexing. BED reads only the needed proband and
  parent rows when the design has no sibling term.
* IBD, maps, pedigrees, LD and imputation. HMM transitions and emissions are
  reused across sibling pairs, LD pair moments avoid repeated array passes,
  and native imputation reuses IBD segment lookups and thread-local counters.
  Regressions check HMM paths and LD against independent references, shuffled
  BED/BGEN and PC alignment, missing calls, phased chunk outputs, parallel
  counters and chromosome batches.
* GWAS, sparse mixed models and genotype matrices. Tests compare GLS and the
  robust covariance to dense reference calculations, cover REML, singular
  variants, cohort and covariate selection and group alignment, and check
  batched outputs. GWAS reuses factorization and nuisance covariate projections
  where the design permits. Single-worker jobs run in-process. Affected GWAS
  coefficients can change where the previous implementation used the wrong
  projection or covariance.
* Scores and correlation. Tests cover masking, allele and SNP matching, sample
  order across batches, complete-case regression, clustered uncertainty and
  independent covariance and gradient oracles. The common-covariance
  correlation path computes its exact solution and deletion fits from
  sufficient statistics. Binary PGS retains the Laplace model and computes
  family score derivatives analytically. A generated 8,000-person,
  15-covariate run completes in about 10 seconds after the master fit failed
  during post-fit finite differences.
* Simulation and examples. Tests check packed meiosis, streamed output, and
  the alignment of founder genotypes and pedigree in a one-generation
  parental export. The four source-only research simulation
  scripts were also profiled on small workloads. Plot-enabled research paths
  require optional Matplotlib. The largest structured simulation defaults
  require a separate large-memory timing run.
* Packaging and architecture. The existing platform dependency markers are
  retained. Distribution CI exercises help for every installed Python command.
  The audit locally exercised both BGEN backends on Apple Silicon and ran
  native extension smoke tests with x86-64 Python under Rosetta. Linux, Windows,
  and the full Python wheel matrix are covered by the CI configuration.

Dependencies considered
-----------------------

PySnpTools uses the Rust ``bed-reader`` decoder for its default BED reads. Using
its sample and variant selection avoids a second genotype reader dependency.
Both existing BGEN packages wrap compiled readers, with the installed backend
chosen according to wheel availability. The changes improve access patterns
and add coverage for both backends. See the `PySnpTools documentation
<https://fastlmm.github.io/PySnpTools/>`_, the `bed-reader Rust API
<https://docs.rs/bed-reader/latest/bed_reader/>`_, the `bgen-reader documentation
<https://bgen-reader.readthedocs.io/en/latest/>`_ and the `native BGEN reader
<https://github.com/jeremymcrae/bgen>`_.

The ``lme4`` performance notes identify the quadratic number of post-fit
finite-difference evaluations and list alternative fitters. The new code
retains ``lme4`` fitting and uses analytical family scores and an observed
information calculation with a linear number of score evaluations. The R
suite compares those calculations with independent finite-difference oracles
for interior and boundary fits. See the `lme4 performance guide
<https://cran.r-project.org/web/packages/lme4/vignettes/lmerperf.html>`_.

Exact-output optimization of the family pipeline
-------------------------------------------------

The baseline is ``4a374b5``. This comparison uses the phased and unphased
chromosome 22 panels in `SIBLING_IBD_EVALUATION.rst <SIBLING_IBD_EVALUATION.rst>`_.
Candidate changes were benchmarked independently before combining them.
All comparisons use the same seed, marker filters, thresholds, and thread
limits. This follows the isolated experiments and exact output gates in
`auto-optimize <https://github.com/jmschrei/auto-optimize>`_.

* Packed BGEN decoding combines validation, sample selection, bit extraction,
  and probability lookup in a compiled loop. On 29,021 markers with one
  thread, the warm read fell from 0.546 to 0.169 s for 92 of 740 samples and
  from 0.695 to 0.263 s for all 740 samples. The returned float32 bit patterns
  matched exactly.
* Phased IBD emissions use scalars for the four haplotype comparisons.
  The labeled decoder uses log emission weights directly. On four
  28,413-marker pairs per group, the collapsed decoder took 44.1% less
  time with zero genotyped parents, 25.6% less with one, and 25.5% less
  with two. Hard paths, IBD-count marginals, full state marginals, and
  switch posteriors matched bitwise across all 120 pairs.
* Packed LD uses three population counts per dosage product and caches
  centered variances when samples are fully called. The cache uses eight
  bytes per retained marker. On 29,021 markers, the kernel took 5.2% less
  time with 240 complete rows and two threads, and 7.0% less with 1,000
  complete rows and four threads. Timings with 0.5% missing calls were
  within run-to-run variation. LD scores matched bitwise in each case.

To reproduce the full command comparison, use two compiled checkouts or
unpacked wheels in the same Python environment. The phased BGEN arm uses
the prepared Beagle BGEN files from ``benchmark_ibd_imputation.py run``.

.. code-block:: sh

   python benchmarks/compare_family_pipeline.py /path/to/evaluation \
       /path/to/baseline /path/to/candidate /tmp/family-comparison --rounds 3

The runner alternates warm timed invocations. It compares the set of
output files, the decompressed bytes of gzipped outputs, and the shape,
dtype, and bits of HDF5 datasets and attributes. It keeps the warm-up
outputs and records each run's arguments, timings, and digests.

The following medians are from three paired warm runs per workload on
Apple Silicon with Python 3.12 and two threads. All three workflows infer
IBD, write the hard calls and marginals, and impute parents. The VCF workflow
also exports parent-of-origin haplotypes. Every measured output passed
the exact comparison.

.. list-table::
   :header-rows: 1

   * - Workload
     - Baseline seconds
     - Optimized seconds
     - Baseline RSS (MiB)
     - Optimized RSS (MiB)
   * - Phased VCF, 120 sibling pairs
     - 12.455
     - 10.470
     - 587.0
     - 589.8
   * - Phased BGEN, 1,200 sibling pairs
     - 48.437
     - 42.550
     - 633.0
     - 600.5
   * - Unphased BED, 120 sibling pairs
     - 4.491
     - 4.543
     - 473.7
     - 493.8

The phased runs took 15.9% and 12.2% less elapsed time, respectively. BED
timings overlapped across the trials. RSS is the sampled peak of the
command process.

Exact-output optimization beyond the family pipeline
----------------------------------------------------

This round compares with ``0c9c86c``. The optimizations operate at different
stages of the workflows.

* GWAS traverses marker-major genotype designs in 32-SNP blocks. Each SNP
  retains the original family and sample accumulation order. The text
  writer formats the existing NumPy scalars directly. For a 600-person,
  7,200-marker design the information kernel fell from 125 to 60 ms. The
  summary-statistics checks covered separate parental effects, sibling
  differences, and parental sums with sibling effects.
* Grandparental PGS uses indexed array operations to copy observed scores
  and impute from centered parental scores. Masked cases retain the original
  scalar calculations. The grandparent calculation fell from 1.034 to 0.232 s
  for 150,000 scored rows, about 96,000 of them eligible for grandparents.
* Simulation keeps complete diploid dosages in int8 during BED export and
  imputation. The IBD segment writer stages bounded blocks of text and
  overlaps compression with formatting when multiple threads are available.
  A comparison helper seeds Python, serial Numba, and the Numba workers.
* Genetic correlation checks one representative covariance when the
  sampling matrices have identical bits. The Gaussian product kernel
  specializes its inner loops for two and three effects while preserving
  arithmetic order. The complete three-effect API fit fell from 0.437 to
  0.116 s with 500,000 SNPs, common sampling covariance, and 50 jackknife
  blocks. At 250,000 SNPs, the common-covariance CLI timings overlapped
  because they also include parsing and process startup. All five output
  files matched in both the common and heterogeneous CLI comparisons.

The table gives medians over three alternating warm measurements on Apple
Silicon and Python 3.12. GWAS and PGS times include process startup and
output I/O. Simulation times cover the seeded command body and file output.

.. list-table::
   :header-rows: 1

   * - Workload
     - Baseline seconds
     - Optimized seconds
     - Elapsed time reduction
   * - Family GWAS, 600 people and 29,021 input variants
     - 3.244
     - 3.035
     - 6.4%
   * - Grandparental PGS, 140,000 scored people and 48 variants
     - 3.243
     - 2.641
     - 18.5%
   * - Unlinked simulation, 3,000 families and 1,200 loci
     - 2.320
     - 1.693
     - 27.0%
   * - Linked simulation, 250 families from phased chromosome 22
     - 1.612
     - 1.060
     - 34.2%

The GWAS uses the 1000 Genomes-derived five-sibling panel from
`SIBLING_IBD_EVALUATION.rst <SIBLING_IBD_EVALUATION.rst>`_, with covariates,
``--vc_list .4 .6 --batch_size 8192 --cpus 1 --threads 1``. The linked
simulation uses that panel's Beagle BGEN with 400 causal variants, one
random and one assortative mating generation, ``--r_par .3``, parental
genotype output and phased imputation. The unlinked case uses three
assortative mating generations with ``--r_par .5`` and both imputation
outputs. The PGS fixture has 60,000 two-sibling families and a genotyped
grandparental pair for the first 20,000 fathers. It runs with
``--grandpar --threads 2``. Both simulations use two threads and reset the
Python and Numba random streams before every call.

The compared payloads include HDF5 arrays and attributes, PGS text, and
all 13 linked and 14 unlinked simulation output files. Compressed text
files are compared after decompression.
