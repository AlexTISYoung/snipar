Parental genotype storage on whole chromosomes
==============================================

SNIPar offers two layouts in a chromosome-level HDF5 file. The default
stores parental dosages as gzip-compressed binary16 matrices. With
``family.py --impute --imputation-encoding allele-count``, a dosage such
as :math:`1+f_j` for one missing parent, or :math:`(a+f_j)/2` for two
missing parents with three of four alleles observed, can be stored in four
bits. Here :math:`f_j` is the counted allele frequency and :math:`a` is
the number of counted alleles among the three. Two family rows share each
byte at a marker. The encoder compares the reconstructed and original
binary16 bits, using a literal if they differ. A reference code can also
represent a hard-state dosage identical to its ordinary counterpart.
Observed and expected allele counts retain their own datasets. HDF5 indexes
the family-by-marker chunks, and a sorted SNP-ID index supports marker
lookup. Both layouts use the same GWAS and PGS ``--imp`` argument.
`HDF5 chunking and compression <https://docs.h5py.org/en/stable/high/dataset.html#chunked-storage>`_.

Cohorts
-------

* **Observed families, chromosome 22.** The NYGC 30× 1000 Genomes GRCh38
  call set yielded 594 disjoint nuclear families across five continental
  ancestry groups. Of these, 589 had one genotyped child and five had two.
  We withheld one parent's genotype in 592 families and both parents in
  two sibships. The unphased BED contained 1,191 observed people. Of
  1,066,557 source records, 36,569 SNPs had complete biallelic calls,
  passed the variant filter, had minor allele frequency at least 1% in the
  retained people, and were at least 750 bp apart. The panel spanned
  10.52–50.81 Mb. We inferred IBD once for the five sibling pairs and
  reused the same segments and posteriors across formats. The masked
  parents and their children are observed 1000 Genomes participants.
  `NYGC data collection <https://www.internationalgenome.org/data-portal/data-collection/1000genomes_30x/>`_.
* **Simulated siblings, chromosome 9.** The 2,048 two-child families had
  5,120 observed people, including one genotyped parent in 1,024 families.
  We simulated meioses using 503 Phase 3 European donors. Each family's
  two parents were assembled from four distinct donors in the same
  population. Donors could recur across families. Each sibling inherited
  independently recombined chromosomes. Across 24,000 common SNPs
  (0.041–141.123 Mb, 166.37 cM) the input included 0.01 statistical phase
  switches per cM and an allele error probability of 0.0005. We supplied
  the same phased BGEN, estimated sibling posteriors, segments and duoHMM
  parent-of-origin file to each imputation. All 49,152,000 family-marker
  positions were populated. `Phase 3 data collection
  <https://www.internationalgenome.org/data-portal/data-collection/phase3/>`_.

Measurements
------------

.. list-table:: Complete file and imputation timings
   :header-rows: 1

   * - Cohort
     - Storage
     - File (MB)
     - Writer (s)
     - Whole command (s)
     - Peak RSS (MiB)
   * - Observed chr22
     - Uncompressed float
     - 231.88
     - 0.27
     - 1.96
     - 370
   * - Observed chr22
     - Gzip float
     - 15.20
     - 0.35
     - 2.03
     - 348
   * - Observed chr22
     - Gzip allele-count
     - 6.52
     - 0.93
     - 2.60
     - 400
   * - Simulated chr9
     - Uncompressed float
     - 398.97
     - 0.44
     - 35.24
     - 637
   * - Simulated chr9
     - Gzip float
     - 59.41
     - 1.08
     - 35.83
     - 623
   * - Simulated chr9
     - Gzip allele-count
     - 36.79
     - 2.24
     - 34.71
     - 637

The uncompressed row is a single reference run. The compact representation
saved **57.1%** relative to compressed floats in the observed families and
**38.1%** in the simulated sibships. In the observed cohort 0.57% of ordinary
dosages were literal and 99.49% of hard-state dosages reused the ordinary
dosage. In the sibling cohort those fractions were 9.19% and 90.78%.
Literal fractions describe the codes actually stored, including tiles for
which the writer elected to store all entries literally.

.. list-table:: Warm-cache dosage reads in milliseconds
   :header-rows: 1

   * - Cohort
     - Storage
     - Ordinary scan
     - 24 families, all SNPs
     - All families, 256 SNPs
     - 24 families, 256 SNPs
     - Robust scan
     - Robust 24 × 256
   * - Observed chr22
     - Uncompressed float
     - 22.8
     - 13.2
     - 9.5
     - 8.6
     - 23.8
     - 8.5
   * - Observed chr22
     - Gzip float
     - 108.5
     - 97.2
     - 59.1
     - 57.7
     - 108.2
     - 56.1
   * - Observed chr22
     - Gzip allele-count
     - 173.6
     - 50.1
     - 59.0
     - 30.2
     - 333.8
     - 78.0
   * - Simulated chr9
     - Uncompressed float
     - 54.4
     - 20.8
     - 21.5
     - 18.1
     - 64.3
     - 17.7
   * - Simulated chr9
     - Gzip float
     - 345.5
     - 302.1
     - 239.4
     - 235.2
     - 298.3
     - 202.6
   * - Simulated chr9
     - Gzip allele-count
     - 474.1
     - 306.6
     - 243.9
     - 220.7
     - 890.7
     - 330.6

The compact format saved space in both cohorts. Decoding slowed full scans
on this machine. In the observed cohort it nearly halved the time for the
small ordinary dosage lookup. Reading the robust dosage can require a
second decode for cells that reference the ordinary channel. The bounded
HDF5 chunks also mean that scattered rows and columns can touch much of
a chromosome file.

.. list-table:: Chromosome 9 downstream commands
   :header-rows: 1

   * - Workflow
     - Input
     - Wall time (s)
     - Peak RSS (MiB)
   * - GWAS
     - Gzip float
     - 4.61
     - 386
   * - GWAS
     - Gzip allele-count
     - 4.87
     - 357
   * - PGS
     - Gzip float
     - 1.84
     - 295
   * - PGS
     - Gzip allele-count
     - 1.83
     - 318

GWAS analyzed 24,000 markers in batches of 256 for 4,096 phenotyped
offspring. PGS used a fixed 256-SNP panel, then fit the score models. PGS produced 5,120 score rows
and used the 4,096 phenotyped offspring for its regressions. Both
used two threads and a common observed BED. GWAS used one worker. The times
include process startup and all command outputs (three measured runs per
format after warmup). GWAS summary statistics and covariance arrays,
PGS scores, effects and covariance estimates matched exactly between formats.
Across the two cohorts the storage check compared 283,495,944 dosage and
allele-count values, including the stored bits of missing values.

The larger run also found 129 marginal IBD probabilities one float32
rounding step above one among 49,152,000 sibling-marker distributions.
The phased HMM now bounds the marginal after summing the hidden-state
probabilities. Both imputation layouts used the original, identical
sidecar through the corrected reader. It corrected those 129 entries in
memory and preserved every other stored probability. Repeating the whole
chromosome HMM with the same seed produced exactly the corrected values
for all 147,456,000 state probabilities. Hard segments and duoHMM labels
also matched.

The measurements used a 16 GiB arm64 Mac with Python 3.12, NumPy 2.5.5,
h5py 3.16 and HDF5 2.0. Both compressed formats used gzip level 1. The
uncompressed float file is the current tiled layout with compression
disabled. File size includes dosage and count fields, family and variant
identifiers, the SNP index, and HDF5 overhead. MB means 1,000,000 bytes.

The writer timer covers the production imputation block writer, index
construction and HDF5 close. This includes packing, compression and buffered
writes. The whole-command timer starts before SNIPar is imported and ends when
the imputation command returns. IBD inference is excluded because all runs
reused the same inputs. Each compressed format used three fresh timed
processes, four imputation threads and one chromosome process, with a warm
OS file cache and existing JIT cache. The minimum requested imputation block
counts were 12 for chromosome 22 and 24 for chromosome 9. Peak RSS is the
highest main-process resident set size recorded by the OS. The read driver
reopened the HDF5 file for each query, used the public SNIPar reader,
randomized query order, discarded one warmup, then took the median of five
measurements. Full scans used 256-marker batches. Sparse requests sampled
24 families or 256 markers without replacement, seed 182. Times reflect
local warm-cache reads and do not characterize cold disk or network access.

Reproduction
------------

Use the source checkout's Python environment. For chromosome 22, the three
download commands in `EUR_1000G.rst <EUR_1000G.rst>`_ supply the GRCh38 VCF,
pedigree and map. For chromosome 9, download the Phase 3
`chr9 VCF <https://s3.amazonaws.com/1000genomes/release/20130502/ALL.chr9.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz>`_,
`sample panel <https://s3.amazonaws.com/1000genomes/release/20130502/integrated_call_samples_v3.20130502.ALL.panel>`_
and `SHAPEIT GRCh37 map <https://raw.githubusercontent.com/odelaneau/shapeit/c34d4db3e99a2f7e23deb727671ae260901a5886/resources/maps/b37/chr9.b37.gmap.gz>`_.
The fixture generators use the public genotype inputs directly:

.. code-block:: sh

   python benchmarks/prepare_observed_storage.py chr22.vcf.gz pedigree_population.txt chr22.map.gz observed
   python benchmarks/prepare_storage_chromosome.py --vcf chr9.vcf.gz --panel phase3.panel --map chr9.b37.gmap.gz --out simulated

Use a fixed seed for the LD subsample. Run from the checkout, with the
genotype and output prefixes set as below:

.. code-block:: sh

   python -c 'import numpy as np, runpy; np.random.seed(20261202); runpy.run_module("snipar.scripts.family", run_name="__main__")' \
       --bed observed/chr_22 --pedigree observed/pedigree.txt --map observed/map.txt --chrom 22 \
       --ibd --posterior --threads 1 --out observed/fixed_@
   python -c 'import numpy as np, runpy; np.random.seed(20261202); runpy.run_module("snipar.scripts.family", run_name="__main__")' \
       --bgen simulated/observed_9 --pedigree simulated/pedigree.txt --map simulated/map.txt --chrom 9 \
       --ibd --posterior --p_error .001 --threads 4 --out simulated/fixed_@

For example, the following writes and profiles the two observed-family
files. For the chromosome 9 experiment use ``--bgen simulated/observed_9``,
chromosome 9, its pedigree and map, ``--chunks 24``, its fixed IBD prefix,
and ``--parent-origin simulated/fixed_@.ibd.origin.hdf5``. To create the raw
reference use ``--imputation-encoding float --output-compression none``.

.. code-block:: sh

   for encoding in float allele-count; do
       python benchmarks/profile_imputation_writer.py "observed/${encoding}.json" -- \
           --impute --bed observed/chr_22 --pedigree observed/pedigree.txt --map observed/map.txt \
           --chrom 22 --ibd-input observed/fixed_@.ibd --ibd-posterior observed/fixed_@.ibd.posterior.hdf5 \
           --chunks 12 --threads 4 --imputation-encoding "${encoding}" --out "observed/${encoding}_@"
   done
   python benchmarks/profile_imputation_storage.py observed/float_22.hdf5 observed/allele-count_22.hdf5 \
       --variants 256 --families 24 --batch 256 --repeats 5 --details
   python benchmarks/profile_storage_downstream.py simulated/observed_9.bed simulated/pedigree.txt \
       simulated/float_9.hdf5 simulated/allele-count_9.hdf5 downstream

These commands require the checkout on ``PYTHONPATH`` or its installed wheel.
The read driver compares the logical dtype and every bit in all four
family-by-marker fields as well as family and marker axes before timing.
Use ``--channel robust_imputed_par_gts`` to time hard-state dosage access.
The downstream driver generates a quantitative phenotype and 256 SNP
weights with seed 93271, then verifies the GWAS and PGS outputs of both
files. `Raw measurements <results/parental_imputation_storage.json>`_.
