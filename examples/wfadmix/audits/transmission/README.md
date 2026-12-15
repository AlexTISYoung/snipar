# Selection into mixed unions and a within-family linkage reversal

Read the [12-page methods note](transmission.pdf) or edit its [LaTeX source](transmission.tex). All populations and traits are simulated. The [empirical crossover maps](map/README.md) contain aggregate rates. No participant genotypes, haplotypes or phenotypes are required.

## What the experiment answers

For a simulated gap of 1 founder phenotype SD, only 2.43% of proposed A–B unions initially form in the main model. Their genetic gap is 0.661. After 20 generations 63.2% of people still have one source throughout their pedigree. The genetic and phenotypic gaps between those sources have risen to 1.215 and 1.217.

The within-family slope per 100 percentage points of A replacing B is 0.658 in that experiment, 0.803 with additional backcrosses and 1.098 in a common mating pool. The outcome depends on which families still segregate ancestry and on the history of associations on the same and opposite homologs. The three scenarios do not estimate effects in any particular population.

The note derives the departure of selected founders from their source means on page 2, the exact conditional transmission slope on page 3 and its time recursion on page 4. A two-locus example on page 5 proves that the linked slope can exceed one when the same-site contrast is below one. Page 6 derives a bound under repeated entry and random pairing among residents. Pages 7–12 present the simulation, controls, reconstruction and limitations.

## Verify the supplied results

Run commands from this folder. Python 3.10 or later and a C++17 compiler suffice for these checks. Use a fresh scratch directory for binaries and new runs.

```sh
set -eu
d=$(mktemp -d)
python3 src/two_locus.py
python3 src/check.py
c++ -std=c++17 -O3 -ffp-contract=fast src/dense.cpp -o "$d/dense"
"$d/dense"
```

The first script enumerates all gametes using exact rational arithmetic for 30 parameter combinations. The second checks 5,024 saved population snapshots, matched F1 histories, source balance, time recursion and bin sums. The C++ check compares linear-time recursions with dense multiplication on all four grids and all three map columns. It also draws 25,000 gametes from one fixed parent.

## Rebuild the note

The PDF compiles directly from the included tables and vector figures with a full TeX Live installation. The tested version is TeX Live 2022. This command writes auxiliary files into the scratch directory.

```sh
latexmk -pdf -halt-on-error -outdir="$d" transmission.tex
```

To redraw figures and generated LaTeX tables from the supplied summaries, run `python3 src/figures.py` with NumPy and Matplotlib first. Some prose and the reconstruction table contain the reported run's fixed numbers. Review these when using different inputs or a different random number library.

## Replay every generation

The C++ simulator has no third-party runtime dependencies. Python orchestrates one process per population. NumPy runs the projections. Matplotlib produces the figures. The results directory will be refreshed. Keep a copy of the supplied aggregates when comparing platforms.

```sh
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
python3 src/run.py --scratch "$d/full" --workers 4
python3 src/analyze.py --scratch "$d/full"
python3 src/check.py
python3 src/figures.py
latexmk -pdf -halt-on-error -outdir="$d" transmission.tex
```

Use `--limit 1` with the first command to smoke-test the 14 settings. Remove the limit and rerun in the same scratch directory to finish before analysis. The driver caches complete replicates and checks the input digest. A source, parameter or grid change requires a fresh scratch directory. Use a fresh directory when changing compiler or platform too. The supplied run used Apple clang 21 with libc++ on arm64. C++ library implementations of normal sampling and shuffling can change the exact random stream. Compare Monte Carlo uncertainty across platforms. Allow about 0.5 GB of RAM per concurrent full-sized population and about 10 MB of scratch for summaries. A full replay took several minutes on a multicore Apple Silicon machine. No cluster or network is needed.

## Reading the files

* [Simulation settings and seeds](src/run.py) define 628 twenty-generation histories across 14 settings. `bridge` reuses the first 48 `flow` seeds through F1. The other runs use distinct seeds. The last F19 adults transmit to F20. F20 has source means only.
* [Simulation](src/forward.cpp) tracks both copies of each marker and resamples the same intact stretches for ancestry and inherited residuals. `flow` uses phenotype-dependent departures and assortment within sources and among mixed descendants. `entry` randomizes remaining pairings within pools. `neutral` uses unselected departures. `slower` reduces contact. `back` permits admixed partners. `joint` uses a single pool, `pulse` stops assortment after the first round, and `bridge` switches from `flow` to the common pool after creating F1. Suffixes and map names identify reproductive role or resolution checks.
* [Summary](results/summary.tsv) contains the mean, Monte Carlo SE and contributing count by adult generation and setting. [Snapshots](results/replicates.tsv) give selected generations per replicate. Each row represents a whole population. The `adult` column names the transmitting generation, so read row 19 for the F20 slopes. Undefined fields are `nan`. The counts for some auxiliary direct-union statistics can fall to zero as the last single-source lineages disappear.
* `source_fraction` counts remaining single-source people. `A_G`, `A_P`, `B_G` and `B_P` are their pre-pairing means. `cross_G` and `cross_P` are the gaps among new A–B couples, and `stay_G` and `stay_P` describe the adults paired within source. `entry_rate` counts direct A–B pairs per source adult in the separate-pool model, or per couple in the common pool. `back_rate` is the additional fraction of each source paired with an admixed person. `back_G` and `back_P` refer to the source partners in these unions and are coded zero in the simulation when no backcross occurs.
* `tag` compares source-labeled copies across the entire population. `local` is the same-site contrast. `beta` is the conditional transmission target. `wedge` is their paired difference, beta minus local. `sib_p` and `sib_g` are realized sibling slopes for phenotype and additive value. `C`, `T` and `D` are kernel-weighted moments from equation 7. `dC` predicts the conditional one-step change for a shared map. `gam_var` is the mean of the conditional variances of one parent's contribution to offspring ancestry.
* `newshare` measures the fraction of transmission variance from direct A–B offspring. `new_beta` and `old_beta` partition these parents from all others. `entry_pred` and `entry_new` use the shared-map random-resident formula in equation 13. This model applies to `entry`. In other cells the output is a comparison under changed assumptions.
* [Reconstruction](results/reconstruct.tsv) uses [the earlier four-chromosome summaries](results/previous.tsv), included from the SNIPar WFAdmix mating study, and the new experiments. The earlier study used 192 populations under joint matching. [Distance bins](results/distance.tsv) correspond to Table 3 and [cohort weights](results/age.tsv) to Figure 2. [Analysis code](src/analyze.py) contains the recurrences and balance checks.

The simulator is a methods example. It assumes exact local ancestry, additive segment contributions and fresh independent environmental noise. It neither estimates an ancestry effect in people nor changes the SNIPar estimator.
