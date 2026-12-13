# Human autosomal crossover grid

Each row represents one locus with weight 1/L. `bp` gives its physical midpoint on the GRCh38 map grid. `paternal` and `maternal` give cumulative distances in Morgans, and `morgans` gives their arithmetic mean. Use differences **within** each chromosome and restart independently on the next chromosome. Using the mean map in a nonlinear recombination model can yield different probabilities from averaging sex-specific probabilities.

| File | Loci | Width range (Mb) | Mean map (M) | Paternal (M) | Maternal (M) |
| --- | ---: | ---: | ---: | ---: | ---: |
| [coarse.tsv](coarse.tsv) | 704 | 3.778–4.000 | 32.6308 | 23.8846 | 41.3770 |
| [human.tsv](human.tsv) | 1,408 | 1.944–2.000 | 33.6695 | 25.5058 | 41.8333 |
| [fine.tsv](fine.tsv) | 2,816 | 0.983–1.000 | 34.1618 | 26.3172 | 42.0064 |
| Full map boundaries | | | 34.6556 | 27.1290 | 42.1822 |

Each grid length sums distances between the first and last locus on each autosome. The half-bins beyond those markers explain the shorter spans, particularly where paternal rates are high near chromosome ends. The grid approximates the physical distribution of loci. It does not model fine-scale hotspots or variation in genotyping coverage.

## Sources and construction

The sex-specific crossover rates come from [Halldorsson et al., Science (2019)](https://doi.org/10.1126/science.aau1043). [Palsson et al., Nature (2025)](https://doi.org/10.1038/s41586-024-08450-5) combined these existing crossover maps (their reference 1) with new non-crossover maps. We use only the `cMperMb` crossover column in the [deCODE supplementary tables](https://github.com/DecodeGenetics/PalssonEtAl_Nature_2024/tree/main/data/maps), [release v1.0.0](https://raw.githubusercontent.com/DecodeGenetics/PalssonEtAl_Nature_2024/v1.0.0/README.md). SNIPar's `tools/prepare_decode_crossovers.py` sums the rates over successive 1 Mb steps to obtain cumulative cM at bin boundaries. Source SHA-256 digests are listed below.

| File | SHA-256 |
| --- | --- |
| `maps.pat.tsv` | `12f61601315a31c1dd59839a9d2fc1076c3bfc8840a34dccfad3fd4134595fcf` |
| `maps.mat.tsv` | `060580365d0629b340ac54ba958f39654ee51a6359db839cde55d0eb81577d49` |
| `snipar/util_data/decode_map/crossovers.tsv` | `a035dde4143666ad084f7c553e5c75cd538bf11848c40a10979044c69482a03e` |

1. Retain each autosome's span between the outer boundaries of its first and last 1 Mb windows with positive crossover rate in either sex. This trims 18, 19, 22, 13 and 16 Mb from the starts of chromosomes 13, 14, 15, 21 and 22 respectively. The retained map covers 2,785 Mb, including internal flat segments. The boundaries are defined by the map's 1 Mb grid and approximate physical chromosome ends.
2. Assign the integer part of L times each chromosome's share of this span. Allocate remaining markers by descending fractional remainder, breaking ties by chromosome number. Divide each chromosome into equal-width bins and round midpoints to the nearest bp, ties to even.
3. Linearly interpolate each sex's cumulative map at these positions in Morgans (100 cM = 1 M), then compute the mean. The output retains 12 decimal places.

## Reproduce

Run from this directory with NumPy and a SNIPar installation containing `snipar.sex_maps.TABLE`. With only NumPy installed, append `--source /path/to/crossovers.tsv` to each command. The script checks the source digest before generating a grid.

```sh
python grid.py --loci 704  --out coarse.tsv
python grid.py --loci 1408 --out human.tsv
python grid.py --loci 2816 --out fine.tsv
```

Each command prints the grid statistics and SHA-256 digest for comparison with [summary.json](summary.json). The three files were independently checked for exact allocations and rounded midpoint positions, monotonicity on all 22 autosomes, and agreement with decimal interpolation to within 5 × 10⁻¹³ M.
