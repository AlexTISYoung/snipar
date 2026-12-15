# Three checks on within-family ancestry inference

These simulations examine three different reasons why a fitted coefficient can differ from a source contrast. Read the worked examples before choosing the predictor or an ancestry screen. None of the outcomes is an observed human phenotype.

| Question | Experiment | Main result in this simulation |
| --- | --- | --- |
| Does a family PC test identify an ancestry effect? | [PC1 transmission](pc/README.md) | With a deliberately PC-aligned genetic signal centered at every local source, a duo PC1 test rejected zero 45.2% of the time. The true AFR-for-EUR fraction test rejected 4.4%. |
| Can matching on phenotype change the transmission target? | [Source selection at mating](mating/README.md) | In the joint matching example a founder gap of 1 SD became 0.757 SD among mixed couples. The F2 transmission target was 0.755 SD per full replacement. |
| Does removing apparent low admixture remove false signal? | [Local ancestry screening](lai/README.md) | A 1% parental threshold kept only 41 of 250 single-source histories but retained every one of the 26 with an inferred deviation above 0.01. |

The PC result is about the difference between two predictors. The mating simulation assumes exact ancestry and tests how parents become informative. The screening example measures errors in inferred tracts. Their numerical results apply to the particular simulations. The source names identify reference pools.

## Why the mating result can reverse

The [mathematical follow-up](transmission/transmission.pdf) derives the transmission target and tracks source means under rare, phenotype-dependent mixing. At generation 20 the common-pool slope is 1.098 SD on a 22-autosome map. Recurrent rare mixing gives 0.658 SD on the same map. See the [LaTeX source, simulation and checks](transmission/README.md).

## Running the checks

Install SNIPar from this checkout using the [example setup](../README.md), then work in `examples/wfadmix`. Use the same Python environment for SNIPar and the scripts. The mating simulation needs no external data. Its [numerical verification](mating/verify.py) also checks the packaged aggregate tables without regenerating all the populations.

The PC and local ancestry simulations use the same public 1000 Genomes chromosome 22 inputs and donor split. Only the latter requires Java and FLARE. Keep individual-level inputs and simulated tracts in a separate scratch directory. The packaged files contain scripts, documentation and aggregate results.

## Shared chromosome 22 inputs

Follow step 1 in the [whole-chromosome tutorial](../docs/chromosome.md#reproduce-the-paired-experiment) to obtain the GRCh37 VCF, panel and map and check the listed SHA-256 digests. With those three files in `$HOME/chr22-example`, prepare the input once.

```sh
set -eu
umask 077
d="$HOME/chr22-example"
r="$d/run"
python run.py chromosome simulate --vcf "$d/chr22.vcf.gz" \
  --panel "$d/panel.tsv" --map "$d/chr22.map" --out "$r" \
  --families 150 --refs 64 --min-bp 2900 --seed 1167 --switch-rate 2
```

If that simulation already exists, reuse its `run` directory. The audits start from the donor panel and generate their own new meioses. They do not need the remaining `chromosome run` steps. Retain seed 1167 and the stated grid for the supplied source mapping. See the [PC replay](pc/README.md#reproduce) and [FLARE replay](lai/README.md#reproduce).
