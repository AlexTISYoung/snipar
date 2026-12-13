# Gnomix on paired chromosome 22 families

This benchmark uses [Hilmarsson et al., Nature Communications 17, 9070 (2026)](https://doi.org/10.1038/s41467-026-75391-0) and the authors' [Gnomix implementation](https://github.com/AI-sandbox/gnomix/tree/558f9407c51b37ae5d2f6caf09eb74e2fcf52e8b). Gnomix learns window classifiers and a smoother from labeled reference haplotypes. Gnofix is the optional phase-correction method. **We disabled Gnofix for every call** to preserve the child copy order established by [pedigree phasing](phase.md).

Use the [chromosome 22 example](chromosome.md) first. It creates two paired VCFs with the same 375 people and 10,145 SNPs, one with clean input phase and the other with simulated switches. The comparison trains one Gnomix model per reference panel. Each model is reused without refitting on both pedigree-corrected VCFs. The family outcomes and simulated transmission labels play no role in caller training or inference.

## Reproduce the environment

Gnomix remains an external tool. Read the [authors' licensing notice](https://github.com/AI-sandbox/gnomix/blob/558f9407c51b37ae5d2f6caf09eb74e2fcf52e8b/LICENSE.md) before use. They specify free academic research use and provide a commercial contact. This distribution includes the [benchmark wrapper](../scripts/run_gnomix.py) only. Keep all reference data, training artifacts, query files, local ancestry calls and manifests in private scratch space. The wrapper loads only the model generated in its fresh run directory.

Run from the package checkout containing `scripts/run_gnomix.py`. Keep the installed `snipar-admix` command on PATH. Point `r` at the private directory from `chromosome run`. Use a fresh directory for `g`. The measured environment was macOS arm64 with CPython 3.11.2 and an existing LLVM OpenMP runtime. XGBoost needs a working OpenMP runtime. On macOS, if the dynamic loader cannot locate `libomp.dylib`, put the directory containing that library in `DYLD_LIBRARY_PATH` for the Python invocation.

```sh
set -eu
umask 077
r="$HOME/chr22-example/run"
g="$HOME/chr22-example/gnomix"
mkdir "$g"
git clone https://github.com/AI-sandbox/gnomix.git "$g/upstream"
git -C "$g/upstream" checkout --detach 558f9407c51b37ae5d2f6caf09eb74e2fcf52e8b
python3.11 -m venv "$g/env"
py="$g/env/bin/python"
"$py" -m pip install -r "$g/upstream/requirements.txt" \
  matplotlib==3.11.2 numpy==2.4.6 pandas==3.1.2 PyYAML==6.0.4 \
  scikit-allel==1.3.13 scikit-learn==1.9.1 scipy==1.17.1 seaborn==0.13.2 \
  sklearn-crfsuite==0.5.0 tqdm==4.70.1 uncertainty-calibration==0.1.4 xgboost==3.2.0
"$py" -m pip check
```

These are the direct dependency versions from the measured run. Scikit-learn warned about the future removal of the logistic regression `penalty` argument. XGBoost reported that the legacy `use_label_encoder` argument is ignored. Both stages completed with the versions above. No changes to the authors' source were required.

## Train once and project twice

**Supplied labels.** Use all 192 reference individuals, split evenly across A, B and C. The target families use a disjoint set of founders.

```sh
"$py" scripts/run_gnomix.py --gnomix "$g/upstream" --root "$r" --out "$g/labeled"
```

**Inferred labels.** Learn a donor assignment from the frozen unlabeled discovery model. This is a supervised Gnomix fit using estimated labels. It inherits the component definitions and any errors of the discovery model. The membership threshold of 0.60 retains 190 of 192 candidates, with 64, 64 and 62 donors in C1, C2 and C3 in this run.

```sh
snipar-admix learn-panel --model "$r/model/model.npz" \
  --vcf "$r/discovery.vcf.gz" --map "$r/map.tsv" --out "$g/panel"
"$py" scripts/run_gnomix.py --gnomix "$g/upstream" --root "$r" \
  --panel "$g/panel" --out "$g/inferred"
```

For the standalone development tree, `python -m wfadmix` in its usual environment provides the same commands as `snipar-admix`. Use the separate `"$py"` interpreter only for the caller wrapper.

## Settings and provenance

- **Inputs.** The wrapper verifies that both target sets are in the same sample order, disjoint from all panel donors and on the identical ordered chromosome, position, REF and ALT grid. It requires complete, phased, biallelic GTs. It strips only the header from the matching map. Both predictions use `phase/phased.vcf` under the respective condition.
- **Training.** The wrapper uses the pinned upstream `config.yaml` with one worker, a stratified 80/20 split and no internal validation set. The supplied-label groups split into 153 base-training and 39 smoother-training donors. The estimated-label groups split into 152 and 38. Upstream generates training mosaics with seed 94305 and generation settings 0, 2, 4, 6, 8, 12, 16 and 20. Zero retains the founder haplotypes. The base models are retrained using both partitions. The independent target families provide the evaluation.
- **Model.** The upstream defaults use logistic regression window classifiers, an XGBoost smoother, 0.2 cM nominal windows, context ratio 0.5 and smoothing width 75. The implementation chooses 27 SNPs per window using chromosome-wide density and includes the remainder in the last window. This yielded 375 windows, the last containing 47 SNPs. Reported source probabilities have no additional calibration step.
- **Invocation.** The wrapper runs the unmodified `gnomix.py` with query argument `None` and phase argument `False` to train. It then launches two pretrained jobs using the same frozen model, again passing `False`. Each arm has a dedicated working directory containing the exact YAML file used for all three calls. BLAS and OpenMP thread limits are set to one.
- **Audit trail.** Check `training.json`, `training.log`, `clean.log`, `switch.log` and `resources.json`. Each condition directory contains `query_results.msp` for window labels, `query_results.fb` for per-copy source probabilities and `run.json`. Before prediction the manifest binds the corrected VCF, training inputs, model and disabled phase flag. The wrapper appends both output digests only on success. All four predictions reported full intersection with the model grid. Keep these files together.

Window calls repeated over constituent markers do not give independent evidence at each SNP. The paired comparison isolates how each fixed caller handles the two corrected inputs. It cannot estimate the benefit of Gnofix or recover generalization performance for arbitrary reference populations.

## Measured resources

| Donor labels | Stage | Wall seconds | CPU seconds | Peak RSS, MiB |
|---|---|---:|---:|---:|
| Supplied | Simulation and training | 60.126 | 58.627 | 1,128 |
| Supplied | Clean prediction | 4.611 | 4.596 | 713 |
| Supplied | Switched prediction | 5.014 | 4.732 | 713 |
| Inferred | Simulation and training | 60.709 | 59.760 | 1,038 |
| Inferred | Clean prediction | 5.790 | 4.876 | 624 |
| Inferred | Switched prediction | 4.857 | 4.835 | 648 |

These are single runs. Each timing covers a fresh external process from startup to completion. Training includes Gnomix's simulated mosaics, fitting, retraining, diagnostic plots and model output. Prediction includes reading the model and VCF and writing both output formats. The wrapper uses `os.wait4` for CPU and resident memory and records raw RSS in bytes. Peak RSS does not add simultaneous memory use across processes. The table excludes environment setup, the shared chromosome simulation, learning the inferred donor panel, pedigree phasing, grid checks, conversion, scoring and truth evaluation. Count the training cost once when reusing the model across both batches.

## Convert windows and fit the family model

Run the following from the same directory, after both callers have produced the two pairs of window files. If you already ran the single labeled switched example in the PDF, skip that completed combination. The inferred source permutation below is for the archived discovery fit only. Check `labels_for_ABC` in `$r/clean/learn/audit.json` for the same model. For independent simulations derive this evaluation key anew, after the model is frozen. Real applications keep the prespecified component names and omitted source.

```bash
set -euo pipefail
for panel in labeled inferred; do
    if [[ "$panel" == labeled ]]; then
        method=gnomix
        axes=(A B C)
    else
        method=inferred-gnomix
        axes=(C2 C3 C1)
    fi
    for c in clean switch; do
        q="$g/$panel/$c"
        snipar-admix lai gnomix --prefix "$q/query_results" \
          --phased "$r/$c/phase/phased.vcf" --manifest "$q/run.json" \
          --out "$q/calls.tsv.gz"
        snipar-admix chromosome audit --out "$r" --condition "$c" \
          --label "$method" --calls "$q/calls.tsv.gz" --sources "${axes[@]}"
    done
done
cat "$r/switch/inferred-gnomix/audit.json"
```

The installed `lai gnomix` adapter is independent of the optional Gnomix Python environment. It accepts a single autosome per invocation. Each producing run must record `phase` as boolean false and the exact query SHA-256 as `phased_sha256` before inference, adding `fb_sha256` and `msp_sha256` after success. The FB and MSP files contain no query genotype strings. The manifest ties them to the exact phased input but cannot detect a misconfigured producer that incorrectly asserts its own settings. Preserve a verified, unmodified caller and check its logs.

The exporter checks both headers, sample and copy order, source codes, interval limits, counts, midpoints, probability sums and agreement with the maximum-probability labels. It expands each MSP window over the exact GT-only sites in the query and writes the seven-column marker table accepted by `score`. The wrapper requires identical allele keys for donors and targets. The conversion checks window endpoints and counts against the bound query. It cannot independently verify internal reference positions from window files alone.

For a cohort, reuse the fixed source definitions across chromosomes and supply one common marker grid per chromosome. Concatenate the decompressed tables in VCF order with one header and re-compress, retaining the same sample order. Pass this file and the matching phase directory to `score` before `fit`, `grm` or [native robust PGS](pgs_bridge.md). The batch driver automates the frequency HMM and fixed FLARE routes. The Gnomix benchmark launcher is specific to this chromosome 22 simulation. An independently validated cohort launcher is needed for production use. Gnofix changes the phase convention and would require updating parental-origin evidence and all dependent files.

See [the matched comparison](callers.md) for ancestry, transmission and outcome accuracy and [the measured resources](../results/callers/gnomix_resources.json) for both training runs.
