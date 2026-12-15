# From SNIPar relationships to within-family ancestry effects

Use `pgs.py --transmission score` for local ancestry calls and `pgs.py --robust` for [PC weights](pc.md). Both accept a SNIPar pedigree or KING output with age and sex.

## Run both pedigree paths

After installing the development branch, run these commands from `examples/wfadmix` with fresh output directories. The demo includes two alternative family descriptions, a phenotype table, an initially phased VCF and true local ancestry calls on the original copies.

```sh
set -eu
umask 077
python run.py workbench demo --out toy
for method in ped king
do
    case "$method" in
        ped) set -- --pedigree toy/pedigree.txt ;;
        king) set -- --king toy/king.kin0 --agesex toy/agesex.txt ;;
    esac
    pgs.py --transmission score "$@" --vcf toy/prepared/phased.vcf --map toy/prepared/map.tsv \
        --calls toy/truth.tsv --sources A B --out "$method"
    pgs.py --transmission fit --scores "$method/scores.tsv" --axes A --baseline B \
        --phenofile toy/phenotype.txt --scale_phen --out "$method/fit.json"
done
```

To save the native four-column pedigree for reuse with other SNIPar commands, run `pgs.py --transmission workbench pedigree --king toy/king.kin0 --agesex toy/agesex.txt --out inferred`. Review `inferred/pedigree.txt` before use. Direct KING input performs this reconstruction in memory.

Both routes yield 88 children from 48 families and a pooled slope of 2.428 SD (SE 0.723) per full A-for-B replacement. This deliberately large effect is synthetic. Family labels and row orders can differ. Match by child IID when comparing score files. The truth calls belong to the VCF supplied above. After reorienting any copy, regenerate the calls on the new order before scoring.

## What is shared with SNIPar

| Step | Shared behavior | Analysis-specific details |
|---|---|---|
| Relationships | `snipar.genotype_cli.load_analysis_pedigree` as in `gwas.py` and `pgs.py`. `--pedigree` reads the first four fields FID, IID, FATHER_ID and MOTHER_ID. | Keep unique IIDs. Supply a stable untyped parental ID to link full siblings. Use 0 when identity is unknown. `--pedigree_nan` can specify another missing code. |
| KING | `--king` reads tab-separated ID1, ID2, InfType. `--agesex` reads IID age sex with M/F. The common reader removes ID1 of Dup/MZ pairs, joins FS groups, and assigns PO direction with at least 12 years' age difference and parental role by sex. | Review conflicting and unresolved assignments before use. Inconsistent sibships can lose typed parents. VCF membership determines observed parent status. |
| Eligibility | `get_sibpairs_from_ped` groups full siblings by two known parental identities. `--keep` has one proband IID per line. | Keep observed parents even when unlisted. Missing-parent codes and FID alone do not establish full sibship. Half-sibs sharing a typed parent and overlapping generations require selection of disjoint units here. Use one consistent roster across chromosomes. |
| Phasing | Optionally import native joint sibling posterior evidence with `--joint 'family@.ibd.posterior.hdf5'` plus the matching origin sidecars. | The default two-state transmission model handles copy order and uncertainty for ancestry calling. It differs from the native duoHMM. Supply one aligned autosomal phased VCF and a site-matched chrom/pos/cm TSV. The ancestry commands do not expand @ in the VCF or accept BED/BGEN as LAI input. |
| Outcomes | `read_phenotype` and `read_covariates` join by IID. Use `--phenofile` with IID or FID IID first, optionally `--phen name` or one-based `--phen_index`. Use `--covar` with FID IID followed by numeric columns. | `--missing_char` defaults to NA. Native covariates are centered and missing entries mean-filled. Each matched phenotype must have a covariate record. External outcomes replace stored y only in memory. Reuse one score file across traits. |
| Scaling | `--scale_phen` divides by a population-form SD, leaving fraction and PC units unchanged. | Here the denominator covers nonmissing phenotypes of scored offspring before filtering on the exposure. The analysis records it in `phenotype.phenotype_sd`. Keep this denominator fixed across selection checks. For residual-SD units, residualize the phenotype on the prespecified reference sample first. |
| Fitting | Use `fit --grm kin.seg --sparse_thresh .05` or the equivalent `grm` command for the SNIPar sparse relationship reader. Use the native robust PGS fit for a two-source score with verified parent roles. | The ordinary stacked fit and joint sparse GLS support multiple axes, with one omitted source. Native PGS and the ordinary stacked fit can weight designs differently. Compare matched samples and controls. |

## New cohorts and batches

For fresh data replace the two relationship flags together or provide the pedigree. Keep relative selection fixed as you move from phase to ancestry scoring. The following runs assume your map, marker QC, genome build and ancestry labels have been harmonized.

```bash
rel=(--king study.kin0 --agesex agesex.txt)
pgs.py --transmission phase "${rel[@]}" --vcf study.vcf.gz --map map.tsv --out phase
# Run the chosen local ancestry caller on phase/phased.vcf.
pgs.py --transmission lai convert --phased phase/phased.vcf --input fit.anc.vcf.gz --out calls.tsv.gz
pgs.py --transmission score "${rel[@]}" --vcf phase/phased.vcf --phase-dir phase --map map.tsv \
  --calls calls.tsv.gz --sources AFR EUR EAS --out analysis
pgs.py --transmission fit --scores analysis/scores.tsv --axes AFR EAS --baseline EUR \
  --phenofile traits.txt --phen trait --scale_phen --covar covariates.txt \
  --out analysis/fit.json
```

For the fixed-model [batch pipeline](workbench.md) run this from `examples/wfadmix`. Supply raw.vcf[.gz], markers.tsv, map.tsv and the appropriate training or reference files in INPUT. The native relationship options replace samples.tsv and pairs.tsv in this mode.

```bash
bash scripts/workbench_pipeline.sh run INPUT NEW_OUT \
  --king study.kin0 --agesex agesex.txt --phenofile traits.txt --phen trait \
  --covar covariates.txt --scale_phen
```

The pipeline writes an internal `families.tsv` to freeze membership, typed parent order, role labels and batch identity. This file is also supported for previously screened cohorts with a known parent of unknown role. Its explicit roles allow an observed-parent transmission without assigning an unsupported sex. The separate All of Us v9 driver screens connected components, conflicts with release kinship and availability for the original trait. Replacing the phenotype at fit time does not undo that ascertainment. To change eligibility, use a new trait-specific roster or a phenotype-independent native run.

## Use the same pedigree for PCs

Run from `examples/wfadmix` after creating `toy` above. The PGS map has `pposition` and `gposition` columns. Keep the local ancestry map with `chrom pos cm` columns for the ancestry workflow.

```sh
pgs.py toy/axes --robust --pedigree toy/pedigree.txt \
    --vcf toy/prepared/phased.vcf --vcf-pass-only --no-quality-filter \
    --map 'examples/pc/map_@.txt' \
    --weights examples/pc/PC1.weights.txt --weights examples/pc/PC3.weights.txt
```

This infers parental origin once per chromosome and writes `toy/axes.PC1.pgs.txt` and `toy/axes.PC3.pgs.txt`. The synthetic VCF is already filtered. For study data apply your usual genotype quality filters. Supply the complete robust files together to `snipar-rdr joint12 --pc-scores` with a matching IBD design and quantitative phenotype. Use `--ancestry-proportions` in a separate run if the desired axes are ancestry fractions.

See the [PC example](pc.md), [simulation audits](../audits/README.md), [two-source PGS comparison](pgs_bridge.md) and [GRM checks](grm.md).
