# SNIPar joint sibling probabilities

Use `--joint 'runs/family@.ibd.posterior.hdf5'` with `score` or with the [PC scorer](pc.md) in `--map` mode. The `@` expands to the numeric chromosome. Keep the matching `.ibd.origin.hdf5` alongside each posterior file. The original phased GTs, marker IDs, allele order and coordinates must match. The files are outputs of the same `ibd.py` run. The native [family posterior schema](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/docs/ibd_hbd.rst#when-both-parents-are-genotyped) is version 1. Reading these files requires h5py.

## Reproduce on the synthetic cohort

Run the [PC example](pc.md) first to generate `runs/PC1/pedigree.txt`. This example constructs an IBD reference from the toy panel's ALT frequencies and sets unit LD weights for its synthetic sites. The demonstration uses the same synthetic crossover map for both parents. On study data, choose a reviewed reference, LD weights, genetic maps, QC filters and genotyping error model for that cohort.

```sh
awk 'NR==1 {print "CHR BP A1 A2 AF WEIGHT"; next}
     {print $1,$2,$4,$3,($4==$5?$6:1-$6),1}' examples/pc/loadings.tsv > runs/ref.txt
awk 'NR==1 || ($3!=0 || $4!=0) {
       if ($3==0) $3=$1"_untypedF"
       if ($4==0) $4=$1"_untypedM"
       print
     }' runs/PC1/pedigree.txt > runs/typed.txt
prep=examples/workbench/prepared
python -m snipar.scripts.ibd --vcf "$prep/phased.vcf" --pedigree runs/typed.txt \
  --map 'examples/pc/map_@.txt' --sex-averaged --threads 1 --ibd-reference runs/ref.txt \
  --hbd --family-posteriors --min_maf 0 --no-quality-filter --p_error .001 --out 'runs/family@'
pgs.py --transmission score --families "$prep/families.tsv" --vcf "$prep/phased.vcf" \
  --map "$prep/map.tsv" --calls examples/workbench/truth.tsv --sources A B \
  --joint 'runs/family@.ibd.posterior.hdf5' --out runs/joint
```

The toy generator establishes full-sibling relationships independently. The pedigree command names each untyped parent with a family-specific ID to let the native sibling caller recognize those relationships. This adds no genotype or ancestry value. On study data use independently confirmed full sibships and consistent parent IDs. A shared household or one common parent alone is insufficient.

## Interpretation and checks

The adapter reads the four child slots and two parental IDs from `hbd/typed/ids`. It uses `hbd/typed/phase[...,0]` for the probability that the child's first VCF copy came from the father. For a mother in the first observed parent slot, it takes the complement. The remaining two columns describe the probability that each parent transmitted their own first copy. They provide a consistency check on the paired parental and offspring alleles. These are marginal probabilities. The adapter never multiplies them to form a joint posterior. It reads no imputed dosages or missing-parent ancestries.

* For a usable single fit, replace the anchor HMM probability at the exact matched marker. A low-confidence native call stays unresolved. If a confident label contradicts a Mendelian anchor or a confident transmitted parental copy, set the orientation to unresolved and count the conflict.
* Retain the baseline at markers outside the fit and for children without a unique typed fit. In particular, repeated pairwise fits in larger sibships share children. The adapter skips all such appearances of a child. The fallback count includes these positions.
* A wrong chromosome, incompatible version, missing origin evidence, mismatched variant ID, allele order, observed parent IDs, recorded roles, or changed phased GTs for a used fit stops the run. The sidecar's packed phase evidence provides this check even for fully typed families, which lack imputation rows. The files must come from the same run. A changed VCF or rephased dataset requires regeneration.
* Count direct and baseline coverage separately. The word “joint” refers to the sibling likelihood within a retained family fit. Do not interpolate retained-marker probabilities across missing sites. Run the baseline alone as a sensitivity analysis.

[Observed synthetic diagnostics](../results/pc/joint.json) from the pinned SNIPar revision cover six sibling fits per chromosome on two 100-marker chromosomes. Of 8,000 child-marker records with an observed parent, 2,400 used a native estimate and 5,600 used the baseline. All 2,400 cleared 0.9. The adapter made 3,460 confident parental-copy checks with zero conflicts. The corresponding PC1 score table agreed with the genotype-anchor run. These small, error-free examples test alignment and software behavior. Calibration with held-out pedigrees and realistic switches remains necessary.
