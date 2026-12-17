# Imputing missing parents from phased full siblings

The experimental `snipar.copying` Python module estimates child and parental
dosages together on an aligned donor panel. It accepts two to four full
siblings, with both parents withheld. The cousin model and the eight-state
SNIPar estimator each use a pair. The existing command-line analyses are
unchanged.

| Analysis | Entry point | Main output |
| --- | --- | --- |
| Four parental haplotypes with one shared donor distribution | `predict(chrom)` | Child and parent dosages at typed and masked sites |
| Shared or separate profiles learned across chromosomes | `cross_fit(family, labels, shared=...)` | One prediction per held-out chromosome |
| Two passes of phase correction | `predict(..., passes=2)` | Slot swaps, paternal probabilities and switch probabilities |
| Eight-state SNIPar dosage | `eight_state_sum(...)` | Parental sums from a phased pair's state posterior |
| Two first cousins on opposite sides | `predict_cousins(chrom, cousins)` | Posterior parental sum and a separate contrast score |
| Screen for changes in ancestry | `local_ancestry`, `selection_score`, `select_model` | Choice of profile or flag for follow-up |

## Data and first prediction

All inputs use the same biallelic variant order, strand, allele coding and
genome build. Exclude the target pedigree from the reference. Use the same
sibling and donor order on every chromosome. Haplotypes within a donor may
be exchanged between chromosomes.

| `Chromosome` field | Shape | Meaning |
| --- | --- | --- |
| `ref` | markers × twice the number of reference people | Complete 0/1 haplotypes, two adjacent columns per person |
| `sibs` | markers × siblings × 2 | Prephased 0/1 haplotypes. Set every value at an untyped marker to 2 |
| `bp` | markers | Strictly increasing base-pair coordinates |
| `cm` | markers | Nondecreasing population genetic map in cM |
| `sex` | 2 × markers | Nondecreasing paternal and maternal maps in cM, in this order |

The following synthetic example checks the interface. It uses independent
markers and artificially distinct sources, so its accuracy would say little
about a real cohort. In a validation run, mask truth before any phasing,
source learning, frequency estimation or prediction. Keep truth in a
separate evaluation table.

```python
import numpy as np
from snipar.copying import Chromosome, predict

rng = np.random.default_rng(908)
labels = np.repeat([0, 1], 12)       # one source per donor person
bp = 20000 * np.arange(600)
cm = bp / 1e6
sex = np.stack((0.7 * cm, 1.3 * cm))
masked = np.arange(len(bp)) % 5 == 2

def make_family(parent_sources, panels):
    family = {}
    for key, ref in panels.items():
        haps = rng.binomial(1, np.where(np.array(parent_sources) == 0, 0.25, 0.75),
                            size=(len(bp), 2, 2)).astype(np.uint8)
        haps[250:350, 0] = haps[250:350, 0, ::-1]
        haps[masked] = 2
        family[key] = Chromosome(ref, haps, bp, cm, sex)
    return family

panels = {
    key: rng.binomial(1, np.where(np.repeat(labels, 2) == 0, 0.25, 0.75),
                      size=(len(bp), 2*len(labels))).astype(np.uint8)
    for key in [1, 2, 3]
}
family = make_family([0, 1], panels)
chrom = family[1]
out = predict(chrom, paths=8, seed=71)
assert out.child.shape == (600, 2)
assert np.allclose(out.total, out.parent.sum(axis=1))
```

## Four parental copies and the donor prior

A donor chain refreshes with probability
`1 - exp(-rate * delta_cM / 100)` per interval. By default `rate=90`
per Morgan. A refresh may select the same donor. Mutation is shared by
the children inheriting one copy and call errors are independent. The
defaults for both probabilities are 0.0005. Calibrate these settings and
the switch model for the assay, panel, ancestry and phasing pipeline.

The family hidden Markov model compares the possible sets of sibling slots
carrying each parental copy. Its emissions use the mean of forward and
reverse Li–Stephens log increments for each set. It integrates sibling
phase errors, relative transmissions, and both assignments of parental
profiles to sex-specific maps. An absolute transmission path specifies
which of the two homologs of each parent each child inherited at every
site. For each sampled path, four donor smoothers then condition on all
children and propagate information through gaps, including intervals
where a parental homolog was transmitted to none of the children.

This procedure uses a composite likelihood for transmission paths.
Conditional donor integration is exact given the path. The resulting
family posterior is approximate. The algorithm adds the mean sampled
difference between four-copy and carrier-set dosages to the integrated
carrier-set estimate. It combines map orders before clipping Monte Carlo
overshoots to the diploid range. Increase `paths` per map order and compare
independent seeds to check precision. The default is four.

```python
carrier_child = out.transmitted_child[masked]
carrier_sum = out.transmitted_parent[masked].sum(1)
joint_child = out.child[masked]
prior_sum = out.parent_prior[masked].sum(1)
updated_sum = out.parent_updated[masked].sum(1)
```

For a matched comparison of the donor prior, pair **the same** `joint_child`
with `prior_sum` and `updated_sum`. Only the latter uses the conditional
donor update for copies inherited by no child at that site. The former
uses the stationary allele probability under the corresponding profile.
Setting `replace_prior=False` selects `parent_prior` for `parent` and `total`.
Setting `paths=0` instead skips all four-copy corrections, including the
child correction. Comparing these two settings alone would change more
than the prior. Parent columns are paternal then maternal, each on a 0–2
scale. Child columns follow input order. Parental sums are on a 0–4 scale.

## Learning profiles and refining phase

```python
from snipar.copying import cross_fit, learn_profiles

predictions, profiles = cross_fit(
    family, labels, passes=2, paths=8, return_profiles=True, seed=12
)
fit = profiles[1]
assert 1 not in fit.training
pooled = fit.predict(1, chrom, shared=True, passes=2)
training = {k: z for k, z in family.items() if k != 1}
ancestry_only = learn_profiles(training, labels, recurrence=False)
separate = ancestry_only.predict(1, chrom, passes=2)
corrected = np.where(separate.swap[:, :, None], chrom.sibs[:, :, ::-1], chrom.sibs)
```

Each training chromosome contributes a source-pair score. The model
integrates the two slot orientations and averages log scores over
siblings. It folds both source orders into two anonymous profiles A and B.
The `mixture` rows follow the sorted `sources` and `weights` assigns mass to
individual reference haplotypes. Optional recurrence adjusts donor-person
weights within source according to the repeatability of inferred copying
starts across disjoint sets of training chromosomes. It needs at least two
training chromosomes. Without labels there is one source and the profiles
are exchangeable. For a fixed externally estimated distribution, pass a
normalized `(2, ref.shape[1])` array as `weights` to `predict`. The
`shared=True` option pools the two distributions before prediction.

With `passes=2`, the first pass decodes slot swaps minimizing expected
switch loss plus a penalty for incorrect orientation. The second refits
the donor chains on the realigned haplotypes, maps emissions back to the
original slots, and repeats inheritance inference. Conditional dosage
corrections use the **last** pass. Supply `initial_swap` to `predict` for a
precomputed preliminary alignment. The default phase-switch prior uses a
synthetic calibration of the donor likelihood ratio for exchanging the
two suffixes at a boundary. Override it with a scalar probability between
successive heterozygotes or an interval matrix `switch[marker, child]`
whose first row is ignored.

- `swap` corrects relative phase. A whole chromosome can still be reversed.
- `paternal_slot0` refers to the original slot 0 of each child.
  `switch_probability[t]` refers to the interval ending at marker `t`.
- `order_probability` is the probability that profile A is paternal.
  Training map evidence can be supplemented by independent log odds
  through `anchor` in `cross_fit` or `Profiles.predict`. Pooling the profiles
  removes this anchor. Sex labels can remain ambiguous even with accurate
  relative phase and parental sums.
- `ibd[t, pair, count]` is the posterior of sharing 0, 1 or 2 parental
  copies identical by descent. Sibling pairs are in lexicographic order.

## Eight-state SNIPar dosage for a sibling pair

Use typed rows and the **same** frequencies, marker weights and error
probabilities in the existing decoder and dosage calculator. This interface
follows the decoder's sibling-first axis order. Here a unit weight gives
each typed SNP its full likelihood. Replace the illustrative weights,
errors and interval switch rates with fitted values in applications.

```python
from snipar.ibd_phased import infer_phased_pair
from snipar.copying import eight_state_sum

typed = chrom.sibs[:, 0, 0] != 2
h = chrom.sibs[typed].transpose(1, 0, 2)
freq = chrom.ref[typed].mean(1)
weight = np.ones_like(freq)
err = 0.0005
decoded = infer_phased_pair(h, freq, chrom.cm[typed], phase_switch=0.01,
                            allele_error=err, weights=weight)
sums = eight_state_sum(h, freq, decoded.state_posterior,
                       weights=weight, allele_error=err)
```

`direct` averages over all eight alignment and sharing states.
`same_counts` restores the focal marker's full emission within each
sharing count, preserving the original IBD0, IBD1 and IBD2 probabilities.
`restored` also updates these count probabilities, returned in
`restored_prob`. At unit weights all three estimates coincide.

## First cousins and the contrast

Both relatives must be first cousins **of the children**, one on each
parental side. The user supplies that relationship. The model infers which
cousin is paternal, with optional `order_log_odds` for the first cousin
being paternal. Supply two fully phased, complete, binary cousin samples
aligned to every row of the chromosome, excluding both from the reference.

```python
from snipar.copying import predict_cousins

def compare_cousins(chromosome, cousin_haps):
    assert cousin_haps.shape == (len(chromosome.bp), 2, 2)
    result = predict_cousins(chromosome, cousin_haps)
    return result.visible, result.total, result.contrast
```

This is a separate pair model with a uniform background and fixed cousin
phase. `visible` retains evidence from relatives on observed copies while
using the background frequency for untransmitted copies. `total` is the
ordinary posterior sum. `contrast` uses a constrained combination of the
two cousin haplotypes for the hidden-copy update. It is an unclipped
association score and can be outside 0–4. The constraint alone gives no
guarantee against population stratification.

## Model selection from local ancestry

Use independent controls matched to the panel, source contrast, marker set,
LD, family size and phasing quality. The two sources must be coded 0 and 1.
The example constructs three toy control groups indexed by the number of
stable source-1 parents. The default rank threshold of 0.05 requires at
least 19 controls per class. Use substantially more for calibration.

```python
from snipar.copying import local_ancestry, selection_score, select_model

target = 1

def screen_features(fam):
    return {k: local_ancestry(z, labels, minimum=50)
            for k, z in fam.items() if k != target}

controls = {
    count: [selection_score(screen_features(make_family(pair, panels)),
                            held_out=target) for _ in range(19)]
    for count, pair in enumerate([[0, 0], [0, 1], [1, 1]])
}
choice = select_model(screen_features(family), held_out=target, controls=controls)
if choice.shared is not None:
    selected = profiles[target].predict(target, family[target], shared=choice.shared)
```

For each window, `local_ancestry` estimates the source-1 fraction,
probability of carrying one copy from each source, and observed
heterozygosity. The default uses 2 cM windows with at least 100 typed
markers. The screen compares the covariance of adjacent source fractions
against each stable control group. It never joins chromosomes or crosses
missing windows. A positive screen returns `local`. This flags a need for
further ancestry modeling and does not estimate admixture dates or fit a
local mosaic model. Otherwise the nearest control median of the mean
source fraction selects `shared` or `separate`. An unresolved comparison
returns `defer`. Both `local` and `defer` leave `choice.shared` unset.

## Scope and validation

The input panel is dense. Each single-chain smoother costs order
`markers × haplotypes` time. The first family pass evaluates up to
`3**siblings - 1` nonempty carrier sets per distinct profile and uses
16, 128 or 1,024 states for two, three or four siblings. Forward filters
store square-root-spaced checkpoints. The full panel, per-marker carrier
tables and sampled inheritance paths are still held in memory. Start
with a representative chromosome and measure memory and runtime before
scaling. Numba compiles the numerical kernels on first use.

Evaluate masked families outside the training and model-selection sets.
Report dosage calibration and accuracy by typed status and imputation
quality, and test direct-effect attenuation and parental contamination
separately. High dosage accuracy alone cannot establish unbiased family
association estimates. These functions leave the SNIPar regressions
unchanged.
