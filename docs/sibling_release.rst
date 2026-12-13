Release note for sibling IBD and autozygosity
=============================================

Development branch · 13 December 2026

The GRDR chromosome workflow now obtains sibling relatedness and
autozygosity together from SNIPar. Keep ``SIBLING_HBD=auto`` for routine
work and set ``SIBLING_HBD=1`` when the parents are known to be related.
The earlier combination of hard sibling calls and hap-IBD is available
as ``SIBLING_HBD=0``. The standalone programs ``ibd.py`` and ``family.py``
use ordinary inference unless you select ``--auto-hbd`` or ``--hbd``.

What can I replace?
-------------------

* **Within a full sibship**, use the posterior mean of ancestral sharing
  :math:`R` between siblings and :math:`1+F_i` for a sibling's own diagonal.
  GRDR uses :math:`D=R-(F_1+F_2)/2` for the squared phenotype difference.
  Use the same mask in all three calculations. These summaries replace
  both sibling segments and individual homozygosity by descent (HBD)
  from hap-IBD for covered siblings. Do not add a second HBD correction.
* **Keep hap-IBD** for comparisons across families, parental sharing
  outside the sibling calculation and HBD in people with no sibling
  summary. Keep the family phasing and orientation checks for origin
  along the chromosomes. The workbench currently processes the complete
  panel with hap-IBD and substitutes the sibling estimates downstream.
* **For Mendelian imputation**, the relevant count is the number of
  parents who transmitted the same physical homolog to both siblings.
  A shared ancestor can increase :math:`R` without increasing this count.
  The two quantities have separate outputs. For an example see
  :ref:`two_kinds_of_ibd`.

What do two genotyped parents add?
---------------------------------------------

Consider siblings who received different homologs from each parent.
The father's first homolog and mother's second homolog could still
share a tract by descent. If one sibling received the paternal copy
and the other the maternal copy, their transmission state is IBD0,
their relationship on the tract is 1/2 and neither need be autozygous.

In the full model both parents' genotypes or haplotypes enter the
likelihood directly. It averages over the 15 partitions of the four
parental homologs into ancestral lineages. It follows transmissions on
each side and, with phased input, allows switches in the children and
parents. The separate duoHMM labels derived from these same genotypes
are not counted as independent evidence. Complete sibships of two to
four are fitted together. Larger or incomplete sets are fitted in pairs.

Parental sharing and the phase of transmission are latent states in
this fit. The current joint output reports the offspring results.
It does not supply a file of parental IBD segments or marginal
parent-of-origin probabilities from the joint model. The
``hbd/parental`` dataset is for reconstructing missing genotypes.
The origin sidecar comes from a separate parent–child calculation.
Two typed parents alone do not force the full model in automatic mode.

Evidence for the default
------------------------

We simulated inheritance along chromosome 22 using public 1000 Genomes
haplotypes, removed the original phase and statistically rephased the
offspring and available parents. Half of the 1,728 sibling pairs had
parents who were cousins. Each row summarizes 576 pairs. All three
procedures in a row used the same families. RMSE is the root mean
squared error of :math:`D` over the chromosome. The last column is
the correlation between the full-model prediction and truth.

.. list-table::
   :header-rows: 1
   :widths: 22 21 19 18 20

   * - Genotyped parents
     - Earlier workflow, RMSE
     - Automatic, RMSE
     - Full, RMSE
     - Full, correlation
   * - Neither
     - 0.01399
     - 0.01417
     - 0.01432
     - 0.99871
   * - One
     - 0.02516
     - 0.00593
     - 0.00551
     - 0.99977
   * - Both
     - 0.02591
     - 0.00511
     - 0.00486
     - 0.99980

With both parents observed, the full model reduced RMSE for :math:`D`
by 0.02105 (paired 95% interval 0.01401 to 0.02865). For sibling
:math:`R` the reduction was 0.01880 (0.01132 to 0.02674). For each
child's :math:`F` the reduction was only 0.00027 (−0.00094 to 0.00279).
Intervals resample extended pedigrees. The improvement in sibling
sharing does not establish a comparable improvement in individual HBD.

In the four batches held out for testing the screen, 432 pairs had
parents who were cousins. Screening only for runs of homozygosity gave
RMSE 0.01936. Checking in addition for matches unexplained by ordinary
sibling IBD gave 0.00758 and selected the full calculation for 223 pairs.
Fitting it to every pair gave 0.00740. Among the 288 held-out pairs
with both parents genotyped, automatic selection used the full calculation
for 88 pairs and gave RMSE 0.00672, compared with 0.00658 for the full
calculation. These are results for one chromosome, a particular marker
panel and an enriched set of pedigrees. Check short tracts and unusual
pedigrees separately. For the screen limits see :ref:`choose_sibling_model`.

How do I update an existing run?
--------------------------------

1. Keep the existing run and its map, mask, phased scaffold and reference
   panel. Use :ref:`rerun_sibling_hbd` to replace sibling estimates in a
   new directory. Rebuild the design and any matching GRM, then refit the
   affected traits. Leave between-family sharing fixed for a matched comparison.
2. Inspect the per-chromosome decision counts and the number of people
   covered by sibling estimates. An unflagged chromosome has estimated
   :math:`F=0`. The full fit is preferable if individual inbreeding
   is the primary outcome.
3. Check :ref:`ibd_sex_maps` and :ref:`ibd_reference_transfer`. For phased
   GRCh38 data the bundled deCODE crossover maps are sex specific. Keep
   the common map for segment lengths. A small study can supply its own
   allele frequencies and LD weights using :ref:`ibd_reference_panel`.

The sibling contrast REML calculation also uses a numerically stable
parameterization of the fitted variance at the ends of the eigenvalue
range. It preserves the likelihood and keeps very small positive fitted
variances distinguishable from zero.
