# How much of the per-context scatter comes from how μ is defined?

A short follow-up to the [mu calibration report](../mu_calibration/report.md) (2026-12-07).
That report found that most of the spread of synonymous O/E between mutation contexts is
not a function of μ, and is still there after the saturating curve
([What neither model fixes](../mu_calibration/report.md#what-neither-model-fixes-and-whether-fixing-it-would-overfit)).
This one asks how much of that spread comes from the way μ itself is measured: the share
of intronic and intergenic sites with a rare variant in a 1,000-genome downsample of
gnomAD genomes.

## Summary

- **The per-variant ppo is the plateau line, one value per context.** Every variant in a
  context gets the same predicted proportion observed, within 6 × 10⁻⁵ of the released
  line, so all of the spread in observed / ppo (0.57 to 1.44 by context) is in how each
  context's observed share differs from the line (Fig. 1).
- **The 1,000-sample size doesn't distort μ.** With the exomes downsampled to 1,000
  samples, the share observed rises almost exactly in proportion to μ (log-log slope
  1.05), so μ is measured before saturation matters.
- **The scatter is there from the start.** At 1,000 exomes the contexts already scatter
  around the trend in μ by 19% (SD beyond noise), and it is the same scatter as in the
  full data (correlation 0.92 with noise removed). Saturation then shrinks it to 13%
  (Fig. 2).
- **How much is μ:** of the context-to-context variance of observed / ppo on non-CpG
  sites, 31% is the trend in μ (the straight line's shape, which the curve removes), 58%
  is per-context scatter already present at 1,000 exomes, 10% is per-context scatter that
  only appears in larger samples, and under 1% is noise.
- **The DNMs side with the exomes, so μ is what's off.** For the two biggest deviations,
  the DDD de novo mutations, which don't involve gnomAD, agree with the exomes: C>A 0.81
  (exomes 0.79) and A>T 0.88 (0.90) of what μ predicts. C>G is high in both (1.23 and
  1.07). μ, measured on non-coding genome sites, overstates C>A by about 20% and A>T by
  about 10% at coding synonymous sites (Fig. 4).
- **D(−μ) is almost all the line.** At 1,000–10,000 exomes D(−μ) is about 0.05 or less
  under any fit. In the full data the straight line gives 0.18 and the saturating curve
  0.02. μ's own error in the least mutable contexts (mostly A>T) is the 0.05 at small
  sample sizes, and about 0.02 at full size once saturation compresses it (Fig. 3).
- **What is left after the curve is a rate problem, not a shape problem.** Rates that
  match coding sites by substitution type would be the next step. Roulette's mean over
  exonic synonymous sites already follows the exomes' per-context deviations (correlation
  0.78), and catches C>A and C>G, but not A>T. Not tested in the pipeline here.
- **Caveat on the DNMs:** the ASD DNMs have twice the DDD share of A>C (5.4% against 2.8%
  of synonymous DNMs), which looks like a calling artifact, so Fig. 4 leans on DDD. Worth
  checking before they're used for anything that splits by substitution type.

---

## What μ is

μ ([`get_annotations_for_computing_mu`](https://github.com/broadinstitute/gnomad-constraint/blob/7ad38b51e488ffc6d4910fbd4f4f863b2de1e346/gnomad_constraint/utils/constraint.py#L229-L374),
[`calculate_mu_by_downsampling`](https://github.com/broadinstitute/gnomad-constraint/blob/7ad38b51e488ffc6d4910fbd4f4f863b2de1e346/gnomad_constraint/utils/constraint.py#L1221-L1274)):
for each context (trinucleotide, ref, alt, and methylation level at CpG transitions), the
share of possible autosomal intronic and intergenic sites in gnomAD v3.1.2 genomes
(genome depth 15–60, GERP between −3.99 and 2.66) that carry a passing variant seen in
the 1,000-genome downsample. Sites whose variant fails filters or has AC > 5 in the
downsample are left out of both counts. The shares are scaled so the genome-wide
average is 1.2 × 10⁻⁸ per base per generation. v4.1.1 and v4.1.3 use the same μ.

So μ differs from the exome data in four ways: genomes rather than exomes, non-coding
rather than coding sites, 1,000 samples rather than 730,947, and AC ≤ 5 in the
downsample rather than AF ≤ 0.1% in the full exomes. The exome downsamplings stored in the training Table separate the sample size
from the other three.

## 1. The per-variant ppo is the plateau line

<a id="fig1"></a>

![Per-variant ppo against mu, against the share observed, their ratio and the sites per context, with the least mutable 5% ringed](figures/fig1_ppo.png)

*Data: a, b: the per-variant Table's `predicted_proportion_observed` for the MANE Select
synonymous sites of 917 autosomal transcripts (1,240,708 sites), one point per context.
c–e: the same ppo against the v4.1.3 plateau training sites (high-coverage autosomal
synonymous sites, 19.7 million), 100 contexts (ACT C>A, with 2 sites, has no per-variant
row). Rings: contexts in the least mutable 5% of training sites, ranked by μ across CpG
and non-CpG, as in D(−μ); the thin ring is TAG A>C, 24% of whose sites fall inside the
cutoff. Bars in d: 95% Poisson intervals on the observed count.*

- **a, b:** ppo is the released line at the context's μ (0.031 + 0.437 μ outside CpG,
  0.597 + 0.033 μ at CpG transitions, μ in units of 10⁻⁸), with no spread within a
  context. Three methylation-2 CpG contexts get ppo above 1 (1.01, 1.01, 1.06).
- **c, d:** pooled, ppo is right (O/E 1.03 outside CpG, 0.99 at CpG), but context by
  context the ratio runs from 0.57 (TAA A>T) to 1.44 (TCT C>G). The intervals are mostly
  smaller than the points.
- **Least mutable 5%:** nine contexts, all A>T or A>C. Pooled they come to 0.83, which
  is D(−μ) = 1 − 0.83 / 1.02 = 0.18.
- **e:** the outlying contexts are not small: the ringed ones have 27,000–262,000 sites
  each. The line is fit without weights, so an 11,000-site context counts as much as a
  657,000-site one.

## 2. Is it the 1,000-sample size?

The training Table stores each context's observed count at every global downsampling of
the v4.1 exomes. At 1,000 exomes, μ's own sample size, saturation hasn't started, so any
context-by-context mismatch with μ that is already there can't come from the plateau
model's shape or from saturation.

<a id="fig2"></a>

![Variance split of the per-context scatter, 1,000 exomes against all exomes, and the scatter and its correlation by sample size](figures/fig2_sample_size.png)

*Data: the 88 non-CpG contexts of the training sites with at least 100 sites. Deviation
from the trend in μ: the residual of log(share observed) on a quadratic in log μ,
unweighted, fit separately at each sample size. "Beyond noise" takes off the binomial
variance (1 / observed). Intervals: 95% bootstrap over contexts (1,000 resamples).
b: horizontal bars are 95% Poisson intervals at 1,000 exomes; dashed line: equal
deviations.*

- **a:** the variance of log(observed / ppo) across contexts (SD 0.153) splits into the
  trend in μ (31%, 95% interval 20–46%), per-context scatter already present at 1,000
  exomes (58%, 42–73%), per-context scatter that isn't (10%, 0–18%), and noise (0.4%).
  "Already present" is the full data's per-context variance times the squared
  correlation in b.
- **b:** the contexts that sit high or low at 1,000 exomes sit high or low in the full
  data (r = 0.92 with noise removed). The slope is 0.51: as sites saturate, a context's
  rate error moves its share observed less.
- **c:** the per-context SD around the trend is 19% at 1,000 exomes and falls steadily to
  13% in the full data. Saturation shrinks the scatter; it doesn't create it.
- **d:** from 10,000 exomes on, the correlation with the full data is 0.96 or more.
  (With heavy noise, at 500 exomes, the noise-corrected correlation can pass 1.)
- **Proportional at small n:** the log-log slope of share on μ is 1.05 at 500–2,000
  exomes and drops to 0.88 in the full data. μ is measured where share is proportional to
  the rate.

<a id="fig3"></a>

![D(-mu) by exome sample size under a fit proportional to mu, the straight line and the saturating curve](figures/fig3_d_by_sample_size.png)

*Data: all 101 training contexts, the least mutable 5% of sites as in Fig. 1. Each fit is
redone at each sample size, separately for CpG transitions and the rest: share
proportional to μ, the straight line (unweighted least squares, as in the pipeline), and
the saturating curve 1 − exp(−(a + b·μ)) (binomial likelihood). Bars: 95% intervals from
200 Poisson resamples of the observed counts, refitting each time. Points are spread
sideways a little to keep them apart.*

- **Up to 10,000 exomes,** D(−μ) is about 0.05 for a share proportional to μ and for
  the curve (intervals above 0 from 2,000 exomes), and −0.03 to 0.04 for the straight
  line, whose intercept takes up part of it. That 5% is the least mutable contexts' own
  rate error (mostly A>T, Section 3).
- **With more samples,** the straight line's D(−μ) climbs to 0.18 and a share
  proportional to μ falls to −0.20, both from saturation. The curve stays at 0.01–0.03.
  So nearly all of the released line's 0.18 is its shape. The curve's 0.02 is about what
  the 5% rate error comes to once saturation roughly halves it (Fig. 2b's slope, 0.51).

## 3. Is μ off, or the exome data?

If the exome scatter came from the exomes (calling, coverage or selection on synonymous
sites), mutation rates measured another way would side with μ. They don't.

<a id="fig4"></a>

![Exomes, DNMs and Roulette against mu by substitution type, and Roulette against the exomes per context](figures/fig4_rates.png)

*Data: the 88 non-CpG contexts. Each source's rate relative to μ, scaled so its total
over these contexts is 1. Exomes: observed at 1,000 exomes over possible × μ
(high-coverage training sites). DNMs: the Satterstrom 2026 synonymous SNV DNMs on the
autosomes (4,712 DDD, 9,089 ASD at these contexts), over all-coverage training sites × μ.
Roulette: its mean rate over its high-quality synonymous sites ([Seplyarskiy et al.
2023](https://doi.org/10.1038/s41588-023-01562-0), v5.2), over μ. Bars: 95% Poisson
intervals; Roulette has none (a mean over 20 million sites). b: vertical bars are the
exomes' intervals.*

- **a, C>A and A>T:** the DDD DNMs agree with the exomes: C>A 0.81 against 0.79, A>T
  0.88 against 0.90. The DNMs have nothing to do with gnomAD or its calling, so μ
  overstates these two at coding sites.
- **a, C>G:** high in exomes (1.07), DDD DNMs (1.23) and Roulette (1.12). A>G is the one
  type where exomes (1.06) and DNMs (1.00) differ.
- **a, ASD A>C:** 2.08, against 1.07 in DDD and 1.02 in the exomes. A>C is 5.4% of
  synonymous ASD DNMs and 2.8% of DDD's, the same in every DDD sub-cohort, which points to
  calling in the ASD set.
- **b:** Roulette's mean rate over exonic sites, which adds wider sequence context and a
  regional rate to the trinucleotide, follows the exomes' per-context deviations
  (r = 0.78 with the exomes' noise removed, slope 1.13). It picks up the C>A deficit
  (0.86) and the C>G excess (1.12), but puts A>T at 1.00.

<details>
<summary>Click to expand: the numbers by substitution type</summary>

| Type | Contexts | Sites | Exomes, 1,000 | DDD DNMs (n) | ASD DNMs (n) | Roulette |
|---|---|---|---|---|---|---|
| A>C | 15 | 2,235,438 | 1.02 (0.98–1.06) | 1.07 (0.93–1.23), 202 | 2.08, 758 | 1.08 |
| A>G | 16 | 4,154,763 | 1.06 (1.05–1.08) | 1.00 (0.94–1.05), 1,238 | 0.99, 2,376 | 1.00 |
| A>T | 15 | 2,173,864 | 0.90 (0.86–0.94) | 0.88 (0.74–1.04), 134 | 0.90, 266 | 1.00 |
| C>A | 15 | 2,922,652 | 0.79 (0.77–0.81) | 0.81 (0.73–0.88), 462 | 0.74, 823 | 0.86 |
| C>G | 15 | 2,558,114 | 1.07 (1.04–1.10) | 1.23 (1.13–1.34), 499 | 1.04, 814 | 1.12 |
| C>T | 12 | 5,055,059 | 1.01 (1.00–1.02) | 1.01 (0.97–1.06), 2,177 | 0.98, 4,052 | 1.01 |

Sites: high-coverage training sites. Substitution names put the reference on A or C (A>T
includes T>A, and so on).

</details>

## What it means

- **Two problems, two fixes.** The straight line's shape gives almost all of D(−μ) and
  about a third of the per-context variance; the saturating curve fixes that part. Most
  of the rest is μ not matching the mutation rate at coding sites, substitution type by
  substitution type, and no plateau shape can fix it.
- **Where μ's error comes from** isn't settled here. μ is measured on non-coding genome
  sites, so the candidates are differences in wider sequence context and regional rate
  between exons and introns (Roulette's exonic means catch part of it), and genome calling
  artifacts at AC ≤ 5 (C>A is a common artifact type). The DNMs only show that the exomes
  are right.
- **Options, untested:** calibrate μ per substitution type against coding sites (for
  example with DNMs), measure μ on coding or near-coding sites, or use per-variant rates
  such as Roulette's (the [rr report](../rr_syn_dnm_followup.md#per-variant-rates-roulette-and-how-the-pipeline-uses-it)
  has a first try). Each moves missense and pLoF expected counts too, which the
  synonymous checks here can't validate.

## How this was made

- **Data:**
  - Training sites: `../mu_calibration/data/training_v4.1.3.tsv.bgz` (the v4.1.3
    training Table, as in the mu calibration report). Its `observed_variants` arrays
    follow the Table's `exomes_freq_meta`: the full exomes, five genetic ancestry
    groups, then the global downsamplings from 10 to 556,006 exomes. Observed variants
    are those with AF ≤ 0.1% in the full exomes.
  - ppo: the per-variant exports of `../syn_outliers/scripts/per_variant_breakdown.py`
    (v4.1.3 per-variant expected Table), summarised in `data/ppo_by_context.tsv`.
  - DNMs: the Satterstrom 2026 ASD and DDD files used for rr training (synonymous SNVs on
    the autosomes, 21,333 in total), summarised in `data/dnm_by_context.tsv`.
  - Roulette: its published high-quality synonymous variants, summarised in
    `data/roulette_by_context.tsv`.
  - Contexts for the DNMs and Roulette from the UCSC hg38 reference, strand-collapsed to
    an A or C reference as in the training Table.
  - The saturating curve's a and b: `../v413_comparison/data/saturating_curve_v4.1.3.json`.
- **Scope:** autosomes, synonymous sites, full-cohort (adj) counts. Figs. 2 and 4 are
  non-CpG only: CpG transitions saturate by 10,000 exomes, and the DNMs have no
  methylation level.
- **Code:** `scripts/mu_definition.py` makes every figure and `figures/numbers.json`. The
  per-variant exports, DNM files, Roulette file and reference aren't committed; without
  them the script uses the summaries in `data/`. Figure style:
  `../mu_calibration/scripts/report_style.py`.
