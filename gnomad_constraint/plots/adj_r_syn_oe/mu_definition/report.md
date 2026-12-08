# How much of the per-context scatter comes from how μ is defined?

A short follow-up to the [mu calibration report](../mu_calibration/report.md) (2026-12-07).
That report found that most of the spread of synonymous O/E between mutation contexts is
not a function of μ, and is still there after the saturating curve
([What neither model fixes](../mu_calibration/report.md#what-neither-model-fixes-and-whether-fixing-it-would-overfit)).
This one asks how much of that spread comes from the way μ itself is measured: the share
of intronic and intergenic sites with a rare variant in a 1,000-genome downsample of
gnomAD genomes. The worry behind it: the calibration step takes every difference in μ
between contexts as exact, in size and direction, rather than allowing that μ itself may
be off ([Section 4](#4-does-the-calibration-lean-too-hard-on-μ) takes this point by point,
with the mu calibration report's figures repeated so it reads in one place).

## Summary

- **How μ is made (Figs. 1–2).** μ is the share of non-coding sites in 1,000 gnomAD
  genomes that carry a rare variant, per context, scaled to 1.2 × 10⁻⁸. Its own sampling
  noise is at most ±2.7% per context. Which 1,000 genomes are used moves it by an SD of
  1–3.5% per context (up to 10% for a single context), against the 13% by which contexts
  miss the exomes, and no group's μ fits the exomes better.
- **The per-variant ppo is the plateau line, one value per context.** Every variant in a
  context gets the same predicted proportion observed, within 6 × 10⁻⁵ of the released
  line, so all of the spread in observed / ppo (0.57 to 1.44 by context) is in how each
  context's observed share differs from the line (Fig. 3).
- **The 1,000-sample size doesn't distort μ.** With the exomes downsampled to 1,000
  samples, the share observed rises almost exactly in proportion to μ (log-log slope
  1.05), so μ is measured before saturation matters.
- **The scatter is there from the start.** At 1,000 exomes the contexts already scatter
  around the trend in μ by 19% (SD beyond noise), and it is the same scatter as in the
  full data (correlation 0.92 with noise removed). Saturation then shrinks it to 13%
  (Fig. 4).
- **How much is μ:** of the context-to-context variance of observed / ppo on non-CpG
  sites, 31% is the trend in μ (the straight line's shape, which the curve removes), 58%
  is per-context scatter already present at 1,000 exomes, 10% is per-context scatter that
  only appears in larger samples, and under 1% is noise.
- **μ is right about large differences, not small ones.** μ explains 96% of the
  variance of log share observed between non-CpG contexts, and pairs more than 1.5×
  apart in μ are almost never in the wrong order. But pairs μ puts within 10% of each
  other are in the wrong order 35% of the time in the full data, where noise alone gives
  5%; within 10–25%, 23% against 0% (Fig. 7).
- **The DNMs side with the exomes, so μ is what's off.** For the two biggest deviations,
  the DDD de novo mutations, which don't involve gnomAD, agree with the exomes: C>A 0.81
  (exomes 0.79) and A>T 0.88 (0.90) of what μ predicts. C>G is high in both (1.23 and
  1.07). μ, measured on non-coding genome sites, overstates C>A by about 20% and A>T by
  about 10% at coding synonymous sites (Fig. 6).
- **D(−μ) is almost all the line.** At 1,000–10,000 exomes D(−μ) is about 0.05 or less
  under any fit. In the full data the straight line gives 0.18 and the saturating curve
  0.02. μ's own error in the least mutable contexts (mostly A>T) is the 0.05 at small
  sample sizes, and about 0.02 at full size once saturation compresses it (Fig. 5).
- **Genes average the error out; small sets don't.** A set of variants in one context
  carries a 12% error in its expected count, 10 contexts 3%; per gene, correcting each
  context moves expected counts by only 0.5–1.2% (Fig. 8).
- **Why the 5% test matters even though those contexts look close to the line (Figs.
  9–10).** In share observed the least mutable 5% miss the line by only 0.011, a third of
  the typical miss, but as a ratio that is 17%, and they all miss the same way. Random 5%
  sets of sites land within about 0.88–1.11 from per-context scatter alone; the least
  mutable 5% (0.82) are lower than 99.9% of them. The test doesn't ask for every context
  on the line: it asks that the misses not line up with μ, which the curve achieves with
  no extra parameters.
- **But the least mutable 5% is a fragile test (Fig. 11).** It is 9 contexts of two
  types, chosen by the part of μ we trust least (ranked by the exomes' own rate, a third
  of them change). It reliably flags the line (D(−μ) 0.13–0.19 under every definition of
  μ), but can't resolve anything under about ±0.1: under the curve D(−μ) ranges from
  −0.03 to 0.05 with the definition of μ, random 5% sets of sites give −0.08 to 0.11, and
  the curve's 0.02 is A>T (0.96) and A>C (1.08) cancelling. Whole-range checks are
  better for anything finer.
- **What is left after the curve is a rate problem, not a shape problem.** Rates that
  match coding sites by substitution type would be the next step. Roulette's mean over
  exonic synonymous sites already follows the exomes' per-context deviations (correlation
  0.78), and catches C>A and C>G, but not A>T. Not tested in the pipeline here.
- **Caveat on the DNMs:** the ASD DNMs have twice the DDD share of A>C (5.4% against 2.8%
  of synonymous DNMs), which looks like a calling artifact, so Fig. 6 leans on DDD. Worth
  checking before they're used for anything that splits by substitution type.

---

## How μ is computed

μ is computed once, from gnomAD v3.1.2 genomes, by
[`get_annotations_for_computing_mu`](https://github.com/broadinstitute/gnomad-constraint/blob/7ad38b51e488ffc6d4910fbd4f4f863b2de1e346/gnomad_constraint/utils/constraint.py#L229-L374)
(which sites and variants count) and
[`calculate_mu_by_downsampling`](https://github.com/broadinstitute/gnomad-constraint/blob/7ad38b51e488ffc6d4910fbd4f4f863b2de1e346/gnomad_constraint/utils/constraint.py#L1221-L1274)
(the counts and the scaling). v4.1.1 and v4.1.3 use the same μ.

<a id="fig1"></a>

![How mu is computed: every possible change, the neutral sites kept, which variants count in 1,000 genomes, the share seen per context, and the one factor that turns shares into mu](figures/fig1_mu_abstract.png)

*Data: the v4.1.3 mutation rate Table; a–c are drawings, d–e are the real numbers. A
context is the trinucleotide, ref and alt, with the reference written as A or C (a G or T
reference is counted as its reverse complement) and, at CpG transitions only, the
methylation level. d: each square is 1 in 1,000 of that context's possible SNVs. e: all
104 contexts, with μ on the top axis and the share seen on the bottom one.*

- **a, every possible change:** each base can change to any of the other three, and a
  context is the base with its two neighbours plus the new base (here AAA, A>C).
- **b, keep neutral sites:** only intronic and intergenic sites count, with mean genome
  depth 15–60 and a GERP score between −3.99 and 2.66, meant to leave out conserved
  sites: 1.94 billion bases, 5.8 billion possible SNVs.
- **c, look in 1,000 genomes:** a site counts as seen if a passing variant is there in 1
  to 5 copies among the 1,000-genome downsample. A site whose variant is in more than 5
  copies, or fails filters, is dropped from both counts. 26.4 million SNVs are seen.
- **d, share seen per context:** seen over possible. For AAA, A>C it is 316,894 of
  151,578,272, or 0.21%; for the most mutable context, a methylated CpG transition, 16%.
- **e, one factor turns shares into μ:** every share is multiplied by the same
  8.81 × 10⁻⁷, so that the average over all bases is 1.2 × 10⁻⁸ per generation
  (AAA, A>C: 1.84 × 10⁻⁹). The factor doesn't change any ratio between contexts: those
  come from the shares alone.
- **So μ differs from the exome data in four ways:** genomes rather than exomes,
  non-coding rather than coding sites, 1,000 samples rather than 730,947, and up to 5
  copies in those 1,000 rather than AF ≤ 0.1% in the full exomes. The exome downsamplings
  stored in the training Table separate the sample size from the other three
  (Section 2).

<a id="fig2"></a>

![Mu per context, its sampling precision, mu from each genetic ancestry group's 1,000 genomes, and the share seen in all genomes against 1,000](figures/fig2_mu_data.png)

*Data: all 104 contexts of the mutation rate Table, coloured by substitution type, CpG
transitions by methylation level (m0–m2). b: the 95% interval of μ from the Poisson count
of seen SNVs alone; the shaded band is the per-context error against the exomes measured
in [Fig. 4c](#fig4) (13–19%). c: non-CpG contexts only. The first five columns are μ
computed the same way from each genetic ancestry group's own 1,000-genome downsample,
over μ from the global one. The last, shaded column puts the exomes' miss on the same
scale: each context's share observed in all exomes over the trend in μ, as in
[Fig. 4b](#fig4). SD per context under each column. d: the share seen among all 76,156 genomes against the share seen among
the 1,000 (same sites); dashed: proportional to the 1,000, fitted on the 20 least mutable
contexts.*

- **a:** μ spans 12.5-fold over the 92 non-CpG contexts (0.09–1.14 × 10⁻⁸) and runs to
  14 × 10⁻⁸ at the most methylated CpG transitions.
- **b: μ isn't noisy, it's off.** μ is a ratio of counts, and the counts are large: even
  the rarest context has 5,290 SNVs seen (the median context 171,511). Counting alone
  would move μ by at most ±2.7%, and usually ±0.5%. Contexts miss the exomes by 13–19%,
  so that miss isn't counting noise in μ. It's μ measuring something slightly different
  from the rate at coding sites.
- **c: which 1,000 genomes matters, but much less than the exome miss.** μ from one
  genetic ancestry group's 1,000 genomes differs from the global one by an SD of 0.9–3.5%
  per context, against 12.8% for the exomes (last column). The changes aren't nothing:
  single contexts move by up to 10% (eas and nfe), and eas shifts whole substitution
  types by 3–5% (A>T +5%, C>T −3%, C>G −3%). In variance, the most different group (eas)
  is 7% of the exome miss and the others 0.5–2%.
- **No group's μ is closer to the exomes.** The shifts don't line up with the exome miss
  (correlation −0.15 to 0.19 per context), and the per-context scatter against the exomes
  stays at 12.6–13.6% with any group's μ, against 12.8% with the global one.
- **Overall:** for the scatter across all contexts, which 1,000 genomes define μ matters
  little; for single contexts and single substitution types it can matter by 3–10%. That
  matters most for anything that leans on a few contexts, and the least mutable 5% is
  exactly that: 9 contexts, 79% of them A>T, the type eas shifts most. Section 6 takes
  this up.
- **d: why 1,000 genomes.** In all 76,156 genomes the most mutable sites saturate (CpG
  transitions up to 93% seen), so the share stops tracking the rate; in 1,000 genomes it
  is still proportional. Even outside CpG, μ from all genomes would differ from μ from the
  1,000 by an SD of 6% per context. It also fits the full exome data a little better
  (per-context scatter around the trend 11% instead of 13%), so a little of the scatter
  comes from measuring at 1,000 samples rather than at a size closer to the exomes', but
  most of it doesn't.

## 1. The per-variant ppo is the plateau line

<a id="fig3"></a>

![Per-variant ppo against mu, against the share observed, their ratio and the sites per context, with the least mutable 5% ringed](figures/fig3_ppo.png)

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

<a id="fig4"></a>

![Variance split of the per-context scatter, 1,000 exomes against all exomes, and the scatter and its correlation by sample size](figures/fig4_sample_size.png)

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

<a id="fig5"></a>

![D(-mu) by exome sample size under a fit proportional to mu, the straight line and the saturating curve](figures/fig5_d_by_sample_size.png)

*Data: all 101 training contexts, the least mutable 5% of sites as in Fig. 3. Each fit is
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
  the 5% rate error comes to once saturation roughly halves it (Fig. 4b's slope, 0.51).

## 3. Is μ off, or the exome data?

If the exome scatter came from the exomes (calling, coverage or selection on synonymous
sites), mutation rates measured another way would side with μ. They don't.

<a id="fig6"></a>

![Exomes, DNMs and Roulette against mu by substitution type, and Roulette against the exomes per context](figures/fig6_rates.png)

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

## 4. Does the calibration lean too hard on μ?

The plateau model gives each context an expected share f(μ), with two parameters per
group (CpG transitions, everything else) and nothing per context. So it takes every
difference in μ between two contexts as exact, in size and in direction. Point by point:

### The model has no per-context freedom

[Fig. 3a, b](#fig3): every context's ppo is the line at its μ, with no spread within a
context and no per-context term.

### μ gets the large differences right, and the small ones only partly

<a id="fig7"></a>

![Share observed against mu at 1,000 and all exomes, and the share of context pairs in the wrong order by how far apart mu puts them](figures/fig7_order.png)

*Data: the 88 non-CpG contexts of Fig. 4. a: share of possible sites observed against μ,
coloured by substitution type as in Fig. 4b; variance explained: 1 minus the variance of
the residual around a quadratic in log μ over the variance of log share, both less the
binomial variance. b: for every pair of contexts, whether their share observed is in the
opposite order to their μ, binned by the ratio of their μ (pairs per bin under the
labels). Bars: 95% bootstrap over contexts (200 resamples). Open markers: the same with
counts drawn from a smooth trend in μ (Poisson, 200 draws), that is, if μ were exactly
right.*

- **a:** μ spans 12.5-fold over these contexts and explains 94% (1,000 exomes) and 96%
  (all exomes) of the variance of log share observed, beyond noise. On that scale μ is
  good.
- **b:** contexts more than 1.5× apart in μ are almost never in the wrong order (1.3% of
  pairs 1.5–2× apart, none further apart). Contexts μ puts within 10% of each other are
  in the wrong order 35% of the time in the full data, where noise alone gives 5%;
  within 10–25%, 23% against 0%; within 25–50%, 7% against 0%. 50% would mean μ says
  nothing about their order.
- **At 1,000 exomes** noise alone already puts 29% of the closest pairs in the wrong
  order, so the full data is the cleaner test. The size of the error is in
  [Fig. 4c](#fig4): 19% per context at 1,000 exomes, 13% in the full data.

<a id="mc-fig2"></a>

![From the mu calibration report: synonymous O/E of every mutation context against its mutation rate, in v2.1.1, v4.1.1 and v4.1.3](../mu_calibration/figures/fig2_contexts_by_mu.png)

*From the mu calibration report ([its Fig. 2](../mu_calibration/report.md#3-on-synonymous-sites-in-every-release)):
each release's plateau model on the high-coverage synonymous training sites it was fit
on, one point per context with at least 1,000 possible sites, sized by sites, with 95%
Poisson intervals; O/E relative to the total. Coloured by transversion, non-CpG
transition and CpG, not by substitution type.*

- **The per-context scatter is there in every release,** v2.1.1 included, with a similar
  pattern: it isn't specific to the v4 exomes.

### It's μ, not the exomes

[Fig. 6a](#fig6): the DDD DNMs agree with the exomes for C>A and A>T, so μ is what's off.

### The errors show up as scatter, not as a trend

[Fig. 4a](#fig4) (31% trend, 58% per-context) and [Fig. 5](#fig5) (the curve takes D(−μ)
to 0.02). Because the line or curve is fit against μ as measured, it is right on average
at each μ; errors in μ don't tilt it, they scatter around it.

<a id="mc-fig6"></a>

![From the mu calibration report: each context's synonymous O/E along the ranking by mutation rate, with what mu alone predicts, under the lines and the curves](../mu_calibration/figures/fig6_calibration.png)

*From the mu calibration report ([its Fig. 6](../mu_calibration/report.md#6-why-only-the-first-5-a-continuous-view)):
v4.1.3 training sites, all 101 contexts, sized by sites and coloured by substitution
type. a, b: x is the percentile of sites ranked by μ; c, d: μ on a log scale. Line: O/E of
all sites near each point of the ranking, what a ranking by μ alone picks up. a, c:
released lines; b, d: saturating curves.*

- **Under the curves (b, d) the line is close to flat,** so μ alone predicts little, but
  the contexts still scatter around it (SD 0.088, against 0.110 under the lines): that
  scatter is mostly μ's per-context error.

### Genes average it out; small sets don't

<a id="fig8"></a>

![Error in a set's expected count against the number of contexts it spans, and held-out context O/E spread by model for synonymous, missense and pLoF](figures/fig8_sets_missense.png)

*Data: a: each non-CpG context's error is its full-data deviation from the trend in μ
(Fig. 4), scaled so the expected-weighted mean is 1; a set's error is the
expected-weighted mean over its contexts, minus 1. 4,000 random sets of each size. Lines:
the SD of the change in each gene's expected count when per-context levels are put on top
of the curves (mu calibration report, unflagged MANE Select genes). b: the mu calibration
report's held-out test ([What neither model fixes](../mu_calibration/report.md#what-neither-model-fixes-and-whether-fixing-it-would-overfit)):
each model fit on synonymous sites in a random half of the genes, context O/E spread
measured on the other half; per-context levels shrunk by 300 expected variants.*

- **a:** a set of variants in one context carries a 12% error in its expected count
  (RMS), 5 contexts 5%, 10 contexts 3.4%, 40 contexts 1.2%. Genes span most contexts in
  similar proportions, so per-context corrections move them by an SD of only 0.6%
  (synonymous), 0.5% (missense) and 1.2% (pLoF), against a median Poisson SD of each
  gene's own count of 6.9%, 4.3% and 14.7%.
- **Real small sets can be worse than random ones:** a set drawn from one substitution
  type shares that type's offset (C>A about −20% at the rate level, Fig. 6a) rather than
  averaging it out.

<a id="mc-fig15"></a>

![From the mu calibration report: gene-level O/E and LOEUF under the saturating curves against the released lines](../mu_calibration/figures/fig15_gene_level.png)

*From the mu calibration report ([its Fig. 15](../mu_calibration/report.md#what-the-curve-changes-for-genes)):
per-transcript O/E and O/E upper 95% interval under the saturating curves against the
released lines, unflagged MANE Select transcripts with at least 10 expected. This is a
different change (curve instead of line, not per-context levels), shown for how little
gene-level metrics move against each other when expected counts change by context.*

### Synonymous levels don't carry over to missense

- **[Fig. 8b](#fig8):** per-context levels fit on synonymous sites take the held-out
  synonymous spread from 0.088 (curves) to 0.009, but leave missense at 0.095 (curves
  0.089) and take pLoF only from 0.194 to 0.172.
- **So part of each synonymous offset is specific to synonymous sites,** or missense has
  its own per-context pattern (selection differs by context). Either way, a correction
  for μ should come from an independent rate, such as DNMs, rather than from synonymous
  O/E.

<a id="mc-fig16"></a>

![From the mu calibration report: context O/E with gene-bootstrap intervals, the spread of per-gene O/E within each context, and overdispersion by context](../mu_calibration/figures/fig16_variance.png)

*From the mu calibration report ([its Fig. 16](../mu_calibration/report.md#what-neither-model-fixes-and-whether-fixing-it-would-overfit)):
high-coverage sites. a–c: context O/E under the released lines with 95% intervals from
resampling genes; d–f: the 10th–90th percentile of per-gene O/E within each context,
next to binomial sampling alone (grey); g–i: per-gene variance within each context over
the binomial variance.*

- **The per-context offsets are as large on missense as on synonymous sites (a–c), and
  none of it is noise:** gene-bootstrap intervals are barely wider than binomial ones.

## 5. Why the 5% test matters when the least mutable contexts aren't further off

On the share-observed plot the least mutable contexts sit just under the line, closer to
it than many other contexts ([Fig. 3c](#fig3), and Fig. 10a below), and no model should be expected to put
every context on its line: that would be overfitting. So why does a test on the least
mutable 5% weigh so much? Because it asks a different question: not whether each context
is on the line, but whether the misses line up with μ.

<a id="fig9"></a>

![Illustration with made-up contexts: scatter around the right shape passes the 5% test, no scatter around the wrong shape fails it](figures/fig9_scatter_vs_trend.png)

*An illustration with made-up data: 180 contexts with μ spread evenly on a log scale over
the real non-CpG range and equal sites each, so the least mutable 5% is 9 contexts, as in
the real data. The true share follows the saturating curve fit to the real v4.1.3 data.
a, c: each context's share is the truth times a random ±12% (log-normal SD 0.12, about
the real per-context error); the model is the true curve. b, d: every context is exactly
on the truth; the model is the straight line fit to them as in the pipeline (unweighted).
Spread of D(−μ) over 1,000 redraws of a's scatter.*

- **a, c: big misses, no trend.** Contexts miss the model by 0.030 in share on average,
  three times more than in b, but in every direction at every μ. The least mutable 5%
  pool to D(−μ) near 0; over redraws D(−μ) stays within about ±0.08. The test passes.
- **b, d: small misses, all the same way.** Contexts miss the line by only 0.011 in share
  on average (0.014 for the least mutable 5%), but the line is the wrong shape, so the least mutable contexts are all
  below it. As a ratio that small gap is 17–20%, and it is there in every redraw:
  D(−μ) = 0.17. The test fails.
- **So the 5% test isn't asking for every point on the line.** Scatter that has nothing
  to do with μ passes it; a model that is the wrong shape fails it, however close its
  points look.

<a id="fig10"></a>

![The real contexts: miss in share and in O/E, the least mutable 5% against random 5% sets of sites, and held-out D(-mu) by model](figures/fig10_why_5pct.png)

*Data: the v4.1.3 training sites, contexts with more than 100 sites, coloured as in
Fig. 3, the least mutable 5% ringed. a, b: the released line's miss for each context, as
a difference in share observed and as a ratio. c: O/E of the least mutable 5% of sites,
relative to all sites, against 10,000 random sets of contexts that also cover 5% of sites
(contexts drawn in random order until 5% of sites, the last one in part), under the
released line and the saturating curve. d: the mu calibration report's held-out test
(fit on synonymous sites in half the genes, scored on the other half), D(−μ) by model;
parameters in brackets, per-context levels shrunk by 300 expected variants.*

- **a, b: a small miss in share is a large one in O/E.** The least mutable 5% sit 0.011
  below the line in share, a third of the typical miss (SD 0.030). But their shares are
  only about 0.06, so as a ratio that is 17% (pooled O/E 0.83), against a typical
  per-context spread of 14%. The line is fit to the share, without weights, so it trades
  small absolute misses at the low end for better fits higher up; O/E, LOEUF and every
  enrichment are ratios.
- **c: random 5% sets vary, but not that much.** Because each context is off by about
  13%, any 5% of sites, which is only a handful of contexts, has an O/E within roughly 0.88–1.11
  of the total (95% of random sets). The least mutable 5% under the line, 0.82, is lower
  than all but 0.1% of them: the misses line up with μ. Under the curve it is 0.98, in
  the middle of the random sets.
- **d: the trend is fixed with no extra parameters; more parameters don't carry over.**
  The curve has the same four parameters as the lines and takes held-out D(−μ) from 0.18
  to 0.02 on synonymous and from 0.20 to 0.04 on missense. Fourteen or about 104
  parameters fit synonymous sites further but don't improve missense (0.04–0.05) or pLoF
  (0.16–0.17 under every model but the lines, so something other than the plateau shape
  is behind pLoF's).
- **Why a trend matters more than scatter.** Per-context scatter averages out over any
  set that mixes many contexts (Fig. 8a). A trend with μ doesn't: it biases every
  comparison between sets that differ in μ, whatever their size, and any set chosen by
  something that correlates with substitution type, CpG content or base composition
  differs in μ. A random-looking scatter of ±13% per context is what
  we should expect and carry as uncertainty; a systematic 17% at one end of μ is a
  calibration error.
- **How much it matters in practice:** little for gene-level constraint (genes mix
  contexts) and for how the Genetics Gym methods rank, as the
  [mu calibration report](../mu_calibration/report.md#7-how-much-it-matters-and-when)
  found; more for small sets at either end of μ. The fix is cheap, which is the main
  reason to make it.

## 6. Why the least mutable 5% is a fragile test

Section 5 says why a trend with μ matters. This section asks whether the least mutable
5% of sites is a good place to look for one. It is a small, unusual slice: 9 contexts
from two substitution types, picked by the part of μ we trust least.

<a id="fig11"></a>

![Which contexts are in the least mutable 5% under each definition of mu, D(-mu) under each, the curve passing by cancellation, and D(-mu) at other cutoffs](figures/fig11_fragile.png)

*Data: the v4.1.3 training sites, all 101 contexts. Definitions of μ: the global
1,000-genome downsample (the released μ); each genetic ancestry group's own 1,000; all
76,156 genomes; and the global μ rescaled per substitution type by the DDD DNM ratios of
Fig. 6a ("DNM"). a: each context that falls in the least mutable 5% of sites under any
definition, shaded by how much of it falls inside (light: only part); the last column ranks
by the exomes' own rate (the exome-implied μ, Section 2) rather than by any μ. b, d:
D(−μ) with the line and curve refit under each definition; intervals from resampling the
101 contexts (200 times); grey: 95% of random sets of contexts covering the same share of
sites, under the curve. c: each of the 9 contexts' O/E under the released line (open) and
the curve (filled), relative to all sites.*

- **a: the set is 9 contexts of two types, and which 9 depends on μ's weakest part.** The
  9 contexts' μ are all within 22% of each other (0.091–0.111 × 10⁻⁸), the range where μ
  puts a quarter to a third of context pairs in the wrong order ([Fig. 7b](#fig7)).
  The ancestry groups keep the same set (nfe drops one context), but all genomes swap one,
  the DNM-rescaled μ drops all four A>C contexts, and ranked by the exomes' own rate a
  third of the set changes (not a fairer test, since it ranks by the outcome, but a
  measure of how much the set rests on μ): GAC, GAT and TAC A>C leave, and TAA A>T and AAC A>T/A>C, among
  the most depleted contexts of all (O/E 0.57–0.68 under the line), come in.
- **b: it reliably catches the line, and nothing smaller.** Under every definition of μ
  the line's D(−μ) is 0.13–0.19, with every interval above 0. Under the curve it ranges
  from −0.03 (DNM-rescaled) to 0.05 (all genomes), its intervals span about ±0.07, and
  random 5% sets of sites already give −0.08 to 0.11. A D(−μ) under about 0.1 can't be
  told apart from picking 5% of sites at random.
- **c: the curve's pass is two errors cancelling.** Under the curve the A>T contexts
  (79% of the sites) sit at 0.96 and the A>C contexts at 1.08, which pool to 0.98. Per
  context the curve still runs from 0.79 (AAA A>T) to 1.11. A D(−μ) near 0 doesn't mean
  the least mutable contexts are right: the DNMs say μ overstates A>T by about 12%
  (Fig. 6a).
- **d: the answer depends on where the cutoff falls.** The line's D(−μ) is 0.21 at 1%,
  0.18 at 5%, 0.10 at 20% and 0.03 at 50%; the noise band widens as the slice shrinks,
  and the 1% slice is part of a single context (CAA A>T). The curve stays near 0.02
  at every cutoff, inside the band each time.
- **So it is a blunt instrument.** It is good for one thing: flagging a large systematic
  shape error, which it does for the released line under every definition of μ and every
  cutoff up to 10%. It is a poor way to fine-tune a model, to choose between two good
  models, or to judge μ at the low end, because its answer rests on a handful of contexts
  whose membership, μ and O/E are each uncertain at the ±0.1 level.
- **Better checks** look at the whole range at once: the calibration trend along μ
  ([mu calibration Fig. 6](#mc-fig6)), O/E by substitution type ([Fig. 6a](#fig6)), and
  per-context scatter with uncertainty from resampling contexts ([Fig. 10c](#fig10)),
  with DNMs as an independent check on μ itself. For Genetics Gym, a benchmark D for any
  5% of variants inherits the same ±0.1 floor from per-context scatter whenever those
  variants sit in few contexts.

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
  - μ and its genome counts: the rows of the v4.1.3 mutation rate Table,
    `gs://gnomad/v4.1.3/constraint_final_fixes/mutation_rate/gnomad.v4.1.3.mutation_rate.ht`,
    flattened into `data/mutation_rate_by_context.tsv` (possible SNVs, and seen SNVs and
    μ for all genomes, the global 1,000-genome downsample and each genetic ancestry
    group's).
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
  - Fig. 11's "DNM" μ: the global μ times the DDD DNM ratio of its substitution type
    (Fig. 6a); CpG transitions unchanged. It is an illustration of a plausible correction,
    not a proposal: the ratios' intervals are wide.
- **Scope:** autosomes, synonymous sites, full-cohort (adj) counts. Figs. 4, 6, 7 and 8a
  are non-CpG only: CpG transitions saturate by 10,000 exomes, and the DNMs have no
  methylation level.
- **Gene-level and held-out numbers (Figs. 8 and 10d):** read from the mu calibration report's
  `../mu_calibration/figures/numbers_gene_level.json`. The figures labelled "from the mu
  calibration report" in Section 4 are that report's, shown here unchanged.
- **Code:** `scripts/mu_definition.py` makes Figs. 1–10 and `figures/numbers.json`
  (the figures from the mu calibration report are that report's). The per-variant exports, DNM files, Roulette file and reference aren't committed; without
  them the script uses the summaries in `data/`. Figure style:
  `../mu_calibration/scripts/report_style.py`.
