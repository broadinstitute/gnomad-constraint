# How much of the per-context scatter comes from how μ is defined?

> **Archived.** This branch is no longer updated. The current version of this
> report is [`mu_definition/report.md`](https://github.com/broadinstitute/gnomad-constraint-analysis/blob/main/mu_definition/report.md) in the private
> [gnomad-constraint-analysis](https://github.com/broadinstitute/gnomad-constraint-analysis) repo, with the other constraint analyses.

A short follow-up to the [mu calibration report](../mu_calibration/report.md) (2026-12-07),
which found that most of the spread of synonymous O/E between mutation contexts isn't a
function of μ and is still there under the saturating curve
([What neither model fixes](../mu_calibration/report.md#what-neither-model-fixes-and-whether-fixing-it-would-overfit)).
The worry behind this one: the calibration step takes every difference in μ between
contexts as exact, in size and direction, rather than allowing that μ itself may be off.
It asks two questions: how much of that spread comes from μ, and what that means for the
test on the least mutable 5% of sites.

<details open>
<summary>Terms</summary>

- **μ:** each context's mutation rate, from the share of non-coding sites with a rare
  variant in 1,000 gnomAD genomes, the **share seen** ([Fig. 1](#fig1)).
- **Share observed:** the share of possible synonymous sites with a variant in the exomes
  (the plateau training sites).
- **ppo:** the per-variant predicted proportion observed, the plateau model's prediction
  at the context's μ. O/E is observed over possible × ppo.
- **The line, the curve:** the released plateau model, a straight line in μ (one for CpG
  transitions, one for the rest), and the saturating curve 1 − exp(−(a + bμ)) of the mu
  calibration report.
- **Trend in μ:** a smooth fit (a quadratic in log μ) of log share observed across
  contexts. **Per-context error:** a context's share observed over that trend. Its SD
  across contexts, the **per-context scatter**, is 13% in all exomes and 19% at 1,000
  exomes ([Fig. 4c](#fig4)).
- **D(−μ):** 1 − (O/E of the least mutable 5% of sites, ranked by μ) / (O/E of all
  sites). 0 means the least mutable sites are predicted as well as the rest.

</details>

## Summary

**The answer:** most of it is μ, but not μ's noise or the choice of genomes. Of the
variance of observed / ppo between non-CpG contexts, 58% is μ misstating each context's
synonymous rate at coding sites (already there at 1,000 exomes; the DNMs confirm it for
C>A) and 31% is the released line's shape, which the curve removes. The least mutable 5%
test reliably catches that shape error, but it is too small and too tied to μ's weakest
part to judge anything finer.

### How much of the scatter is μ

- **μ's counting noise and the choice of genomes are small (Figs. 1–2).** Counting moves
  μ by an SD of at most 1.4% per context; using one genetic ancestry group's 1,000 genomes
  instead of the global 1,000 moves it by 0.9–3.5%, against a per-context scatter of 19%
  at the same sample size. No group's μ fits the exomes better. μ from all genomes does:
  30% less variance in all exomes, 16% less at 1,000 exomes.
- **The model has no per-context freedom (Fig. 3).** Every variant in a context gets the
  line's ppo at that context's μ (within 6 × 10⁻⁵), so all the spread in observed / ppo
  (0.57 to 1.44 by context) is how each context's share observed differs from the line.
- **The scatter is there from the start (Fig. 4b–d).** At 1,000 exomes, μ's own sample
  size, where share observed is still proportional to μ, the contexts already scatter by
  19% around the trend in μ, and it is the same scatter as in all exomes (r = 0.92). It
  shrinks to 13% with more samples, more than the curve's saturation alone would shrink
  it.
- **How much is μ (Fig. 4a):** of the variance of log(observed / ppo) across non-CpG
  contexts, the trend in μ is 31%, per-context error already present at 1,000 exomes 58%,
  per-context error that appears only in larger samples 10%, and noise 0.4%. Allowing for
  substitution type first, the trend's share falls to 9%: type and μ line up at the low
  end.
- **μ's per-context error is small against its range, large against close neighbours
  (Fig. 7).** μ explains 96% of the variance of log share observed. Contexts more than 1.5×
  apart in μ are almost never in the wrong order, but contexts μ puts within 10% of each
  other are in the wrong order 35% of the time, where noise alone gives 5%; a constant 13%
  error per context predicts 41%.
- **The DNMs confirm μ is off for C>A (Fig. 6).** The DDD de novo mutations, which don't
  involve gnomAD, agree with the exomes on C>A (0.81 against 0.79 of what μ predicts). For
  A>T they point the same way (0.88) but can't rule out μ being right (0.74–1.04). For A>G
  they side with μ, and for C>G they sit above both μ and the exomes (1.23 against 1.07).
- **Most of μ's error is within substitution types (Fig. 4).** Whole types account for
  about a quarter of the per-context variance (23%); the rest differs between contexts of
  the same type. Roulette's mean rates over exonic sites follow the exomes context by
  context (r = 0.78, and 0.79 within types).
- **Genes average the error out; small sets don't (Fig. 8a).** A set of variants in one
  context carries a 12% error in its expected count, a set spread over 10 contexts 3%. Per
  gene, correcting each context moves expected counts by only 0.5–1.2%.
- **The synonymous offsets don't carry over to missense (Fig. 8b).** Neither one line per
  substitution type nor per-context levels fit on synonymous sites reduce the held-out
  missense spread.

### What it means for the least mutable 5% test

- **D(−μ) is almost all the line's shape (Fig. 5).** Up to 10,000 exomes D(−μ) is about
  0.05–0.08 under the curve and under a fit proportional to μ. In all exomes the line gives
  0.18 and the curve 0.02. The curve's 0.02 isn't μ's error compressed by saturation (the
  least mutable contexts are only 6% observed): the curve passes partly by cancelling.
- **Why the test matters though those contexts look close to the line (Figs. 9–10).** In
  share observed the least mutable 5% miss the line by only 0.011, a third of the typical
  miss, but relative to all sites that is 18% low, and they all miss the same way. Random
  sets of 5% of sites land within 0.88–1.11 under the line; the least mutable 5% (0.82) are
  lower than 99.9% of them. The test doesn't ask for every context on the line, only that
  the misses not line up with μ, which the curve achieves with no extra parameters.
- **But it is a fragile test (Fig. 11).** It is 9 contexts of two substitution types,
  picked by the part of μ we trust least; ranked by the exomes' own rate, a third of them
  change. It flags the line under the released and ancestry μs (0.18–0.19, above the 0.13
  that random 5% sets reach), and only at the edge with all-genome or DNM-rescaled μ
  (0.13–0.14). Under the curve, D(−μ) runs from −0.03 to 0.05 with the definition of μ,
  inside what random 5% sets give (−0.08 to 0.11), and its 0.02 is A>T (0.96) and A>C
  (1.08) cancelling.
- **Caveat on the DNMs:** A>C is 8.3% of the ASD cohort's non-CpG synonymous DNMs and
  4.3% of DDD's, which looks like a calling artifact in the ASD set, so Fig. 6 leans on
  DDD.

---

## How μ is computed

μ is computed once, from gnomAD v3.1.2 genomes, by
[`get_annotations_for_computing_mu`](https://github.com/broadinstitute/gnomad-constraint/blob/18edb246f16f4c6ec524f34ddd1f1d4e7320fb1b/gnomad_constraint/utils/constraint.py#L227-L374)
(which sites and variants count) and
[`calculate_mu_by_downsampling`](https://github.com/broadinstitute/gnomad-constraint/blob/18edb246f16f4c6ec524f34ddd1f1d4e7320fb1b/gnomad_constraint/utils/constraint.py#L1183-L1245)
(the counts and the scaling). v4.1.1 and v4.1.3 use the same μ.

<a id="fig1"></a>

![How mu is computed: every possible change, the neutral sites kept, which variants count in 1,000 genomes, the share seen per context, and the one factor that turns shares into mu](figures/fig1_mu_abstract.png)

*Data: the v4.1.3 mutation rate Table; a–c are drawings, d–e the real numbers. A context
is the trinucleotide, ref and alt, with the reference written as A or C (a G or T reference
is counted as its reverse complement) and, at CpG transitions only, the methylation level
(m0–m2).*

- **a, every possible change:** each base can change to any of the other three; a context
  is the base with its two neighbours plus the new base (here AAA, A>C).
- **b, keep neutral sites:** only intronic and intergenic sites with mean genome depth
  15–60 and a GERP score from −3.99 to 2.66, meant to leave out conserved sites: 1.94
  billion bases, 5.8 billion possible SNVs.
- **c, look in 1,000 genomes:** a site counts as seen if a passing variant is there in 1
  to 5 copies in the 1,000-genome downsample. A site whose variant is in more than 5
  copies, or fails filters, is dropped from both counts. 26.4 million SNVs are seen.
- **d, share seen per context:** seen over possible. For AAA, A>C it is 316,894 of
  151,578,272, or 0.21%; for the most mutable context, a methylated CpG transition, 16%.
- **e, one factor turns shares into μ:** every share is multiplied by the same
  8.81 × 10⁻⁷, so that the average over all bases is 1.2 × 10⁻⁸ per generation (AAA, A>C:
  1.84 × 10⁻⁹). The factor doesn't change any ratio between contexts.
- **So μ differs from the exome data in four ways:** genomes rather than exomes,
  non-coding rather than coding sites, 1,000 samples rather than 730,947, and up to 5
  copies in those 1,000 rather than AF ≤ 0.1% in the full exomes. The exome downsamplings
  stored in the training Table separate the sample size from the other three (Section 2).

<a id="fig2"></a>

![Mu per context, its counting noise, mu from each genetic ancestry group's 1,000 genomes, and the share seen in all genomes against 1,000](figures/fig2_mu_data.png)

*Data: all 104 contexts of the mutation rate Table; c is non-CpG only. b: the SD of μ from
the Poisson count of seen SNVs; grey band: the per-context scatter against the exomes
(13–19%, [Fig. 4c](#fig4)). c: μ from each group's own 1,000-genome downsample over μ from
the global one; last column: each context's share observed at 1,000 exomes over the trend
in μ, the per-context error at the same sample size. d: dashed, proportional to the 1,000,
fit on the 20 least mutable contexts.*

- **a:** μ spans 12.5-fold over the 92 non-CpG contexts (0.09–1.14 × 10⁻⁸) and runs to
  14.1 × 10⁻⁸ at the most methylated CpG transitions.
- **b: μ isn't noisy.** Even the rarest context has 5,290 SNVs seen (the median 171,511),
  so counting moves μ by an SD of at most 1.4% (median 0.24%), against a per-context
  scatter of 13–19%. The error is μ measuring something slightly different from the rate
  at coding sites, not noise.
- **c: which 1,000 genomes matters, but much less than the per-context error.** The SD
  per context is 1.5% for the African / African American group (afr), 0.9% admixed
  American (amr), 3.5% East Asian (eas), 1.8% non-Finnish European (nfe) and 1.9% South
  Asian (sas), against 19% for the exomes. As variance that is 3.4% of the per-context
  error for eas and 0.2–1.0% for the others. Single contexts move by up to 10% (eas, nfe),
  and eas shifts whole types by 3–5% (A>T +5%, C>T −3%, C>G −3%).
- **No group's μ is meaningfully closer to the exomes.** The shifts don't line up with the
  per-context error (r = −0.22 to 0.19), and the scatter in all exomes is 12.6–13.6% with
  any group's μ, against 12.8% with the global one.
- **Overall:** for the scatter across all contexts, the choice of genomes matters little;
  for single contexts and types it can move μ by 3–10%. That matters most for anything
  that rests on a few contexts, and the least mutable 5% is exactly that: 9 contexts, 79%
  of their sites A>T. Even so, the ancestry μs barely move the 5% test; all-genome and
  DNM-rescaled μ move it more (Section 6).
- **d: why 1,000 genomes.** In all 76,156 genomes the most mutable sites saturate (CpG
  transitions up to 93% seen), so the share stops tracking the rate. Outside CpG, μ from
  all genomes differs from μ from the 1,000 by an SD of 6% per context, and it fits the
  exomes better: per-context scatter 10.7% instead of 12.8% in all exomes (30% less
  variance), and 17.6% instead of 19.2% at 1,000 exomes (16% less), where the exomes'
  saturation plays no part. So part of the scatter comes from measuring μ at 1,000
  samples, but most doesn't.

## 1. The per-variant ppo is the plateau line

<a id="fig3"></a>

![Per-variant ppo against mu, against the share observed, their ratio and the sites per context, with the least mutable 5% ringed](figures/fig3_ppo.png)

*Data: a, b: the per-variant Table's `predicted_proportion_observed` for the MANE Select
synonymous sites of 917 autosomal transcripts (1,240,708 sites), one point per context.
c–e: the same ppo against the v4.1.3 plateau training sites (high-coverage autosomal
synonymous sites, 19.7 million), 100 contexts (ACT C>A, with 2 sites, has no per-variant
row). Rings: the least mutable 5% of training sites, ranked by μ across CpG and non-CpG as
in D(−μ); the thin ring is TAG A>C, 24% of whose sites fall inside the cutoff. Bars in d:
95% Poisson intervals.*

- **a, b:** ppo is the released line at the context's μ (0.031 + 0.437 μ outside CpG,
  0.597 + 0.033 μ at CpG transitions, μ in units of 10⁻⁸), with no spread within a
  context. Three methylation-2 CpG contexts get ppo above 1 (1.01, 1.01, 1.06).
- **c, d:** pooled, ppo is right (O/E 1.03 outside CpG, 0.99 at CpG), but context by
  context the ratio runs from 0.57 (TAA A>T) to 1.44 (TCT C>G), with intervals mostly
  smaller than the points.
- **Least mutable 5%:** nine contexts, all A>T or A>C. Pooled they come to 0.83, so
  D(−μ) = 1 − 0.83 / 1.02 = 0.18.
- **e:** the outlying contexts aren't small: the ringed ones have 27,000–262,000 sites
  each. The line is fit without weights, so a 23,000-site context counts as much as a
  657,000-site one.

## 2. Is it the 1,000-sample size?

The training Table stores each context's observed count at every global downsampling of
the v4.1 exomes. At 1,000 exomes, μ's own sample size, saturation hasn't started, so a
mismatch with μ that is already there can't come from the plateau model's shape.

<a id="fig4"></a>

![Variance split of the per-context scatter, 1,000 exomes against all exomes, and the scatter and its correlation by sample size](figures/fig4_sample_size.png)

*Data: the 88 non-CpG contexts of the training sites with at least 100 sites. Trend in μ:
fit separately at each sample size, unweighted. "Beyond noise" and "noise removed" take
off the binomial variance (1 / observed). Intervals: 95% bootstrap over contexts (1,000
resamples). b: horizontal bars are 95% Poisson intervals at 1,000 exomes.*

- **a:** the variance of log(observed / ppo) across contexts (SD 0.153) splits into the
  trend in μ (31%, 95% interval 20–46%), per-context error already present at 1,000
  exomes (58%, 42–73%), per-context error that isn't (10%, 0–18%), and noise (0.4%).
  "Already present" is the full data's per-context variance times the squared correlation
  in b. With substitution type fit first, the trend explains 9%, not 31%: A>T and A>C sit
  at the low end of μ, so the data can't fully separate type from μ.
- **b:** contexts that sit high or low at 1,000 exomes sit high or low in all exomes
  (r = 0.92). The slope, noise removed, is 0.62: a context's error moves its share
  observed less in the full data. The curve's saturation alone predicts 0.89 on average
  and 0.97 at the least mutable contexts, so it explains only part of that.
- **c:** the per-context SD around the trend is 19% at 1,000 exomes and falls steadily to
  13% in all exomes. Saturation doesn't create the scatter; it shrinks it a little.
- **d:** from 10,000 exomes on, the correlation with the full data is 0.96 or more. (At
  500 exomes, where noise is heavy, the noise-corrected correlation can pass 1.)
- **Whole types:** from the same data, substitution types account for 25% of the
  per-context variance at 1,000 exomes and 23% in all exomes; the rest is between
  contexts of the same type.
- **Proportional at small n:** the log-log slope of share on μ is 1.05 at 500–2,000
  exomes and 0.88 in all exomes. μ is measured where share is proportional to the rate.

<a id="fig5"></a>

![D(-mu) by exome sample size under a fit proportional to mu, the straight line and the saturating curve](figures/fig5_d_by_sample_size.png)

*Data: all 101 training contexts, the least mutable 5% as in Fig. 3. Each fit is redone at
each sample size, separately for CpG transitions and the rest: share proportional to μ,
the line (unweighted least squares, as in the pipeline), and the curve (binomial
likelihood). Bars: 95% intervals from 200 Poisson resamples of the observed counts,
refitting each time; they leave out the uncertainty from which contexts there are, about
±0.07 more (Fig. 11b). Points are spread sideways to keep them apart.*

- **Up to 10,000 exomes,** D(−μ) is 0.05–0.08 for a share proportional to μ and for the
  curve (intervals above 0 from 2,000 exomes), and −0.03 to 0.04 for the line, whose
  intercept takes up part of it. That is the least mutable contexts' own rate error,
  mostly A>T, which sits about 4% below the trend at 1,000 exomes.
- **With more samples,** the line's D(−μ) climbs to 0.18 and a share proportional to μ
  falls to −0.20, both from saturation. The curve stays at 0.01–0.03, so nearly all of the
  line's 0.18 is its shape.
- **The curve's 0.02 isn't the rate error compressed.** These contexts are about 6%
  observed, where saturation barely acts, and A>T's deviation from the trend doesn't
  shrink (0.96 at 1,000 exomes, 0.94 in all exomes). The 0.02 is what the refit curve
  leaves at the low end, partly by cancelling A>T against A>C (Section 6c).

## 3. Is μ off, or the exome data?

If the exome scatter came from the exomes (calling, coverage or selection on synonymous
sites), mutation rates measured another way would side with μ. For C>A they don't.

<a id="fig6"></a>

![Exomes, DNMs and Roulette against mu by substitution type, and Roulette against the exomes per context](figures/fig6_rates.png)

*Data: the 88 non-CpG contexts. Each source's rate relative to μ, scaled so its total over
these contexts is 1. Exomes: observed at 1,000 exomes over possible × μ (high-coverage
training sites). DNMs: the Satterstrom 2026 synonymous SNV DNMs of an autism (ASD) and a
developmental disorder (DDD) cohort on the autosomes (4,712 DDD and 9,089 ASD at these
contexts, counts per type under the labels), over all-coverage training sites × μ.
Roulette: its mean rate over its high-quality synonymous sites ([Seplyarskiy et al.
2023](https://doi.org/10.1038/s41588-023-01562-0), v5.2), over μ. Bars: 95% Poisson
intervals; Roulette has none (a mean over 20 million sites). a: ASD A>C (2.08) is off the
top, marked with an arrow. b: vertical bars are the exomes' intervals; dashed: equal.*

- **a, C>A:** the DDD DNMs agree with the exomes (0.81 against 0.79), and so does ASD
  (0.74). The DNMs have nothing to do with gnomAD or its calling, so μ overstates C>A at
  coding sites by about 20%.
- **a, A>T:** DDD 0.88 and ASD 0.90 point the same way as the exomes (0.90), but their
  intervals include 1, and Roulette puts A>T at 1.00.
- **a, A>G and C>G are where the exomes and DDD differ:** for A>G the DNMs (1.00) and
  Roulette (1.00) side with μ against the exomes (1.06); for C>G the DDD DNMs (1.23) sit
  above the exomes (1.07) and Roulette (1.12).
- **a, ASD A>C:** 2.08, against 1.07 in DDD and 1.02 in the exomes. A>C is 8.3% of the
  ASD cohort's non-CpG synonymous DNMs and 4.3% of DDD's, which points to calling in the
  ASD set.
- **b:** Roulette's mean rate over exonic sites, which adds wider sequence context and a
  regional rate to the trinucleotide, follows the exomes' per-context errors (r = 0.78 with
  the exomes' noise removed, 0.79 within substitution types; slope 1.13). It picks up the
  C>A deficit (0.86) and the C>G excess (1.12), but not A>T (1.00).

<details>
<summary>Click to expand: the numbers by substitution type</summary>

| Type | Contexts | Sites | Exomes, 1,000 | DDD DNMs (n) | ASD DNMs (n) | Roulette |
|---|---|---|---|---|---|---|
| A>C | 15 | 2,235,438 | 1.02 (0.98–1.06) | 1.07 (0.93–1.23), 202 | 2.08 (1.93–2.23), 758 | 1.08 |
| A>G | 16 | 4,154,763 | 1.06 (1.05–1.08) | 1.00 (0.94–1.05), 1,238 | 0.99 (0.95–1.03), 2,376 | 1.00 |
| A>T | 15 | 2,173,864 | 0.90 (0.86–0.94) | 0.88 (0.74–1.04), 134 | 0.90 (0.80–1.02), 266 | 1.00 |
| C>A | 15 | 2,922,652 | 0.79 (0.77–0.81) | 0.81 (0.73–0.88), 462 | 0.74 (0.69–0.80), 823 | 0.86 |
| C>G | 15 | 2,558,114 | 1.07 (1.04–1.10) | 1.23 (1.13–1.34), 499 | 1.04 (0.97–1.12), 814 | 1.12 |
| C>T | 12 | 5,055,059 | 1.01 (1.00–1.02) | 1.01 (0.97–1.06), 2,177 | 0.98 (0.95–1.01), 4,052 | 1.01 |

Sites: high-coverage training sites. Substitution names put the reference on A or C (A>T
includes T>A, and so on).

</details>

## 4. Does the calibration lean too hard on μ?

The plateau model gives each context an expected share f(μ), with two parameters per group
(CpG transitions, everything else) and nothing per context, so it takes every difference
in μ as exact. Fig. 3 showed there is no per-context term, Fig. 6 that μ, not the exomes,
is off for C>A. Two further points: how far μ's order of contexts can be trusted, and
what the per-context error does to genes and small sets.

### μ's per-context error is small against its range, large against close neighbours

<a id="fig7"></a>

![Share observed against mu at 1,000 and all exomes, and the share of context pairs in the wrong order by how far apart mu puts them](figures/fig7_order.png)

*Data: the 88 non-CpG contexts of Fig. 4. a: variance explained is 1 minus the variance
around the trend in μ over the variance of log share, both less the binomial variance,
with 95% bootstrap intervals (1,000 resamples). b: for every pair of contexts, whether
their share observed is in the opposite order to their μ, binned by the ratio of their μ
(pairs per bin under the labels). Bars: 95% bootstrap over contexts (200 resamples). Open
markers: counts drawn from a smooth trend in μ (Poisson, 200 draws), as if μ were exactly
right. Dashed: the trend plus an independent 13% error per context.*

- **a:** μ spans 12.5-fold over these contexts and explains 94% (90–97%) of the variance
  of log share observed at 1,000 exomes and 96% (94–98%) in all exomes.
- **b:** contexts more than 1.5× apart in μ are almost never in the wrong order (1.3% of
  pairs 1.5–2× apart, none further apart). Contexts within 10% of each other are in the
  wrong order 35% of the time in all exomes, where noise alone gives 5%; within 10–25%,
  23% against 0%; within 25–50%, 7% against 0%. 50% would mean μ says nothing about their
  order.
- **That is what a 13% error per context predicts** (41%, 22%, 7% and 0.6% by bin), so
  this is Fig. 4c seen another way: μ gets the order right when contexts are far apart,
  and every context carries the same error whatever its neighbours.
- **At 1,000 exomes** noise alone already puts 29% of the closest pairs in the wrong
  order, so all exomes are the cleaner test.

<details>
<summary>Click to expand: the same per-context scatter in every release (mu calibration report, Fig. 2)</summary>

<a id="mc-fig2"></a>

![From the mu calibration report: synonymous O/E of every mutation context against its mutation rate, in v2.1.1, v4.1.1 and v4.1.3](../mu_calibration/figures/fig2_contexts_by_mu.png)

*From the mu calibration report ([its Fig. 2](../mu_calibration/report.md#3-on-synonymous-sites-in-every-release)):
each release's plateau model on the high-coverage synonymous training sites it was fit on,
one point per context with at least 1,000 possible sites, sized by sites, with 95% Poisson
intervals; O/E relative to the total. Its colours are its own: transversion, non-CpG
transition and CpG, not the substitution types used here.*

- The per-context scatter is there in every release, v2.1.1 included, with a similar
  pattern: it isn't specific to the v4 exomes.

</details>

**Errors in μ scatter around the fit, or tilt it.** Errors that have nothing to do with μ
scatter around the line or curve; errors shared by the types at the bottom of μ (A>T,
A>C) tilt it. That is why the trend's share of the variance is 9–31%, depending on whether
substitution type is allowed for (Fig. 4a).

<details>
<summary>Click to expand: the calibration trend along μ under the lines and the curves (mu calibration report, Fig. 6)</summary>

<a id="mc-fig6"></a>

![From the mu calibration report: each context's synonymous O/E along the ranking by mutation rate, with what mu alone predicts, under the lines and the curves](../mu_calibration/figures/fig6_calibration.png)

*From the mu calibration report ([its Fig. 6](../mu_calibration/report.md#6-why-only-the-first-5-a-continuous-view)):
v4.1.3 training sites, all 101 contexts, sized by sites and coloured by substitution type.
a, b: x is the percentile of sites ranked by μ; c, d: μ on a log scale. Line: O/E of all
sites near each point of the ranking. a, c: released lines; b, d: saturating curves.*

- Under the curves (b, d) the trend stays around 1, so μ alone predicts little, but the
  contexts still scatter around it: SD 0.088, against 0.110 under the lines (the mu
  calibration report's variance table).

</details>

### Genes average it out; small sets don't

<a id="fig8"></a>

![Error in a set's expected count against the number of contexts it spans, and held-out context O/E spread by model for synonymous, missense and pLoF](figures/fig8_sets_missense.png)

*Data: a: each non-CpG context's error is its per-context error in all exomes (Fig. 4),
scaled so the expected-weighted mean is 1; a set's error is the expected-weighted mean
over its contexts, minus 1. 4,000 random sets of each size. Lines: the SD of the change in
each gene's expected count when per-context levels are put on top of the curves (mu
calibration report, unflagged MANE Select genes). b: the mu calibration report's held-out
test ([What neither model fixes](../mu_calibration/report.md#what-neither-model-fixes-and-whether-fixing-it-would-overfit)):
each model fit on synonymous sites in one half (filled: a random half of the genes; open:
odd against even chromosomes), context O/E spread scored on the other; per-context levels
shrunk by 300 expected variants; parameters in brackets.*

- **a:** a set of variants in one context carries a 12% error in its expected count (RMS),
  5 contexts 5%, 10 contexts 3.4%, 40 contexts 1.2%. Genes span most contexts in similar
  proportions, so per-context corrections move them by an SD of only 0.6% (synonymous),
  0.5% (missense) and 1.2% (pLoF), against a median Poisson SD of each gene's own count of
  6.9%, 4.3% and 14.7%.
- **Real small sets can be worse than random ones:** a set drawn from one substitution
  type shares that type's offset (C>A about −20%, Fig. 6a) rather than averaging it out.
- **b: the synonymous offsets don't carry over to missense.** On synonymous sites one line
  per type takes the held-out spread from 0.088 (curves) to 0.071, and per-context levels
  to 0.009 (0.015 with the chromosome split). On missense the spread stays at 0.089–0.096
  under every model after the lines, and pLoF only falls from 0.194 to 0.172. Both splits
  agree.
- **So either part of each offset is specific to synonymous sites, or missense has its
  own per-context pattern** (selection differs by context). A per-type rate error such as
  C>A's should carry over to missense, and here it doesn't seem to. Until a correction
  from an independent rate (such as the DNM type ratios) has been tried on missense, "μ
  misstates the rate at coding sites" is shown for synonymous sites only.

<details>
<summary>Click to expand: the offsets are real on missense too (mu calibration report, Fig. 16)</summary>

<a id="mc-fig16"></a>

![From the mu calibration report: context O/E with gene-bootstrap intervals, the spread of per-gene O/E within each context, and overdispersion by context](../mu_calibration/figures/fig16_variance.png)

*From the mu calibration report ([its Fig. 16](../mu_calibration/report.md#what-neither-model-fixes-and-whether-fixing-it-would-overfit)):
high-coverage sites. a–c: context O/E under the released lines with 95% intervals from
resampling genes; d–f: the 10th–90th percentile of per-gene O/E within each context, next
to binomial sampling alone (grey); g–i: per-gene variance within each context over the
binomial variance.*

- **a, b:** the per-context offsets are as large on missense as on synonymous sites, with
  tight intervals, so they're real. **c:** many pLoF contexts are too sparse to tell.

</details>

## 5. Why the 5% test matters when the least mutable contexts aren't further off

In share observed, the least mutable 5% sit only 0.011 below the line, a third of the
typical miss ([Fig. 10a](#fig10)), and no model should put every context on its line: that
would be overfitting. So why does a test on them weigh so much? Because it asks a
different question: not whether each context is on the line, but whether the misses line
up with μ.

<a id="fig9"></a>

![Illustration with made-up contexts: scatter around the right shape passes the 5% test, no scatter around the wrong shape fails it](figures/fig9_scatter_vs_trend.png)

*An illustration with made-up data: 180 contexts with μ spread evenly on a log scale over
the real non-CpG range and equal sites each, so the least mutable 5% is 9 contexts, as in
the real data. The true share follows the curve fit to the real v4.1.3 data. a, c: each
context's share is the truth times a random ±12% (log-normal SD 0.12, about the real
per-context error); the model is the true curve. b, d: every context is exactly on the
truth; the model is the straight line fit to them as in the pipeline (unweighted). Spread
of D(−μ) over 1,000 redraws of a's scatter. Every number in the panels is made up.*

- **a, c: big misses, no trend.** Made-up contexts miss the model by 0.030 in share
  (RMS), three times more than in b, but in every direction at every μ. The least mutable
  5% pool to D(−μ) near 0, and over redraws it stays within ±0.08. The test passes.
- **b, d: small misses, all the same way.** Contexts miss the line by only 0.011 in share
  (0.014 for the least mutable 5%), but the line is the wrong shape, so the least mutable
  contexts are all below it. As a ratio that small gap is 17–20%, in every redraw:
  D(−μ) = 0.17. The test fails.
- **So the 5% test isn't asking for every point on the line.** Scatter that has nothing to
  do with μ passes it; a model of the wrong shape fails it, however close its points look.

<a id="fig10"></a>

![The real contexts: miss in share and in O/E, the least mutable 5% against random 5% sets of sites, and held-out D(-mu) by model](figures/fig10_why_5pct.png)

*Data: the v4.1.3 training sites, contexts with more than 100 sites, the least mutable 5%
ringed. a, b: the released line's miss for each context, as a difference in share
observed and as a ratio. c: O/E of the least mutable 5% of sites, relative to all sites
(vertical lines), against 10,000 random sets of contexts that also cover 5% of sites
(contexts drawn in random order until 5% of sites, the last one in part), under the line
(solid) and the curve (dashed). d: the mu calibration report's held-out test, as in
Fig. 8b, scored as D(−μ).*

- **a, b: a small miss in share is a large one in O/E.** The least mutable 5% sit 0.011
  below the line in share, a third of the typical miss (SD 0.030). But their shares are
  only about 0.06, so relative to all sites they are 18% low (O/E 0.83 against 1.02),
  against a per-context SD of 14% in O/E. The line is fit to the share without weights, so
  it trades small absolute misses at the low end for better fits higher up; O/E, LOEUF and
  every enrichment are ratios.
- **c: random 5% sets vary, but not that much.** A random 5% of sites lands within
  0.88–1.11 of all sites under the line (95% of sets; this includes the line's own trend)
  and 0.90–1.08 under the curve (the per-context scatter alone). Under the line the least
  mutable 5% (0.82) are lower than all but 0.1% of them: the misses line up with μ. Under
  the curve they are 0.98, in the middle.
- **The random sets are lumpier than the real one:** they span 3.3 contexts on average
  (counted as 1 / Σw², w the share of expected), against 6.6 for the least mutable 5%, so
  their band is somewhat too wide, and the line's result holds against a narrower one too.
- **d: the trend is fixed with no extra parameters; more parameters don't carry over.**
  The curve has the same four parameters as the lines and takes held-out D(−μ) from 0.18
  to 0.02 on synonymous and from 0.20 to 0.04 on missense. Fourteen or about 104
  parameters fit synonymous sites further (0.01 and 0.00) but don't improve missense
  (0.04–0.05) or pLoF (0.16–0.17 under every model but the lines' 0.33, so something other
  than the plateau shape is behind pLoF's). Both splits agree to within 0.002.
- **Why a trend matters more than scatter.** Per-context scatter averages out over any set
  that mixes many contexts (Fig. 8a). A trend with μ doesn't: it biases every comparison
  between sets that differ in μ, whatever their size, and any set chosen by something
  that correlates with substitution type, CpG content or base composition differs in μ. A
  random-looking ±13% per context is what we should expect and carry as uncertainty; a
  systematic 18% at one end of μ is a calibration error.
- **How much it matters in practice:** little for gene-level constraint (genes mix
  contexts) and for how the Genetics Gym methods rank, as the
  [mu calibration report](../mu_calibration/report.md#7-how-much-it-matters-and-when)
  found; more for small sets at either end of μ. The fix is cheap, which is the main reason
  to make it.

## 6. Why the least mutable 5% is a fragile test

Section 5 says why a trend with μ matters. This section asks whether the least mutable 5%
of sites is a good place to look for one. It is a small, unusual slice: 9 contexts from two
substitution types, picked by the part of μ we trust least.

<a id="fig11"></a>

![Which contexts are in the least mutable 5% under each definition of mu, D(-mu) under each, the curve passing by cancellation, and D(-mu) at other cutoffs](figures/fig11_fragile.png)

*Data: the v4.1.3 training sites, all 101 contexts. Definitions of μ: the global
1,000-genome downsample (the released μ); each genetic ancestry group's own 1,000; all
76,156 genomes; and the global μ rescaled per substitution type by the DDD DNM ratios of
Fig. 6a ("DNM"). a: each context that falls in the least mutable 5% under any definition,
shaded by how much of it falls inside (light: only part); the last column ranks by the
exomes' own rate (the exome-implied μ, Section 2) rather than by any μ. b, d: D(−μ) with
the line and curve refit under each definition, with intervals from resampling the 101
contexts (200 times); grey: 95% of random sets of contexts covering the same share of
sites under the line; dashed: the same under the curve. c: each of the 9 contexts' O/E
under the line (open) and the curve (filled), relative to all sites, with 95% Poisson
intervals.*

- **a: the set is 9 contexts of two types, and which 9 depends on μ's weakest part.** The 9
  contexts' μ are all within 22% of each other (0.091–0.111 × 10⁻⁸), the range where μ puts
  a quarter to a third of context pairs in the wrong order ([Fig. 7b](#fig7)). The
  ancestry groups keep the same set (nfe drops one context), all genomes swap one, and the
  DNM-rescaled μ drops all four A>C contexts. Ranked by the exomes' own rate, a third of
  the set changes (not a fairer test, since it ranks by the outcome, but a measure of how
  much the set rests on μ): GAC, GAT and TAC A>C leave, and TAA A>T and AAC A>T and A>C,
  among the most depleted contexts of all (O/E 0.57–0.68 under the line), come in.
- **b: it catches the line, and nothing smaller.** Under the released and ancestry μs the
  line's D(−μ) is 0.18–0.19, above the 0.13 that random 5% sets reach under the line; with
  all-genome or DNM-rescaled μ its 0.13–0.14 sits at the edge of that band. Under the
  curve D(−μ) ranges from −0.03 (DNM-rescaled) to 0.05 (all genomes), its intervals span
  about ±0.07, and random 5% sets already give −0.08 to 0.11. A D(−μ) under about 0.1
  can't be told apart from picking 5% of sites at random.
- **c: the curve's pass is two errors cancelling.** Under the curve the A>T contexts (79%
  of the sites) sit at 0.96 and the A>C contexts at 1.08, which pool to 0.98. Context by
  context the curve still runs from 0.79 (AAA A>T) to 1.11, with intervals much narrower
  than that. A D(−μ) near 0 doesn't mean the least mutable contexts are right: the exomes
  put A>T at 0.90 of μ, and the DNMs are consistent with that but can't confirm it
  (Fig. 6a).
- **d: the answer depends on where the cutoff falls.** The line's D(−μ) is 0.21 at 1%,
  0.18 at 5%, 0.16 at 10%, 0.10 at 20% and 0.03 at 50%. Its context-resampling intervals
  are clear of 0 from 1% to 20%, and it is above the line's own random-set band from 2% to
  50% (at 1%, a slice of a single context, CAA A>T, it is level with the band's edge). The
  curve stays near 0.02 at every cutoff, inside both bands, with every interval spanning
  0.
- **So it is a blunt instrument.** It is good for one thing: flagging a large systematic
  shape error, which it does for the released line under every definition of μ (two only
  at the edge) and at cutoffs from 2% to 20%. It is a poor way to fine-tune a model, to choose between two good
  models, or to judge μ at the low end, because its answer rests on a handful of contexts
  whose membership, μ and O/E are each uncertain at the ±0.1 level.
- **Better checks** look at the whole range at once: the calibration trend along μ
  ([mu calibration Fig. 6](#mc-fig6)), O/E by substitution type ([Fig. 6a](#fig6)), and
  per-context scatter with uncertainty from resampling contexts ([Fig. 10c](#fig10)), with
  DNMs as an independent check on μ itself. For Genetics Gym, a benchmark D for any 5% of
  variants inherits the same ±0.1 floor from per-context scatter whenever those variants
  sit in few contexts.

## What it means

- **Two problems, two fixes.** The line's shape gives almost all of D(−μ) and up to a
  third of the per-context variance; the curve fixes that part. Most of the rest is μ not
  matching the mutation rate at coding synonymous sites. About a quarter of that is shared
  by whole substitution types (C>A about −20%); the rest differs between contexts of the
  same type. No plateau shape can fix either. A per-type correction would fix only the
  first; per-context rates such as Roulette's, which follow the exomes context by context
  (r = 0.78), would be needed for the rest.
- **Where μ's error comes from** isn't settled here. μ is measured on non-coding genome
  sites, so the candidates are differences in wider sequence context and regional rate
  between exons and introns (Roulette's exonic means catch part of it), genome calling
  artifacts at AC ≤ 5 (C>A is a common artifact type), and the 1,000-genome sample (μ from
  all genomes cuts the variance by 16–30%, Fig. 2d). The DNMs show the exomes are right
  about C>A.
- **Options, untested:** calibrate μ per substitution type against coding sites (for
  example with DNMs), measure μ on coding or near-coding sites, or use per-variant rates
  such as Roulette's (the [rr report](../rr_syn_dnm_followup.md#per-variant-rates-roulette-and-how-the-pipeline-uses-it)
  has a first try). Each moves missense and pLoF expected counts too, and the held-out
  test (Fig. 8b) shows that synonymous offsets don't carry over to missense, so each needs
  a missense check before it is used.

## How this was made

- **Data:**
  - μ and its genome counts: the rows of the v4.1.3 mutation rate Table,
    `gs://gnomad/v4.1.3/constraint_final_fixes/mutation_rate/gnomad.v4.1.3.mutation_rate.ht`
    (the team's production bucket; the same μ as the released v4.1.1), flattened into
    `data/mutation_rate_by_context.tsv` (possible SNVs, and seen SNVs and μ for all
    genomes, the global 1,000-genome downsample and each genetic ancestry group's).
  - Training sites: `../mu_calibration/data/training_v4.1.3.tsv.bgz` (the v4.1.3 training
    Table, as in the mu calibration report). Its `observed_variants` arrays follow the
    Table's `exomes_freq_meta`: the full exomes, five genetic ancestry groups, then the
    global downsamplings from 10 to 556,006 exomes. Observed variants are those with
    AF ≤ 0.1% in the full exomes.
  - ppo: the per-variant exports of `../syn_outliers/scripts/per_variant_breakdown.py`
    (v4.1.3 per-variant expected Table), summarised in `data/ppo_by_context.tsv`.
  - DNMs: the Satterstrom 2026 ASD and DDD SNV and indel files used for rr training
    ([`get_dnm_paths`](https://github.com/broadinstitute/gnomad-constraint/blob/18edb246f16f4c6ec524f34ddd1f1d4e7320fb1b/gnomad_constraint/resources/resource_utils.py#L565-L579)),
    synonymous SNVs on the autosomes, counted per context and cohort on Dataproc by
    `scripts/export_dnm_by_context.py` into `data/dnm_by_context.tsv` (21,333 DNMs, none
    failing the reference check). The files hold sample-level data, so they are only read
    on the cluster, and only per-context counts are kept.
  - Roulette: its published high-quality synonymous variants, summarised in
    `data/roulette_by_context.tsv`.
  - Contexts for the DNMs and Roulette from the hg38 reference, strand-collapsed to an A
    or C reference as in the training Table.
  - The curve's a and b: `../v413_comparison/data/saturating_curve_v4.1.3.json`.
  - Fig. 11's "DNM" μ: the global μ times the DDD DNM ratio of its substitution type
    (Fig. 6a); CpG transitions unchanged. It illustrates a plausible correction, not a
    proposal: the ratios' intervals are wide.
- **Scope:** autosomes, synonymous sites, full-cohort (adj) counts. Figs. 4, 6, 7 and 8a
  are non-CpG only: CpG transitions saturate by 10,000 exomes, and the DNMs have no
  methylation level.
- **Gene-level and held-out numbers (Figs. 8 and 10d):** read from the mu calibration
  report's `../mu_calibration/figures/numbers_gene_level.json`. The figures labelled "from
  the mu calibration report" are that report's, shown here unchanged.
- **Code:** `scripts/mu_definition.py` makes Figs. 1–11 and `figures/numbers.json`. The
  per-variant exports, Roulette file and reference aren't committed; without them the
  script uses the summaries in `data/`. Figure style:
  `../mu_calibration/scripts/report_style.py`.
