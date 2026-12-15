# Mutation rate and gnomAD obs/exp: the plateau model across releases

> **Archived.** This branch is no longer updated. The current version of this
> report is [`mu_calibration/report.md`](https://github.com/broadinstitute/gnomad-constraint-analysis/blob/main/mu_calibration/report.md) in the private
> [gnomad-constraint-analysis](https://github.com/broadinstitute/gnomad-constraint-analysis) repo, with the other constraint analyses.

How well do gnomAD's expected counts hold up when variants are ranked by mutation rate
alone? A follow-up to the Genetics Gym note (Jeremy Guez, 30 Nov 2026), comparing the v2.1.1, v4.1.1 and v4.1.3 plateau models, and
building on the plateau-model comparison in the
[rr report](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/rr_syn_dnm_followup.md#questions-from-the-slack-thread-answered)
("Why does synonymous obs/exp sit a little above 1 under every rr?") (2026-12-01).

The note's −μ check turns the Genetics Gym benchmark into a useful test of the mutation
model, and the problem it finds is real. This report looks at where it comes from, how
large it is, and what would fix it.

## Summary

- **The condition.** For Genetics Gym:

  > "I would ideally need a model that holds the condition above (mu not being able to
  > predict gnomAD obs/exp better than random)"

  Concretely: rank variants by mutation rate alone, take the first 5%, and their O/E should
  match the O/E of all variants, as it would for a random 5%. Section 1 spells out what
  that means on synonymous and on missense variants.
- **What the 5% test shows:** the least mutable 5% of sites, 8–9 transversion contexts,
  have about 18% fewer synonymous variants than the v4 plateau models expect (O/E 0.82),
  and 12% fewer under v2.1.1. That is a calibration error at the low end of the mutation
  rate range, present in every release.
- **It is a tail effect rather than a general one.** Across the whole ranking by μ, cumulative observed and expected counts never differ by more than
  1.8% of all variants, and a smooth function of μ explains about a quarter of the
  context-level O/E spread in v4 (7% in v2.1.1). Most of the spread between contexts is
  not a function of μ (Section 6).
- **The cause is the shape of the plateau model:** a straight line of share observed
  against μ, one for non-CpG sites and one for CpG sites, while the real share bends as
  sites saturate. v4 has about six times as many exomes, so it bends more. For non-CpG
  sites the line is too high at the least mutable end; for CpG sites in v4 it passes 1,
  predicting up to 106% of the most methylated sites observed.
- **When it matters:** for small sets of variants concentrated at either end of the
  mutation rate range or on one mutation type, and for comparisons between such sets.
  It matters little for gene-level constraint (each gene mixes many contexts) and for how
  the 18 Genetics Gym methods rank.
- **A simple fix exists:** keep the same two groups but fit a saturating curve,
  1 − exp(−(a + b·μ)), instead of each straight line. On the same synonymous sites it
  takes D(−μ) from 0.18 to 0.02 and D(+μ) from 0.07 to 0.03, and keeps every prediction
  below 1. Run through the full pipeline earlier, it put synonymous obs/exp at 1.000 and
  moved pLoF and missense by less than 1% relative to synonymous (Section 8). This
  doesn't need the full one-model refit.
- **Both the line and the curve are rough per context, and that part is real.** After the
  curve, context O/E still spreads by about ±9% on synonymous sites, mostly between
  contexts of the same substitution type. These offsets replicate between halves of the
  genes (correlation 0.996), and per-context levels fit on one half remove them on the
  other without overfitting, but they don't carry over to missense. Per gene, any of these
  changes moves expected counts by about 1% or less, well below each gene's own noise
  (Section 8).
- **For Genetics Gym now,** the missense stratification step from the note meets the
  condition with any model, including the current one. The next gnomAD release keeps the
  straight lines; the saturating curve is a candidate for after it.

---

## 1. What the condition means

<a id="fig0"></a>

![Graphical abstract: the benchmark, the check with no biology, why it fails, and a fix](figures/fig0_abstract.png)

*a: illustration (made-up numbers). b: the least mutable 5% of synonymous sites under the
v4.1.3 plateau model (Section 3), and the missense result from the note. c: schematic, not
data (Section 4 shows the real points). d: D(−μ) on synonymous sites for each release's
plateau model and for a saturating curve fit to the same v4.1.3 sites (Sections 3 and 8).*

- **a. The benchmark** scores a predictor by how depleted its top 5% of missense variants
  are in gnomAD: **D = 1 − (O/E of the top 5%) / (O/E of all variants)**. A random 5% has
  D ≈ 0; a good predictor has D well above 0.
- **b. The condition** asks that a ranking by mutation rate μ alone, which knows nothing
  about biology, also has D ≈ 0, in both directions: least mutable first (−μ) and most
  mutable first (+μ). If it doesn't, a predictor can gain or lose D just by favouring
  hard- or easy-to-mutate sites.
- **c. Why it fails:** expected counts come from a straight line that is too high at the
  least mutable end, so those sites look depleted.
- **d. It fails in every release**, v2.1.1 included; a saturating curve fit to the same
  sites nearly removes it.

What exactly the condition requires depends on the variants:

- **On synonymous variants** it is purely a calibration test. With no selection, O/E
  should be about 1 at every mutation rate, so D(−μ) and D(+μ) should both be about 0.
  The full version of the condition is that O/E is flat across the whole range of μ, not
  just at the two 5% tails (Section 6).
- **On missense variants** it also involves biology. Mutation types differ in how damaging
  their missense changes are: under the context-calibrated model in the note, missense O/E
  is 0.96 for transversions and 1.02–1.06 for transitions, relative to all missense (Fig.
  12b breaks this down: A>T, A>C and C>G are more depleted, C>A is not). The least mutable
  sites are all transversions, so even well-calibrated expected counts give D(−μ) > 0 on
  missense: 0.04–0.06 in the note, and 0.06 on v4.1.3 sites with expected counts
  calibrated per context (Fig. 12a). Meeting the condition exactly on missense means
  setting each mutation context's level from its own missense O/E, which is what the
  stratification step does. As the note says, that also removes the real difference
  between mutation types, which suits a benchmark (no credit for knowing the mutation
  type) but not a constraint metric.
- **"μ" here is the trinucleotide mutation rate.** A stronger version of the condition
  uses finer-scale mutability (μ × Roulette × regional rate), which ranks with D = 0.44
  under the current expected counts and 0.33 after stratification (from the note). Only
  models with per-variant rates bring that close to 0.

---

## 2. The Genetics Gym results

<a id="fig1"></a>

![Genetics Gym results from the note](figures/fig1_jeremy_benchmark.png)

*Data: the Genetics Gym note, sections 4–6; not recomputed here. 69.4 M possible missense rows of MANE Select
transcripts; observed = a rare (AF ≤ 0.001) PASS allele in the non-UKB v4.1 exomes minus
the gnomAD v2 samples (about 231k); 95% intervals clustered on genes (a). "gnomAD
current" is the v4.1.1 plateau and coverage models refit on that cohort.*

- **a. Ranking by −μ scores D = 0.19** under the current models, 0.04 under the one
  cloglog model from the
  [one-model notes](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/notes_one_model_for_expected.md#trying-it-2026-11-05),
  0.06 with per-context offsets added, and 0.00 after the missense stratification with
  any of the three.
- **b. Within AlphaMissense classes**, where predicted damage is held roughly fixed, the
  current models still give 0.15–0.16 in every class, including the likely benign one
  (< 0.1). The other two models give −0.01 to 0.03. So most of the 0.19 is calibration.
- **c. On held-out synonymous sites** the current models give 0.17 genome-wide, the one
  cloglog model 0.005.

<details><summary>Click to expand: the numbers</summary>

| D(−μ) | gnomAD current | One model | One model + context offsets | Missense stratification |
|---|---|---|---|---|
| Missense, genome-wide | 0.191 [0.185, 0.198] | 0.042 [0.034, 0.050] | 0.061 [0.054, 0.069] | 0.000 [−0.008, 0.008] |
| Missense, within genes | 0.197 [0.191, 0.204] | 0.049 [0.041, 0.056] | 0.065 [0.058, 0.073] | 0.004 [−0.004, 0.012] |
| Missense, AM < 0.1 / 0.1–0.34 / 0.34–0.56 / > 0.56 | 0.158 / 0.163 / 0.154 / 0.164 | 0.027 / 0.004 / −0.014 / 0.002 | 0.025 / 0.024 / 0.007 / 0.020 | |
| Synonymous held out, GW / WG | 0.171 / 0.148 | 0.005 / −0.029 | −0.003 / −0.018 | |

</details>

---

## 3. On synonymous sites, in every release

<a id="fig2"></a>

![Synonymous O/E of every mutation context against its mutation rate](figures/fig2_contexts_by_mu.png)

*Data: each release's plateau model applied to the high-coverage synonymous training
sites it was fit on (autosomes; v2.1.1: median depth ≥ 40, 16.1 M possible sites; v4:
exome AN ≥ 90%, 19.7 M possible sites). One point per mutation context (trinucleotide,
ref, alt, methylation level) with ≥ 1,000 possible sites, sized by possible sites, with
95% Poisson intervals. O/E is relative to the total, so 1 = average.*

- **a–c. Transversions at the lowest mutation rates sit below 1 in every release.** The
  shaded band is the least mutable 5% of sites: 8–9 contexts, all transversions.
- The contexts spread widely around 1 in all three releases; v4 differs from v2.1.1
  mainly at the least mutable end.

<a id="fig3"></a>

![O/E by mutation rate, D(−μ), and O/E by mutation class](figures/fig3_summary_by_version.png)

*Data: as Fig. 2, all contexts. Sites ranked by μ and cut into bins by share of possible
sites (a context split by a cut is shared in proportion). 95% Poisson intervals.*

- **a. Low at both ends, high in the middle.** The least mutable 5% are at 0.80–0.89, the
  middle (40–80%) at 1.03–1.08, the most mutable 20% at 0.96–0.99. Meeting the condition
  on synonymous sites means this line is flat at 1.
- **b. D(−μ) on synonymous sites: 0.12 in v2.1.1, 0.20 in v4.1.1 and 0.18 in v4.1.3.**
  The star is the held-out value on the Genetics Gym cohort (0.17).
- **c. Transversions are low and non-CpG transitions high in every release.** v2.1.1's
  transversions are lowest overall (0.92), but its least mutable tail is the mildest.
  This is the substitution-type pattern already shown for v4.1.1 in the
  [rr report](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/rr_syn_dnm_followup.md#questions-from-the-slack-thread-answered) ([figure](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/followup/rr_plateau.png), panel d: A>T and A>C groups low, C>G and A>G high),
  where one line per substitution type narrowed the context spread the most.

<details><summary>Click to expand: the numbers</summary>

| Synonymous O/E (relative) | v2.1.1 | v4.1.1 | v4.1.3 |
|---|---|---|---|
| Least mutable 5% | 0.885 | 0.796 | 0.817 |
| 5–20% | 0.960 | 0.911 | 0.928 |
| 20–40% | 0.907 | 0.947 | 0.957 |
| 40–60% | 1.029 | 1.075 | 1.077 |
| 60–80% | 1.058 | 1.065 | 1.062 |
| Most mutable 20% | 0.987 | 0.964 | 0.959 |
| **D(−μ)** [95% CI] | **0.115** [0.103, 0.128] | **0.204** [0.198, 0.211] | **0.183** [0.177, 0.190] |
| D(+μ), most mutable 5% | 0.004 | 0.067 | 0.072 |
| Transversion / non-CpG transition / CpG | 0.920 / 1.024 / 1.028 | 0.945 / 1.030 / 0.972 | 0.953 / 1.027 / 0.968 |
| SD of O/E across contexts (expected-weighted) | 0.112 | 0.112 | 0.111 |
| Sites in contexts more than 10% off | 45% | 45% | 44% |
| Total O/E (before making it relative) | 1.022 | 1.016 | 1.021 |

These are in sample: each model on the sites it was fit on. The note's synonymous numbers
are held out by chromosome on its own cohort.

</details>

---

## 4. Why: a straight line through a curve that bends

<a id="fig4"></a>

![The non-CpG plateau line against a saturating curve](figures/fig4_plateau_lines.png)

*Data: the non-CpG contexts of Fig. 2 (≥ 1,000 possible sites), share of possible sites
observed with 95% Wilson intervals. Black: the released plateau line. Dashed: a saturating
curve 1 − exp(−(a + b·μ)) fit to the same group by binomial likelihood (Section 8).*

- The plateau model fits **one straight line of share observed on μ for all non-CpG
  sites** and another for CpG sites, unweighted, one point per context
  ([`build_plateau_models`](https://github.com/broadinstitute/gnomad_methods/blob/b4399df78447a53325d868b34addd7ecbe349cfb/gnomad/utils/constraint/models.py#L315-L387),
  at the commit gnomad-constraint pins).
- **The points bend**: the more mutable a site, the more likely it already has a variant,
  so the share observed grows more slowly than μ. A straight line through a bend lies
  above it at both ends and below it in the middle, the shape of Fig. 3a.
- **a. v2.1.1 barely bends**: at most 23% of non-CpG sites are observed, and the line's
  intercept, 0.006, is 23% of the expected count of the least mutable 5%.
- **b. v4.1.3 bends more**, with about six times as many exomes: up to 46% observed, and
  an intercept of 0.031, 42% of the expected count of the least mutable 5%. The
  saturating curve starts near 0 and follows the bend.
- **Raised before:** the [one-model notes](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/notes_one_model_for_expected.md#the-costs-we-keep-running-into) list "shape is assumed, not fit" among
  the costs of the current stack, and the [rr report](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/rr_syn_dnm_followup.md#questions-from-the-slack-thread-answered) ([figure](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/followup/rr_plateau.png), panels a,
  b) shows the saturating curve bending where the straight lines can't.
- Transversions and transitions sit in different parts of the μ range, so the same misfit
  also shows up as a difference between mutation classes (Fig. 3c).

---

## 5. CpG sites: a line that passes 1

<a id="fig5"></a>

![The CpG plateau line in v2.1.1 and v4.1.3, and CpG O/E by methylation level](figures/fig5_cpg.png)

*Data: the 12 CpG transition contexts (4 trinucleotides × 3 methylation levels) of the
training sites in Fig. 2, about 3% of synonymous sites; share observed with 95% Wilson
intervals. Black: the released CpG plateau line. Dashed: the saturating curve. Shaded:
where the line predicts more than every site observed.*

- **CpG sites have their own plateau line**, so they don't affect the least mutable end;
  they are most of the most mutable 5%, and so decide D(+μ).
- **a. In v2.1.1 the CpG line stays below 1** (highest prediction 0.95), with 83% of CpG
  synonymous sites observed.
- **b. In v4.1.3 CpG sites are nearly saturated**: 89% observed overall, 99% at the
  highest methylation level. The straight line is mostly intercept (0.60, 66% of CpG
  expected), and at the highest methylation level it predicts 1.01–1.06 of sites observed
  for ACG, CCG and GCG, more than can exist. Nothing caps it: the applied prediction is
  intercept + slope × μ
  ([`apply_plateau_models`](https://github.com/broadinstitute/gnomad_methods/blob/b4399df78447a53325d868b34addd7ecbe349cfb/gnomad/utils/constraint/models.py#L422-L456)).
- **c. So the most methylated CpGs come out 4% low in v4.1.3** and the least methylated
  5% low, while v2.1.1's CpG errors run the other way. The most mutable 5% of sites are
  at O/E 0.93 in v4.1.3 (D(+μ) 0.07), against 1.00 in v2.1.1.
- **Raised before:** the [rr report](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/rr_syn_dnm_followup.md#questions-from-the-slack-thread-answered) ([figure](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/followup/rr_plateau.png), panel b) shows the
  saturating curve following the CpG transitions as they level off near 1, where the
  straight line keeps rising.
- **pLoF inherits this:** highly methylated CpG transitions include many stop-gained
  variants (CGA → TGA), so their expected count is up to about 7% too high in v4. On
  missense the note finds the opposite overall (D(+μ) −0.04), as CpG missense changes are
  less depleted than average. The saturating curve can't pass 1 (its highest CpG
  prediction is 0.99).

<details><summary>Click to expand: the numbers</summary>

| CpG synonymous sites | v2.1.1 | v4.1.3 |
|---|---|---|
| Share of synonymous sites | 2.5% | 2.9% |
| Share observed, all / methylation 0 / 1 / 2 | 0.83 / 0.35 / 0.59 / 0.91 | 0.89 / 0.64 / 0.89 / 0.99 |
| CpG line | 0.227 + 5.12 × 10⁶ μ | 0.597 + 3.28 × 10⁶ μ |
| Intercept's share of CpG expected | 29% | 66% |
| Prediction, methylation 0 / 1 / 2 | 0.30–0.36 / 0.59–0.78 / 0.74–0.95 | 0.65–0.68 / 0.82–0.91 / 0.93–1.06 |
| O/E (relative), methylation 0 / 1 / 2 | 1.04 / 0.87 / 1.04 | 0.95 / 1.02 / 0.96 |
| Most mutable 5%: O/E, D(+μ) | 1.00, 0.00 | 0.93, 0.07 |

</details>

---

## 6. Why only the first 5%? A continuous view

The Genetics Gym D looks at one cutoff, because that is how the benchmark scores
predictors. The most direct view of the whole range is a calibration plot: each context's
O/E along the ranking by μ, with a line for what a ranking by μ alone picks up. If μ told
you nothing, that line would sit flat at 1.

<a id="fig6"></a>

![Each context's synonymous O/E along the ranking by mutation rate, coloured by substitution type, with what μ alone predicts](figures/fig6_calibration.png)

*Data: the v4.1.3 training sites of Fig. 2, all 101 contexts. Points sized by possible
sites and coloured by substitution type, CpG transitions apart, as in the
[rr report's plateau figure](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/followup/rr_plateau.png). a, b: x is the percentile of
sites ranked by μ, least mutable first, so each context is as wide as its share of sites;
this is the ranking the benchmark uses (μ itself on the top axis). Line: O/E of all sites
within 5 percentile points either side. c, d: the same points against μ on a log scale, as
in Fig. 2, where each tenfold step of μ gets the same width. Line: O/E of all sites within
a factor of 1.26 of each μ (0.1 on the log10 scale); it breaks where there are no
contexts, and where there are only one or two it follows them closely. b, d: the same
sites with a saturating curve in place of each straight line (Section 8).*

- **a, c. Under the straight lines the line bends:** 0.82 at the least mutable end (A>T
  and A>C transversions), up to 1.10–1.11 in the middle (μ around 0.4–0.5 × 10⁻⁸, mostly
  A>G and C>T transitions), and below 1 again at the top (0.93 for the most mutable 5% of
  sites). That bend is what a ranking by μ alone can pick up.
- **b, d. Under the saturating curves it is close to flat:** 0.97–1.00 at both ends and
  at most 1.05–1.06, apart from dips to about 0.89 where a few low contexts sit together
  (C>A around the 28th percentile in b; two A>G contexts near 1.1 × 10⁻⁸ in d).
- **The two rows are the same points, stretched differently.** The top row gives each
  context width by its number of sites, so the non-CpG contexts (97% of sites, μ 0.1–1.1
  × 10⁻⁸) fill almost the whole axis and the 12 CpG contexts the last 3%. The bottom row
  gives each tenfold step of μ the same width, so the CpG contexts take the right half. A
  ranking by μ, like the benchmark's, sees the top row.
- **In every panel, most of the spread is between substitution types at the same μ**, not
  along μ: at the same point in the ranking, C>G contexts sit high and C>A and A>T
  contexts low. A ranking by μ alone can't separate those. Fig. 10c puts a number on it.

Figs. 7 and 8 show the same ranking cumulatively: the O/E of the first q% of sites as more
are added, least mutable first, so 1 − O/E is D(−μ) at a cutoff of q. Fig. 7 colours by
substitution type, and Fig. 8 gives each context its own shade in a and its own row in b.
Fig. 7 comes twice: with a linear x, which shows the whole range, and with a log x, which
spreads out the least mutable sites the benchmark looks at. Fig. 8 uses the log x.

<a id="fig7"></a>

![Cumulative O/E of the least mutable sites under the released model and the saturating curves, and what they are made of, by substitution type, linear x](figures/fig7_cumulative_substitution_linear.png)

![The same as above, log x](figures/fig7_cumulative_substitution_log.png)

<a id="fig8"></a>

![Cumulative O/E coloured by context, and the share of the first q% from each context, one row per context](figures/fig8_cumulative_context_log.png)

*Data: the v4.1.3 training sites of Fig. 2. x: the first q% of sites ranked by μ, on a
linear scale (first image of Fig. 7) or a log scale (second image, and Fig. 8). a:
cumulative O/E (relative to all) under the released model as each context is added,
coloured by its substitution type (Fig. 7) or by context (Fig. 8, shades within a
substitution type); the dashed black line is the same under the saturating curves. b: the
share of the first q% of sites from each substitution type (Fig. 7) or from each context
(Fig. 8: one row per context, grouped by substitution type with labels in its colour and
ordered by μ within each type, blank until the ranking reaches it; m0–m2 are the
methylation levels of CpG sites). It depends only on the ranking by μ, so it is the same
under either model.*

- **b. Ranking by μ samples a handful of contexts, not a spread of mutation rates.** The
  first 1.3% of sites is a single context, C[A>T]A. The least mutable 5% is 9 contexts:
  about a quarter of it is C[A>T]A and about 80% is A>T. So the 5% number mostly reflects
  how well those few contexts are calibrated.
- **a. Under the released model the shortfall is largest there and narrows as contexts are
  added:** cumulative O/E is 0.79 for the first context, 0.82 at 5%, 0.84 at 10% and about
  0.90 at 20%. It reaches 1 at about 58% of sites, rises to 1.03 around 75% as the C>T
  contexts come in, and ends at 1 by definition.
- **a, dashed. Under the saturating curves it is 0.98–1.00 over the first 10% of sites**
  and 0.96–1.02 throughout, for the same contexts. So the shortfall in the tail comes
  mostly from the straight line, not from A>T as a type; A>T's own offset (Section 8)
  shows in the more mutable A>T contexts.

Fig. 9 shows the same ranking as bars: where each context sits along it, with CpG
transitions split by methylation level.

<a id="fig9"></a>

![Where each context sits in the ranking by μ, with CpG transitions by methylation level and a zoom on the last 3%](figures/fig9_context_intervals.png)

*Data: as Fig. 8. a: as Fig. 8a, coloured by substitution type, with CpG transitions in
greys by methylation level. b: each context as a bar over the stretch of the ranking it
occupies (log x), grouped by substitution type and ordered by μ within each type. c: the
last 3% of the ranking on a linear x, where the CpG transitions sit (shaded at the right
edge of b). m0–m2 are methylation levels, m0 unmethylated.*

- **b. The least mutable contexts are A>T, then A>C.** The first 5% is 5 A>T contexts (79%
  of its sites) and 4 A>C contexts. The other types come in much later: C>G at about 18%,
  C>A 19%, A>G 41% and C>T 66%.
- **c. Methylation only splits the CpG transitions, and all of them sit in the last 3% of
  the ranking.** Even unmethylated CpG transitions (μ from 1.5 × 10⁻⁸) are more mutable
  than every other site (at most 1.14 × 10⁻⁸). In order: m0 at 97.1–97.8%, m1 at
  97.8–98.2%, m2 at 98.2–100%. So methylation doesn't reach the least mutable tail or
  D(−μ); it matters at the other end, where the CpG line passes 1 (Section 5).
- **CpG transversions are not split by methylation.** The 8 transversion contexts at CpG
  sites (e.g. G[C>A]G, C[C>G]G) have one rate each in the model and sit between 53% and
  91% of the ranking.

Three more views across releases:

<a id="fig10"></a>

![D at every cutoff, the cumulative observed-minus-expected gap, and the share of context spread that is a function of μ](figures/fig10_continuous.png)

*Data: as Fig. 2. a: D for the first q% of sites ranked by μ, from either end. b: the
difference between cumulative observed and cumulative expected counts, each as a share of
its total, as sites are added from least to most mutable; 0 everywhere means μ predicts
nothing. c: the expected-weighted share of the variance of context O/E around 1 explained
by a cubic in log μ.*

- **a. D(−μ) depends on the cutoff.** In v4.1.3 it is 0.21 for the first 1%, 0.18 for 5%,
  0.16 for 10%, 0.10 for 20% and 0.03 for 50%. The 5% cutoff sits near the worst of it.
  From the other end (dashed) it peaks at 0.07–0.08 around 5–10%.
- **b. Across the whole ranking, observed and expected stay within 1.8% of all variants**
  (1.4% in v2.1.1). Outside the tails, ranking by μ moves only a few percent of variants
  between the two halves of the range.
- **c. A smooth function of μ explains 24% of the spread of O/E between contexts in
  v4.1.3**, 26% in v4.1.1 and 7% in v2.1.1. The rest of the spread (context SD 0.11 →
  0.10) is specific to each context, not a function of μ, and no ranking by μ can exploit
  it.

Put together: μ predicts gnomAD obs/exp better than random at the extremes of its range,
by up to 20% in the least mutable 1–5% of sites, and very little across the rest.

---

## 7. How much it matters, and when

<a id="fig11"></a>

![Where −μ sits among the 18 Genetics Gym methods](figures/fig11_methods.png)

*Data: the Genetics Gym note, section 8.4: D under the current expected counts, and under
the note's full model with the missense stratification ("corrected").*

- **a. Ranking by −μ alone scores 0.19 genome-wide**, between M-CAP (0.192) and SIFT
  (0.158). The best methods score 0.6–0.67.
- **b. With corrected expected counts every method moves by 0.08 or less**, and the
  ranking of the 18 methods hardly changes (rank correlation 0.99 genome-wide, 0.96 within
  genes). Methods whose top 5% leans toward hard-to-mutate sites lose the most (GPN-MSA,
  AlphaMissense and MPC within genes); CADD and phyloP gain.

Where it matters most:

- **Small sets at the extremes of the mutation rate.** The least mutable 1–5% of sites
  are overpredicted by about 20%, the most methylated CpGs by up to 7%. A set of variants
  drawn mostly from either end inherits that.
- **Sets skewed toward one mutation type, and comparisons between such sets.**
  Transversions come out about 5% low and non-CpG transitions 3% high (Fig. 3c), so
  comparing one predictor's picks with another's, or missense with pLoF, can pick up a
  few percent from mutation type alone.
- **Benchmarks that score a 5% tail.** The Genetics Gym D does exactly that, which is why
  the effect shows there.

Where it matters little:

- **Gene-level constraint.** Each gene mixes many contexts, so much of the error averages
  out. In the note's held-out tests, the one cloglog model lowers per-gene synonymous noise
  from 3.35 to 3.18 and unflagged outlier genes from 121 to 109; in the
  [one-model notes](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/notes_one_model_for_expected.md#trying-it-2026-11-05)
  per-gene noise barely moved (2.91 to 2.97). The saturating curve through the full
  pipeline gave a LOEUF rank correlation of at least 0.9995 with the current run (Section 8).
- **Overall levels.** The total synonymous O/E is 1.02 under the straight lines; the
  saturating curve puts it at 1.00. The [rr report](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/rr_syn_dnm_followup.md#questions-from-the-slack-thread-answered) traces this offset to the
  unweighted plateau fit, and shows that weighting the fit, or the saturating curve, puts
  it at 1.

How much of D(−μ) on missense is calibration? Fig. 12 splits it, with v4.1.3 missense
sites counted the same way as the synonymous training sites.

<a id="fig12"></a>

![Missense O/E along the ranking by μ under each model and with expected counts from synonymous sites of the same context, and missense against synonymous by context](figures/fig12_missense.png)

*Data: the v4.1.3 per-variant expected Table, high-coverage (AN ≥ 90%) sites in MANE
Select transcripts on the autosomes and PARs, with the calibration counts the plateau
model is trained on: 64.8 M possible missense and 19.7 M possible synonymous variants
([export_cells_by_csq.py](scripts/export_cells_by_csq.py); its synonymous sites match the
training set to within 0.1%). a: cumulative O/E of the least mutable sites under the
released lines (solid) and the saturating curves (dashed), and for missense with expected
counts taken from synonymous sites of the same context (dotted). That last one removes any
error by context, so what is left is the difference between missense and synonymous
sites. Four contexts with no observed synonymous sites (A[A>C]T, A[A>T]T, A[C>A]T,
A[C>G]T; 4.6% of missense sites, none in the first 14%) keep their place on the x axis
but are left out of the dotted line. b: each context's missense O/E divided by its
synonymous O/E, relative to all; dots sized by possible missense sites, black bars pool
each substitution type (95% intervals within ±0.003).*

- **a. On missense the released lines give D(−μ) = 0.20 at 5%** (synonymous: 0.18).
  Expected counts calibrated on synonymous sites of the same context still leave 0.06. That
  part is a real difference between missense and synonymous sites, not calibration, and it
  matches the note's 0.06 with context offsets. In ratio terms, about three quarters of
  the missense shortfall at 5% is calibration and a quarter is selection.
- **The saturating curves give 0.04,** a little below that 0.06, because their remaining
  offsets by context shift it. So a smaller D(−μ) on missense doesn't always mean better
  calibration, and D(−μ) = 0 on missense isn't the right target. The condition can be
  tested on synonymous sites, where there is no selection to separate out; there the
  curves give 0.02.
- **b. The difference is by substitution type, not shared by all transversions.**
  Relative to synonymous sites of the same context, missense A>T, A>C and C>G sites are
  3–6% more depleted, C>A sites no different, and the transitions A>G and CpG C>T 6–8%
  less depleted. Single contexts spread much more (0.74–1.29), since each covers its own
  mix of amino-acid changes.
- **At the most mutable end it goes the other way.** The most mutable 5% of missense sites
  (about a third of them CpG transitions) have O/E 1.03 under the lines and 1.09 against
  synonymous sites, so D(+μ) on missense is below 0, as in the note (−0.04).

One more thing to keep in mind: **the Genetics Gym "current" models are a refit** of the
v4.1.1 models on the Genetics Gym cohort. The released v4.1.1 and v4.1.3 models give a
similar D(−μ) on synonymous sites (0.20 and 0.18, in sample), so the result carries over
to the released models.

---

## 8. A simple fix: a saturating curve instead of each straight line

<a id="fig13"></a>

![The straight plateau lines against saturating curves fit to the same sites](figures/fig13_saturating.png)

*Data: the training sites of Fig. 2. Each straight line replaced by 1 − exp(−(a + b·μ)),
fit by binomial likelihood to the same group (non-CpG, CpG) of the same sites; the same
form and fit as the saturating curve in the
[rr report's plateau comparison](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/rr_syn_dnm_followup.md#questions-from-the-slack-thread-answered),
a stand-in for the exponential fit Ruchit tried. In sample.*

- **a. The curve flattens O/E across the mutation rate** in both releases: the least
  mutable 5% go from 0.82 to 0.98 in v4.1.3 (0.88 to 1.02 in v2.1.1), and the middle
  bins come down from 1.06–1.08 to 1.03.
- **b. D stays between −0.01 and 0.04 at every cutoff** in v4.1.3, from either end,
  against up to 0.21 under the straight lines.
- **c. On the same sites, with the same two groups and two parameters each:** D(−μ)
  0.18 → 0.02, D(+μ) 0.07 → 0.03, sites in contexts more than 10% off 44% → 25%, and
  the SD of context O/E 0.11 → 0.09. Its highest CpG prediction is 0.99, below 1.
- **One curve for all sites isn't enough.** A single curve fit to CpG and non-CpG sites
  together takes D(−μ) only to 0.08 in v4.1.3, and in v2.1.1 barely moves it (0.12 →
  0.11). It overpredicts CpG sites at methylation levels 0 and 1 by 7–11% in v4.1.3,
  where their own curve keeps them within 5%: CpG sites are observed less often than
  their mutation rate implies on the non-CpG scale. So CpG sites need their own curve, as
  they have their own line now, which keeps the model at two groups and four parameters.
- **What's left** is mostly between individual contexts, not a function of μ and not only
  between substitution types (see [what neither model fixes](#fig16) below). The [rr
  report](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64
  f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/rr_syn_dnm_followup.md#questions-
  from-the-slack-thread-answered) tried one weighted line per substitution type: it
  narrowed the context spread most, but moved the pLoF level by 2% without ranking genes
  any better ([figure](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b
  55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/followup/rr_plateau_
  pipeline.png)).
- **Through the full pipeline** (v4.1.1 settings, from the
  [rr report](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/rr_syn_dnm_followup.md#questions-from-the-slack-thread-answered)):
  synonymous obs/exp 1.015 → 1.000, pLoF 0.579 → 0.575 and missense 0.899 → 0.891 (under
  1% relative to synonymous), per-gene noise 2.91 → 2.88, LOEUF rank correlation with the
  current run at least 0.9995, and a small gain for NDD genes (AUPRC +0.0013;
  [figure](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/followup/rr_plateau_pipeline.png)). Expected
  counts still add up over any set of variants; the math is in
  [Per-variant expected counts and the plateau model](https://github.com/broadinstitute/gnomad-constraint/blob/3c8597a70b55dddc884ec64f8427f5bada22bf44/gnomad_constraint/plots/adj_r_syn_oe/per_variant_expected.md).

<details><summary>Click to expand: the numbers</summary>

| Synonymous, in sample | v2.1.1 line | v2.1.1 curve | v2.1.1 one curve | v4.1.3 line | v4.1.3 curve | v4.1.3 one curve |
|---|---|---|---|---|---|---|
| Non-CpG fit | 0.0063 + 2.15 × 10⁷ μ | 1 − exp(−(0.000 + 0.252 μ₈)) | 1 − exp(−(0.005 + 0.232 μ₈)), all sites | 0.031 + 4.37 × 10⁷ μ | 1 − exp(−(0.004 + 0.614 μ₈)) | 1 − exp(−(0.011 + 0.588 μ₈)), all sites |
| CpG fit | 0.227 + 5.12 × 10⁶ μ | 1 − exp(−(0.052 + 0.184 μ₈)) | (same curve) | 0.597 + 3.28 × 10⁶ μ | 1 − exp(−(0.405 + 0.306 μ₈)) | (same curve) |
| Total O/E | 1.022 | 1.000 | 1.013 | 1.021 | 1.001 | 1.008 |
| D(−μ) [95% CI] | 0.115 [0.103, 0.128] | −0.015 [−0.029, −0.001] | 0.109 [0.097, 0.122] | 0.183 [0.177, 0.190] | 0.017 [0.009, 0.025] | 0.081 [0.074, 0.088] |
| D(+μ) | 0.004 | 0.020 | 0.058 | 0.072 | 0.033 | 0.055 |
| O/E by μ bin (0–5 / 5–20 / 20–40 / 40–60 / 60–80 / 80–100%) | 0.89 / 0.96 / 0.91 / 1.03 / 1.06 / 0.99 | 1.02 / 1.04 / 0.93 / 1.02 / 1.05 / 0.98 | 0.89 / 0.96 / 0.90 / 1.03 / 1.08 / 0.98 | 0.82 / 0.93 / 0.96 / 1.08 / 1.06 / 0.96 | 0.98 / 1.02 / 0.96 / 1.03 / 1.03 / 0.98 | 0.92 / 0.98 / 0.94 / 1.03 / 1.04 / 0.98 |
| Transversion / non-CpG transition / CpG | 0.92 / 1.02 / 1.03 | 0.94 / 1.02 / 1.00 | 0.92 / 1.05 / 0.94 | 0.95 / 1.03 / 0.97 | 0.97 / 1.02 / 1.00 | 0.95 / 1.03 / 0.96 |
| CpG O/E, methylation 0 / 1 / 2 | 1.04 / 0.87 / 1.04 | 1.03 / 0.74 / 1.01 | 0.93 / 0.68 / 0.96 | 0.95 / 1.02 / 0.96 | 1.01 / 0.95 / 1.01 | 0.93 / 0.89 / 0.98 |
| SD of context O/E | 0.112 | 0.104 | 0.114 | 0.111 | 0.088 | 0.092 |
| Sites in contexts more than 10% off | 45% | 36% | 44% | 44% | 25% | 27% |
| Highest CpG prediction | 0.95 | 0.93 | 0.96 | 1.06 | 0.99 | 1.00 |

μ₈ is μ in units of 10⁻⁸.

</details>

### What the curve changes, by consequence

Figs. 14–16 use v4.1.3 sites counted per transcript and context (MANE Select, autosomes
and PARs; [export_cells_by_csq.py](scripts/export_cells_by_csq.py) and
[export_cells_by_transcript.py](scripts/export_cells_by_transcript.py)). The expected
counts recomputed from the released lines match the release's to within 10⁻⁵, and the per-
transcript counts match the release's for every MANE Select transcript but one (XG, whose
chrX part is left out).

<a id="fig14"></a>

![Share observed against μ, observed against expected, and expected under the curves against the lines, for synonymous, missense and pLoF sites, one point per context](figures/fig14_by_consequence.png)

*Data: high-coverage (AN ≥ 90%) sites, one point per context, coloured by substitution
type. a–c: the share of possible SNVs observed against μ, with the released lines (solid)
and the saturating curves (dashed). d–f: observed against expected per context under the
released lines, in thousands, with 95% Poisson intervals on the observed counts; solid
line: the total O/E, dotted: O/E = 1. g–i: expected per context under the curves against
the lines. Insets zoom on the bottom-left corner, where the least mutable contexts sit.*

- **g–i. The curve changes expected counts by the same function of μ for every
  consequence:** 0.82–0.90 of the line's for the least mutable contexts, up to 1.12 in the
  middle and below 1 again for the most mutable non-CpG and the most methylated CpG
  contexts. The consequences differ only in their mix of contexts.
- **In total it raises expected counts by 2.0% for synonymous, 1.7% for missense and 1.4%
  for pLoF,** so O/E goes from 1.02 to 1.00, 0.90 to 0.89 and 0.58 to 0.57. Relative to
  synonymous, missense O/E rises by 0.3% and pLoF by 0.6%.
- **Per context the change is larger than the totals suggest.** With the totals matched,
  20% of synonymous expected (33% of missense, 25% of pLoF) sits in contexts that move by
  more than 5%, and 5–9% in contexts that move by more than 10%. On these axes those
  contexts are the small ones near the origin.

### What the curve changes for genes

<a id="fig15"></a>

![Gene-level O/E and O/E upper 95% CI under the saturating curves against the released lines, for synonymous, missense and pLoF](figures/fig15_gene_level.png)

*Data: per-transcript counts at all coverage levels; expected under the curves is each
row's released expected count times its context's curve ÷ line ratio, as in the pipeline
run in the rr report. Unflagged MANE Select transcripts with at least 10 expected; upper
CI: the 95% gamma upper bound of O/E, as in the release (it matches the released LOEUF to
its five significant digits for every transcript but XG). Orange: genes crossing LOEUF
0.6.*

- **Genes hardly move against each other.** Expected counts rise by a median of 1.9%
  (synonymous), 1.6% (missense) and 1.5% (pLoF); 98% of genes lie within 1.1–3.7%,
  1.0–3.2% and −0.2–3.4%. After removing that overall shift, the change per gene has an SD
  of 0.45%, 0.38% and 0.74%, against a median Poisson SD of each gene's own count of 6.9%,
  4.3% and 15%. No gene moves by more than 5%.
- **LOEUF falls slightly for almost every gene**, because pLoF expected rises by about
  1.5%. Among 16,730 unflagged MANE Select genes, 121 newly fall below 0.6 (all were
  between 0.600 and 0.619) and none go back above; 582 change LOEUF decile, none by two or
  more; the rank correlation is 0.99985.
- **The genes that move most** are those with an unusual mix of contexts. LOEUF falls by
  4–5% in genes with few of their pLoF sites in the least mutable contexts (1–8% of
  expected, in contexts where the curve lowers expected counts by 10% or more), and rises
  by at most 1.5% in genes with more of them (10–21%).

### What neither model fixes, and whether fixing it would overfit

Both the line and the curve only describe how the share observed rises with μ, and take
each context's μ as right. Most of the spread between contexts is something else:

| Spread of context O/E around 1 (SD) | Total | Trend with μ | Between substitution types | Within a type | Binomial noise |
|---|---|---|---|---|---|
| Synonymous, lines | 0.110 | 0.054 | 0.058 | 0.094 | 0.004 |
| Synonymous, curves | 0.088 | 0.019 | 0.047 | 0.075 | 0.004 |
| Missense, curves | 0.089 | 0.032 | 0.063 | 0.063 | 0.003 |
| pLoF, curves | 0.194 | 0.119 | 0.141 | 0.133 | 0.012 |

*Expected-weighted, contexts with at least 100 possible sites. Between and within types
add up to the total; the trend (a cubic in log μ) overlaps them.*

<a id="fig16"></a>

![Context O/E with gene-bootstrap intervals, the spread of per-gene O/E within each context, and between-gene overdispersion by context](figures/fig16_variance.png)

*Data: high-coverage sites. a–c: context O/E under the released lines with 95% intervals
from resampling genes (300 bootstrap samples). d–f: the 10th–90th percentile of per-gene
O/E within each context (genes with at least 5 expected there, contexts with at least 20
such genes), next to what binomial sampling alone gives for the same genes (grey). g–i:
the variance of per-gene counts within each context divided by the binomial variance.*

- **On synonymous sites the curve removes the trend with μ, but that was only about a
  quarter of the spread.** What's left (SD 0.088) is mostly between contexts of the same
  substitution type (0.075), then between types (0.047).
- **a–c. None of it is noise.** Context O/E is measured precisely: intervals from
  resampling genes are 1.04 (synonymous), 1.11 (missense) and 1.01 (pLoF) times the
  binomial width. The context offsets also replicate: measured on two random halves of the
  genes they correlate at 0.996 (0.985 between odd and even chromosomes), with an SD of
  0.088 against 0.004 for the difference between halves.
- **d–i. Within a context, genes vary a little more than sampling noise:** a median of
  1.09 times the binomial variance on synonymous sites (most for C>T and CpG contexts, up
  to 3.7 for the most methylated CpGs), 1.39 on missense, where constraint differs between
  genes, and 1.21 on pLoF. Summed over contexts, synonymous O/E still varies between genes
  by about 9–10% beyond sampling noise (3.7–4.3 times the binomial variance at a median of
  218 expected, unflagged genes). That is about the size of the context offsets, but it
  belongs to genes and regions, which is what the regional rate adjustment addresses.

**Would fitting the context offsets overfit?** Each model below is fit on synonymous sites
in one random half of the genes and scored on the other half, both ways round (odd against
even chromosomes in brackets). Per-context levels sit on top of the curves, shrunk toward
them by *a* expected variants: level = (observed + *a*) ÷ (expected + *a*).

| Fit on synonymous, scored on the other half | Synonymous: context O/E SD | Synonymous: deviance per context | Synonymous: D(−μ) | Missense: context O/E SD | Missense: D(−μ) | pLoF: deviance per context |
|---|---|---|---|---|---|---|
| Released lines | 0.111 | 300 (301) | 0.18 | 0.104 | 0.20 | 113 |
| Saturating curves | 0.088 | 193 (194) | 0.02 | 0.089 | 0.04 | 104 |
| One line per substitution type | 0.071 | 123 (126) | 0.01 | 0.091 | 0.04 | 83 |
| Per-context levels, *a* = 30–300 | 0.008–0.009 | 1.6–1.8 (5.6–5.7) | 0.00 | 0.095–0.097 | 0.05–0.06 | 80 |
| Per-context levels, *a* = 3,000 | 0.018 | 8.4 (11.8) | 0.00 | 0.089 | 0.04 | 81 |

*Deviance: Poisson, with expected counts scaled to the held-out total. Without shrinkage
(a = 0) the levels match a = 30 on synonymous sites but fail on missense and pLoF, where a
few contexts have no observed synonymous variants to set a level from.*

- **Not on synonymous sites.** Per-context levels cut the held-out deviance from 193 to
  1.6–1.8 per context (5.6 between chromosome halves), close to what sampling alone
  allows, and leave D(−μ) at 0. Shrinkage only matters for the few tiny contexts.
- **They don't carry over to missense.** Synonymous levels leave the missense context
  spread where the curve has it (0.095 against 0.089) and move missense D(−μ) up to the
  0.05–0.06 of Fig. 12. Either missense sites have their own pattern by context, or part
  of each synonymous level is specific to synonymous sites. On pLoF they help about as
  much as one line per type (deviance 104 → 80).
- **For genes it changes little either way.** On top of the curve, per-context levels move
  expected counts per gene by an SD of 0.6% (synonymous), 0.5% (missense) and 1.2% (pLoF);
  0.3% of pLoF genes move by more than 5%.

So both the line and the curve are rough approximations per context, and the part they
miss is real and stable. Fixing it per context is safe on synonymous sites, but how it
carries over to missense and pLoF is the open question for the follow-up, and for genes
any of these changes is an order of magnitude smaller than each gene's own noise.

---

## 9. What meets the condition

| Option | Synonymous D(−μ) | Missense D(−μ) | Status |
|---|---|---|---|
| Missense stratification on top of any model | — | 0.00 | in the Genetics Gym note; a benchmark step, not a constraint model |
| Saturating curve instead of each straight line | 0.02 (in sample) | not measured | run through the pipeline in the rr report; not in any PR |
| One cloglog model ("groups + coverage") | 0.005 (held out) | 0.04 | an exploration in the one-model notes; goes further than this needs |
| One model + shrunk per-context offsets | −0.003 (held out) | 0.06 | in the Genetics Gym note |
| Next gnomAD release (plateau + coverage + regional rate) | 0.18, as v4.1.3 | as the current models (0.19) | regional-rate PRs in review |

- **For Genetics Gym now:** the stratification step meets the condition with any model,
  including the current gnomAD one. Expected counts from a saturating curve would make it
  a smaller correction.
- **The next gnomAD release** keeps the straight-line plateau and coverage models (with
  the fixes in gnomad-constraint [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51))
  and adds a regional mutation rate trained on synonymous de novo mutations
  (gnomad_methods [#863](https://github.com/broadinstitute/gnomad_methods/pull/863) and
  [#867](https://github.com/broadinstitute/gnomad_methods/pull/867), gnomad-constraint
  [#65](https://github.com/broadinstitute/gnomad-constraint/pull/65) and
  [#66](https://github.com/broadinstitute/gnomad-constraint/pull/66), in review). The
  regional rate is normalized so its mean is 1 in each trinucleotide context
  ([`regional_mutation_rate_normalization_factors_agg_expr`](https://github.com/broadinstitute/gnomad_methods/blob/1f9977a38d11799b48fa5c7f9941f5d5129ef3c7/gnomad/utils/constraint/regional_mutation_rate.py#L766-L790))
  and scales every alt allele of a context alike, so it moves expected counts between
  regions, not between mutation contexts, and leaves D(−μ) where it is.
- **After that release**, improving the mutation model itself is next. The saturating
  curve is the cheapest step: two groups, two parameters each, and already run through
  the pipeline. Separate curves or offsets per substitution type, and a fitted strength
  for per-variant rates such as Roulette (the note finds 0.81–0.87, not 1), would go
  further. Offsets fit on synonymous counts per context make synonymous O/E partly a
  fitted quantity, so held-out checks like the note's would need to stay part of the
  evaluation.

---

## How this was made

- **Data:**
  - v2.1.1: the public high-coverage training data,
    `gs://gcp-public-data--gnomad/papers/2019-flagship-lof/v1.0/model/prop_observed_by_coverage_no_common_pass_filtered_bins.txt.bgz`
    (copied to `data/v2.1.1_training_autosomes.txt.bgz`). An unweighted refit at median
    depth ≥ 40 reproduces the stored v2.1.1 plateau model.
  - v4.1.1: `gs://gnomad/v4.1.1/constraint/training_data/gnomad.v4.1.1.constraint_training.tsv.bgz`;
    v4.1.3: the full-scale comparison run,
    `gs://gnomad/v4.1.3/constraint_final_fixes/training_data/gnomad.v4.1.3.constraint_training.tsv.bgz`.
    Both copied to `data/`. Plateau models in `data/plateau_models_v4.txt`; an unweighted
    refit of each training set reproduces them.
  - Missense and synonymous sites by context for Fig. 12: `scripts/export_cells_by_csq.py`
    (Hail, run on Dataproc) sums the v4.1.3 per-variant expected Table,
    `gs://gnomad/v4.1.3/constraint_final_fixes/apply_models/transcript_consequences/gnomad.v4.1.3.per_variant_expected.ht`,
    over MANE Select sites by annotation, context and coverage
    (`data/cells_by_csq_v4.1.3.tsv.bgz`).
  - Per-transcript counts for Figs. 15–16: `scripts/export_cells_by_transcript.py` (Hail,
    run on Dataproc) sums the same Table per MANE Select transcript, consequence group,
    context and coverage class (`data/cells_by_transcript_v4.1.3.parquet`). The MANE
    Select rows of the v4.1.3 release
    (`gs://gnomad/v4.1.3/constraint_final_fixes/release/gnomad.v4.1.3.constraint_metrics.ht`,
    as `data/release_v4.1.3_mane.tsv.bgz`) give flags and chromosomes and check the export.
    Neither file is committed, and no per-gene values are given here, since v4.1.3 is not
    released yet.
  - Genetics Gym numbers: `data/jeremy_note_numbers.tsv`, typed in from the note.
- **Scope:** autosomes, high-coverage synonymous sites (missense and pLoF too in Figs. 12–16),
  full-cohort (adj) counts, in sample (each model on the sites it was fit on).
- **Saturating curve:** 1 − exp(−(a + b·μ)) per group (non-CpG, CpG), a and b ≥ 0, fit by
  binomial likelihood as in the rr report's `followup/plateau_models.py`.
- **Code:** `scripts/analysis.py` (run from this folder) makes every figure and writes
  `figures/numbers.json`; `scripts/report_style.py` sets the figure style;
  `scripts/export_cells_by_csq.py` makes Fig. 12's input; `scripts/by_consequence.py` makes
  Fig. 14 and `figures/numbers_by_consequence.json`; `scripts/gene_level.py` makes Figs.
  15–16, the held-out comparison and `figures/numbers_gene_level.json`.
