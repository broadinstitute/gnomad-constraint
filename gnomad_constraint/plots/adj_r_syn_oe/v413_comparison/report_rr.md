# The regional mutation rate (rr) in v4.1.3 constraint

**What rr is.** The pipeline's expected counts come from per-context mutation rates and
coverage, so they miss regional variation in mutation rate (GC content, recombination and
similar). rr is a factor per 1 kb window and trinucleotide context that multiplies each
site's expected count:

- **Model:** per context, a logistic model of where synonymous de novo mutations
  (Satterstrom 2026 ASD and DDD) fall against a 5% sample of synonymous sites absent from
  gnomAD exomes, using 13 genomic features at 4 scales (1 kb to 1 Mb; CpG contexts leave out
  the 5 methylation-correlated ones). Training sites are in the plateau models' coverage
  range, outside genes with a QC flag.
- **Penalty:** a ridge penalty, tuned by fitting on odd chromosomes and scoring on even
  ones, and vice versa.
- **Normalization:** rr is divided by its expected-weighted mean over each context's exome
  synonymous Ensembl MANE Select sites, so their total expected count doesn't change.
- **Scope:** the genomic features cover chr1-22, so chrX and chrY get rr 1.
- **Use:** rr multiplies the per-variant expected counts before aggregation, and every
  metric is recomputed (`.rr` outputs).

This compares a full-scale v4.1.3 run **without rr** with two rr variants. The run without
rr differs from v4.1.2 by #51's fixes, covered in [the fixes report](report_v413_fixes.md).

| Run | What it is | Output |
|---|---|---|
| **v4.1.3, no rr** | v4.1.1's settings with every fix merged | `gs://gnomad/v4.1.3/constraint_final_fixes/` |
| **rr, ridge 0.3** | every feature, tuned ridge penalty (0.3), normalized | `…_rr_ridge/` |
| **rr, Gnocchi way** | Bonferroni feature screen, no ridge penalty, unnormalized (`--rr-feature-selection bonferroni --rr-penalties 0 --skip-rr-normalization`) | `…_rr_gnocchi/` |

Unless stated otherwise, the numbers are over the Ensembl MANE Select transcripts, and
"ranked" means having a LOEUF decile.

## What makes each variant

All the differences from the run without rr come from the rr factor on expected counts.

| Variant | What makes it | PR / commit | Impact shown in |
|---|---|---|---|
| Both | DNM and genomic-feature imports | [#64](https://github.com/broadinstitute/gnomad-constraint/pull/64) (merged, [18edb24](https://github.com/broadinstitute/gnomad-constraint/commit/18edb246f16f4c6ec524f34ddd1f1d4e7320fb1b)) | inputs to rr only |
| Both | rr models and rates per window | [gnomad_methods #863](https://github.com/broadinstitute/gnomad_methods/pull/863) | [§1 / Fig. 1, 2](#s1) |
| Both | rr training steps and `--compute-rr` | [#66](https://github.com/broadinstitute/gnomad-constraint/pull/66) | [§1 / Fig. 1, 2](#s1) |
| Both | rr applied to expected counts before aggregation | [#65](https://github.com/broadinstitute/gnomad-constraint/pull/65) | [§1 / Fig. 1, 2](#s1) |
| Ridge 0.3 | Ridge penalty and its tuning | [gnomad_methods #867](https://github.com/broadinstitute/gnomad_methods/pull/867) | [Fig. 1](#fig1), [§2](#s2) |
| Gnocchi way | Feature screen ([gnomad_methods #867](https://github.com/broadinstitute/gnomad_methods/pull/867)); `--rr-feature-selection`, `--skip-rr-normalization` ([#66](https://github.com/broadinstitute/gnomad-constraint/pull/66)) | [#66](https://github.com/broadinstitute/gnomad-constraint/pull/66), [gnomad_methods #867](https://github.com/broadinstitute/gnomad_methods/pull/867) | [Fig. 1](#fig1), [§2](#s2) |
| Ridge + curve | Ridge 0.3, with a saturating plateau curve in place of the straight line | one-off run (`scripts/run_ridge_sat.py`) | [Fig. 1](#fig1), [§2](#s2), [§4](#s4) |

Synonymous fit of each variant: [§2 / Fig. 3](#s2), [noise and outliers / Fig. 4](#s2-1),
[outliers against v2.1.1 / Fig. 5, 6](#s2-2), [where the excess left after ridge sits /
Fig. 7-10](#s2-3), [s_het / Fig. 11](#s2-4), [gene lists / Fig. 12](#s2-5),
[known genes / Fig. 13](#s3), [ridge with a saturating plateau curve / Figs. 14-17](#s4),
[the curve in the mu calibration report / Figs. 18-23](#s4-1).

## Summary

- **rr with the ridge penalty** moves LOEUF by a median +1.8% (5-95%: -10% to +6%), and
  20% of MANE Select transcripts change decile. **The Gnocchi way** moves it more
  (-12% to +7.5%; 25% change decile).
- **Ridge fits synonymous counts best.** On the core set (autosomal, no gene flag, ≥ 20
  expected) the noise (mean z²) drops from 3.51 to 2.82 with ridge, against 3.10 for
  Gnocchi. Unflagged synonymous outliers halve with ridge (76 → 38).
- **Against v2.1.1** ([§2.2](#s2-2)), the outliers new in v4 are deficits in genes flagged
  for low mapping quality, which rr can't fix. The excesses were already there in v2.1.1,
  and the ones ridge removes mostly drop just under the cutoff (41 of 101 unflagged
  outliers, median z 9.0 → 5.5).
- **What ridge leaves** ([§2.3](#s2-3)): it fixes the excess near chromosome ends on
  average, but not in 8p, 16q24 and 2p16-22, where the excess is strongest in C>G, the
  pattern of maternal de novo mutation hotspots (Jónsson et al. 2017). rr's
  maternal-cluster feature sees these regions, but the ridge penalty shrinks it, and rr's
  per-context scaling can't single out C>G. The latest-replicating genes run 8% high in
  every run, yet adding replication timing to rr doesn't improve held-out log loss:
  ~19,000 DNMs are too few to learn an effect that size.
- **Synonymous o/e by s_het decile is nearly flat in every run** (range 0.024-0.036), so
  the climb in the top LOEUF decile mostly comes from how LOEUF sorts genes. The gene lists
  barely move under either variant. On this evidence ridge is the one to ship.
- **Sanity checks:** 17 well-known haploinsufficient genes keep their deciles in every
  run. The biggest rr movers are small genes on chr16 and chr19 at the unconstrained end.
- **Ridge with a saturating plateau curve** ([§4](#s4)) brings synonymous o/e from 1.020
  to 1.000, fits every mutation-rate bin within 4% (the straight line misses by up to
  12%), and fixes the Genetics Gym D(−μ) issue (synonymous 0.16 → −0.01 in control
  genes; missense 0.20 → 0.04, against ~0.06 from selection). It leaves the noise,
  outliers and offsets between substitution types as they are. LOEUF falls a median
  1.5%, and 113 transcripts drop below 0.6. The released coverage correction, which the curve
  doesn't touch, is too high at AN 85-89% (O/E 0.91) and too low below 50% (1.24-1.37).

---

<a id="s1"></a>
## 1. How rr moves LOEUF

<a id="fig1"></a>

![LOEUF, no rr vs each rr variant](figures/rr/fig1_loeuf_change.png)

*Data: Ensembl MANE Select transcripts with a LOEUF in the run without rr and in the rr
run (17,818 ranked in both); c's medians per decile of the run without rr, with
bootstrap 95% CIs.*

<a id="fig2"></a>

![LOEUF, no rr vs each rr variant, per transcript](figures/rr/fig2_loeuf_scatter.png)

*Data: the same transcripts, one point each; the line is y = x.*

- **Where rr acts (c):** ridge raises LOEUF most in the middle deciles (median
  +2.0-2.5%) and least in decile 9 (+0.4%). Gnocchi's medians stay under +1%.
- **The 0.3 penalty was chosen by the tuning**, at full scale, over the default grid
  0.05-1.0 (lowest held-out log loss); it isn't the `RR_RIDGE_PENALTY` fallback.
- **Ridge:** median +1.8%, 5-95% -10.2% to +6.4%. 3,632 of 17,818 ranked MANE Select
  transcripts (20.4%, 95% CI 19.8-21.0%) change decile. The left tail is genes whose
  expected count rose; the largest are small genes on chr16 and chr19. The normalization
  factors are 1.000-1.020.
- **Gnocchi way:** 14 contexts keep 1-5 features after the Bonferroni screen. All
  14 models converge, and the other 18 contexts get rr 1. LOEUF moves the most: 5-95%
  -12.2% to +7.5%, and 4,507 (25.3%, 95% CI 24.7-25.9%) change decile. rr isn't
  normalized, so totals shift too: synonymous o/e over MANE Select goes from 1.020 to 1.006.
- **Ridge + curve** sits about 1.5% below ridge in every decile (c), because the curve
  raises expected counts overall: median +0.4% against no rr (5-95% -12.2% to +5.4%),
  and 3,980 (22.3%, 95% CI 21.7-23.0%) change decile. Synonymous o/e over MANE Select is
  1.000.

<details><summary>Click to expand: the numbers, and the biggest movers</summary>

| LOEUF change vs no rr | 1% | 5% | 25% | 50% | 75% | 95% | 99% | \|change\| > 5% | change decile |
|---|---|---|---|---|---|---|---|---|---|
| ridge 0.3 | -16.6% | -10.2% | -1.3% | +1.8% | +4.2% | +6.4% | +7.7% | 5,189 | 3,632 |
| Gnocchi way | -19.1% | -12.2% | -3.6% | +0.2% | +3.8% | +7.5% | +9.6% | 6,603 | 4,507 |
| ridge + curve | -18.9% | -12.2% | -3.1% | +0.4% | +3.1% | +5.4% | +6.8% | 4,549 | 3,980 |

Biggest LOEUF changes (MANE Select, ≥ 10 expected pLoF):

| Variant | Gene | chr | obs | exp: no rr → rr | LOEUF: no rr → rr | decile |
|---|---|---|---|---|---|---|
| ridge | HES4 | 1 | 17 | 10.6 → 13.8 | 2.40 → 1.84 | 9 → 9 |
| ridge | JMJD8 | 16 | 56 | 37.4 → 51.1 | 1.87 → 1.37 | 9 → 8 |
| ridge | IZUMO4 | 19 | 51 | 36.8 → 50.5 | 1.75 → 1.28 | 9 → 7 |
| Gnocchi | HES4 | 1 | 17 | 10.6 → 15.2 | 2.40 → 1.68 | 9 → 9 |
| Gnocchi | JMJD8 | 16 | 56 | 37.4 → 54.2 | 1.87 → 1.29 | 9 → 8 |
| Gnocchi | GPX4 | 19 | 28 | 27.6 → 43.2 | 1.39 → 0.89 | 8 → 4 |
| ridge + curve | HES4 | 1 | 17 | 10.6 → 14.0 | 2.40 → 1.82 | 9 → 9 |
| ridge + curve | FAM174C | 19 | 19 | 12.2 → 16.2 | 2.28 → 1.72 | 9 → 9 |
| ridge + curve | JMJD8 | 16 | 56 | 37.4 → 52.5 | 1.87 → 1.33 | 9 → 8 |

</details>

---

<a id="s2"></a>
## 2. Which rr to ship

<a id="fig3"></a>

![Synonymous o/e by LOEUF decile, and dispersion](figures/rr/fig3_syn_oe_noise.png)

*Data: Ensembl MANE Select transcripts; a and c the ranked ones by each run's own LOEUF
decile (about 1,780 per decile); b all 18,341 with a synonymous expected count in every
run (open) and the 17,027 core ones (filled: autosomal, no gene flag, ≥ 20 expected);
d the core set. Noise is the mean z² with expected rescaled to the observed total. a:
Poisson 95% CIs; b-d: bootstrap 95% CIs; d pairs each transcript with itself.*

- **a, c. Synonymous o/e should be flat across LOEUF deciles.** Without rr it climbs at
  the unconstrained end, to 1.114 in decile 9. Ridge and Gnocchi bring that down to
  1.091 and 1.076, cutting the range across deciles from 0.113 to 0.087 and 0.086.
  Gnocchi's whole curve sits lower because its rr isn't normalized; ridge + curve's
  because the curve sets the total to 1.000 (1.067 in decile 9, range 0.082).
- **b. Noise** (1 would be Poisson). Core set: 3.51 without rr, 2.82 ridge, 3.10 Gnocchi,
  2.81 ridge + curve. All transcripts: 5.00, 4.29, 4.56, 4.29.
- **d. Ridge's drop is clearly the largest** when each transcript is compared with itself:
  -0.69 (95% CI -0.79 to -0.60), against -0.41 (-0.51 to -0.33) for Gnocchi. Ridge +
  curve drops the same (-0.70, -0.80 to -0.61).
- **Caveat:** the rr background is gnomAD-absent synonymous sites, so these synonymous
  checks aren't fully independent of rr's training data. The gene lists below are.

<a id="s2-1"></a>
### 2.1 Why the noise numbers differ, and the outliers

<a id="fig4"></a>

![Noise by gene size, its parts, and the outliers](figures/rr/fig4_noise_outliers.png)

*Data: a the 17,027 core transcripts by expected synonymous count (517 to 6,115 per bin);
b and c all 18,341 MANE Select transcripts; outliers are |z| > 8.*

- **a. Noise grows with gene size**: 1.1 at 20-50 expected, 12.7 at ≥ 800 without rr. The
  error is a mutation-rate misestimate that scales with the count, not Poisson noise, so the
  mean is driven by large genes. rr cuts it most there (12.7 → 8.8 with ridge, with or
  without the curve).
- **b. Over all transcripts, about 1.8 of the 5.0 is 247 outliers** (1.3% of transcripts)
  and 0.6 is flagged, chrX/Y or small transcripts. That is why the all-transcript noise
  (~5) is so much higher than the core set's (~3.5). The earlier rr follow-up report's 2.91
  (no rr) used a similar core set on a different synonymous count export; its ridge
  drop (−16%) is close to this one (−20%).
- **c. The outliers rr can fix are the unflagged excesses**: 76 without rr, 38 ridge, 51
  Gnocchi, 38 ridge + curve. The ~128 low-mapping-quality
  deficits, 24 histone genes and ~17 low-coverage excesses don't move.

<a id="s2-2"></a>
### 2.2 Outliers against v2.1.1, and what ridge does to them

<a id="fig5"></a>

![Synonymous outliers in v2.1.1 and v4.1.3, by gene flag](../syn_outliers/figures/v413_rr.png)

*Data: the 17,932 genes in v2.1.1 (its canonical transcript, `lof_metrics.by_gene`) and in
every v4.1.3 run (Ensembl MANE Select), matched on Ensembl gene ID. z is the raw
(obs − exp)/√exp, so positive is an excess (the pipeline's `z_raw` has the opposite
sign); each run uses its own outlier
cutoff (|z| > 5 in v2.1.1, which is what its `syn_outlier` flag uses; |z| > 8 in v4).
Gene flags are v4.1.3's, and histone genes are matched by name. Two groups of genes
without a flag are drawn in a flag's colour with white dots (bars) or hollow points,
because a mapping or coverage problem may still explain them: segdup covering ≥ 50% of
the coding sequence (next to `low_exome_mapping_quality`, which needs mean AS_MQ < 50),
and exome AN90 (the share of coding bases with AN ≥ 90%) under 0.5 (next to
`low_exome_coverage`, set below 0.1). b and c colour the genes that are outliers in either
run of the panel; they compare v2.1.1 with the runs without rr and with ridge, and the
run without rr with ridge and with ridge + curve.*

<a id="fig6"></a>

![Which runs call each gene an outlier, and why](../syn_outliers/figures/v413_rr_overlap.png)

*Data: the 239 of those genes that are outliers in at least one v4.1.3 run; genes that are
outliers in v2.1.1 only are left out. Genes without a flag, segdup, AN90 or histone group
are split, in this order, into those in a region with maternal C>G hotspots (8p before
20 Mb, 16q beyond 80 Mb, 2p16-22 at chr2 32-64 Mb; Fig. 10), those within 10 Mb of
another chromosome end, those late-replicating (gene-body timing < 25, as in Fig. 8) or
longer than 1 Mb, and none of these (named at the right of each row). Genes sit on the
side of their v4.1.3 direction (the v4.1.3 runs always agree). The 96-gene deficit
bar is broken: past the white slash it isn't to scale.*

- **The deficits are new in v4, and they come from mapping quality.** 96 of the 111 genes
  that are outliers without rr and with ridge but not in v2.1.1 are deficits in genes flagged
  `low_exome_mapping_quality`. Those genes sit at a median o/e of 1.05 in v2.1.1 and 0.51
  in v4.1.3, so this isn't more power on a signal v2.1.1 already had. rr doesn't move
  them. 7 more deficits were excesses in v2.1.1: six flagged paralogous genes
  that are outliers in every run (MUC12, POTEE, SPATA31A6, OR11H1, OR11H12, GOLGA8H;
  o/e 1.3-2.2 in v2.1.1, 0.1-0.56 in v4.1.3), and MUC4 (segdup 0.63; a v4.1.3 outlier
  only with ridge), likely calls from reads of the other copies in v2.1.1. Only WDR97
  goes the other way, a deficit in v2.1.1 and an excess in v4.1.3 (o/e 0.77 → 1.98); it
  is flagged `low_exome_coverage`.
- **The excesses were already there in v2.1.1.** v2.1.1 has 298 excess outliers at its
  own cutoff. v4.1.3's expected counts are a median 2.2× v2.1.1's, and at those counts
  v2.1.1's o/e alone gives 266 excess outliers at |z| > 8, more than v4.1.3 has (125
  without rr, 72 with ridge, 62 with ridge + curve). 194 of v2.1.1's 303 outliers aren't
  outliers in any v4.1.3 run.
- **Histone genes are an excess in every run, and low-coverage genes only in v4.** Of the
  15 excess outliers without rr and with ridge but not in v2.1.1, 11 carry the
  `low_exome_coverage` flag and 3 more (MUC5AC, MROH1, MUC3A; exome AN90 0.12-0.42) are
  only partly covered. The 11 flagged genes' observed counts grew from v2.1.1 to v4.1.3
  like any other gene's (median 2.3×), but their expected counts didn't grow (1.0×,
  against 2.1× for well-covered genes), so the coverage correction may take off too much
  for them. The last one is DMD, a mild excess already in v2.1.1 (o/e 1.20, z 4.4) that
  v4's counts push past 8 (o/e 1.27, z 8.5). Its missense o/e is 1.25 too (median 0.83
  for chrX genes with > 200 expected synonymous), and selection can't push missense above
  1, so its mutation rate looks underestimated by about a quarter, or something adds
  calls; its coverage and mapping quality are clean. It is an outlier mostly because it is
  large (960 expected), and only just: with expected rescaled to the observed total, as
  in §2.1, its z is 7.8. chrX gets rr 1, so ridge can't change it; the curve raises its
  expected count, which puts DMD's z at 7.8, just under the cutoff. DMD fits a broader
  pattern: unflagged genes spanning more than 1 Mb have a median synonymous o/e of 1.09
  without rr (43% above 1.1, against 21% of other genes), and DMD, like several of them,
  sits in a late-replicating common fragile site (FRAXC), where single-nucleotide
  mutation rates are higher; replication timing isn't one of rr's genomic features.
- **Ridge changes almost only genes without a flag.** In Fig. 6, 61 genes that are
  outliers without rr aren't with ridge (58 of them without a flag), and 8 are new (6
  without a flag).
- **The unflagged outliers sit in maternal C>G regions or near chromosome ends
  (green).** Of the 87 without a flag, 26 are in 8p, 16q24 or 2p16-22 (1.3% of other
  unflagged genes are) and 48 are within 10 Mb of another chromosome end (20%). Ridge
  removes 51 of the 87: 12 in those regions and 35 near other ends. Of the 36 it leaves,
  14 are in those regions, where ridge adds too little (§2.3), and 13 are near other ends.
  Only 2 more are late-replicating or long (DMD, WWOX), and 11 are none of these (ink).
  55 of the 87 also have missense o/e > 1.2 without rr (3% of other unflagged genes), so
  the mutation rate there looks too low for every consequence, not only synonymous. 4 of
  the 11 ink genes have that missense excess (DNAH11, ADAMTS18, SNX29, GPRIN2); the other
  7 are IRF2BPL, MAZ, IRF2BP2 and BICRA, and LRIG1, MUC17 and ZFHX3, which are outliers
  only with ridge and in v2.1.1 (z 7.3-7.8 without rr).
- **Ridge + curve calls almost the same genes as ridge, minus those just over 8.** Its
  lower synonymous level (o/e 1.000 against 1.020) takes 10 excess outliers under the
  cutoff and adds 4 deficits (62 excesses and 108 deficits, against 72 and 104). Of
  ridge's 36 unflagged outliers it keeps 28: 13 in the C>G regions, 10 near other ends,
  WWOX, and 4 ink genes (DNAH11, IRF2BPL, MAZ, MUC17). The 8 it drops were all just over
  the cutoff with ridge (z 8.1-8.7 → 7.1-7.9): ARHGAP8, KCNV2, MSH6 and RECQL4, and DMD,
  GPRIN2, LRIG1 and ZFHX3.
- **The genes ridge removes mostly drop just under the cutoff.** Counted as in §2.1
  (expected rescaled to the observed total, all 18,406 MANE Select transcripts), ridge
  takes the outliers without a gene flag from 101 to 64 (the 76 → 38 excesses in §2.1,
  plus 24 histone genes and 1-2 deficits): 41 removed, 4 added. The 41
  removed go from a median z of 9.0 to 5.5; 35 land between 4 and 8, and 6 below 4. Ridge
  removes about 40% of their excess (median o/e 1.40 → 1.22). The 60 that stay, 24 of
  them histone genes, barely move (median o/e 1.75 → 1.67).

<details><summary>Click to expand: the same comparison for v2.1.1 and the v4.1.2 release</summary>

![Synonymous outliers in v2.1.1 and v4.1.2, by gene flag](../syn_outliers/figures/v2_v4.png)

*Data: the 17,901 genes in v2.1.1 and v4.1.2, as in Fig. 5. v4.1.2 has 105 deficits (104
in low-mapping-quality genes) and 122 excesses (96 without a flag); v2.1.1's o/e at
v4.1.2's counts gives 273 outliers.*

</details>

<a id="s2-3"></a>
### 2.3 What the excess left after ridge follows

Most of the unflagged excess left after ridge sits in a few places: three regions with
maternal C>G mutation hotspots (8p, 16q24, 2p16-22; Fig. 10), near other chromosome ends,
and, more weakly, in late-replicating DNA. Of the 31 genes without a flag that are
outliers in v2.1.1, without rr and with ridge (Fig. 6), 14 are in those three regions, 13
are within 10 Mb of another chromosome end, and 26 have a missense excess too, so the
expected mutation rate looks too low there rather than anything specific to synonymous
variants. 6 more unflagged genes in those rows have most of their coding sequence in
segmental duplications.

<a id="fig7"></a>

![Synonymous o/e near chromosome ends, and how much ridge applies](../syn_outliers/figures/chromosome_ends.png)

*Data: 16,073 autosomal genes without a gene flag, segdup share ≥ 0.5, exome AN90 < 0.5
or histone name; o/e relative to all of them. a, b: 2 Mb windows (shaded: 95% bootstrap
interval without rr); ridge + curve (dashed) is within 0.01 of ridge, since relative o/e
takes out its lower level. d-f: "needed" is the o/e without rr; "applied" is expected with
ridge over expected without, relative to all genes.*

- **a, b. Two regions run high in both releases:** the first 20 Mb of chr8 (8p23-p22)
  and chr16 beyond 80 Mb (16q24), 25-40% above the rest. Ridge lowers both only partly.
- **c. Elsewhere, excess rises toward chromosome ends** (+10% within 2 Mb, the same in
  v2.1.1), and ridge removes it on average.
- **d. Why the two regions are left:** ridge gives genes near any end about the same lift
  (+11% within 2 Mb, +13% on 16q24, +9% on 8p23), set by distance to the end and the
  other features. That matches the excess elsewhere, but 16q24 needs +27% and 8p23 +36%.
- **e, f. Per gene, ridge's lift stays within 0.99-1.18** (5th-95th percentile near the
  ends) while the needed factor ranges far wider (Spearman 0.44): the features describe a
  gene's neighbourhood, and the penalty narrows the range. The other outliers near ends
  (MED16, HSP90AA1, WFS1, KCNV2, ...) need +23-59% and get 0-19%.

<a id="fig8"></a>

![Synonymous o/e by replication timing](../syn_outliers/figures/replication_timing.png)

*Data: the same genes; replication timing is the gene-body mean of ENCODE UW Repli-seq
wavelet signal (hg19, GRCh37 gene coordinates from v2.1.1; higher is earlier) averaged
over GM12878, BG02ES and IMR90; 95% bootstrap intervals.*

- **a. The latest-replicating genes run high:** +8% for the 277 latest (timing < 25),
  +2-3% for the next two bins, then flat, in v2.1.1 and v4.1.3 alike. Ridge doesn't
  reduce it (+9%), with or without the curve.
- **b. It explains most of the long-gene excess.** Genes over 1 Mb are nearly all late
  (median timing 26, against 67). At timing < 25, genes under 300 kb are already +7%;
  the 26 genes over 1 Mb are +14% (95% CI +6% to +27%).
- **c. Each cell line shows it** (+4-6% at the late end); they agree gene by gene at
  Spearman 0.68-0.71.

<a id="fig9"></a>

![Adding replication timing to the rr models](../syn_outliers/figures/rr_replication_timing.png)

*Data: the ridge run's rr training rows (419,563 of 438,204 with every feature and a
timing value; 19,289 synonymous DNMs), lifted over to GRCh37 for timing (10 kb and 1 Mb
means of the three cell lines). Each context's model is refit as gnomad_methods does and
scored as its penalty tuning does (fit on one half of the chromosomes, log loss on the
other); this refit matches the pipeline's own tuning losses to within 0.005%.*

- **a, b. Adding timing as a feature doesn't help.** Held-out log loss rises at every
  penalty: +1.4 with a 10 kb timing feature and +3.0 with 10 kb and 1 Mb, at the chosen
  0.3. A single timing adjustment shared by all contexts (one offset per timing bin) does
  no better (+13.5 over both halves).
- **c. The DNMs lean the same way but too weakly to fit.** Against the 13 features'
  prediction, the latest-replicating sites have 8-12% more DNMs (358 and 742 DNMs in the
  two latest bins), but the excess isn't stable between the two halves of the
  chromosomes, so neither fit can use it.
- **So:** the late-replication excess is clear in gnomAD's synonymous counts but too
  small in ~19,000 DNMs for rr to learn. Using it would mean estimating the effect from
  gnomAD variation itself, or from many more DNMs.

<a id="fig10"></a>

![Synonymous o/e by substitution type in the C>G regions, what rr adds, and the rr training DNMs](../syn_outliers/figures/substitution_regions.png)

*Data: per-variant synonymous observed and expected counts (MANE Select, full dataset).
a, c-e: every gene without a flag, segdup, AN90 or histone group starting in 8p before
20 Mb, 16q beyond 80 Mb or 2p16-22 (chr2 32-64 Mb), and 300 random such genes within
10 Mb of other chromosome ends, leaving out outliers. b: the outliers of Fig. 6 in green
and the unexplained ridge outliers in ink. Controls: 300 random such genes that are
outliers in no run. o/e is relative to the controls' o/e for the same substitution
(named with an A or C reference, as in the mu calibration report; CpG C>T apart), with
95% Poisson intervals; c and d are each rr's
expected over expected without rr, relative to the same in the controls. The per-variant
sums match the released counts of every gene. f: the ridge run's rr training set; each
context's model refit (as in Fig. 9) on the odd chromosomes and scored on the even ones,
which hold all three regions; 95% Poisson intervals. Ridge + curve isn't drawn: relative to
the controls it differs from ridge by at most 0.005 in every cell of a and e.*

- **a. 8p, 16q and 2p16-22 run high in every class that isn't saturated, and most in
  C>G**, even in genes that aren't outliers: C>G is 1.80, 1.50 and 1.43, about 1.2× the
  other transversions and 1.4× the transitions. Genes near other chromosome ends are
  barely raised (C>G 1.12). CpG C>T sites stay at 1: 99% of them are observed already.
- **This is the maternal de novo C>G pattern.** In 1,548 Icelandic trios,
  [Jónsson et al. 2017](https://www.nature.com/articles/nature24018) found maternal de
  novo mutations 4.5 times as dense in the first 20 Mb of 8p, mostly from 12.8 times as
  many C>G, and more C>G in 2p16-22, 7p, 9p, 16p and 16q, linked to double-strand-break
  repair in ageing oocytes.
- **b. The outliers share it.** The 26 in these regions reach C>G 2.00 (other
  transversions 1.66-1.69). The unexplained ones in Jónsson et al.'s other regions
  (DNAH11 on 7p, MAZ on 16p, ZFHX3 on 16q22) lean the same way (C>G 1.53 against 1.31);
  the five elsewhere don't (1.46 against 1.45). Outliers near other chromosome ends are
  raised as much in transitions as in C>G (C>T 1.45, C>G 1.47), so something else
  drives them.
- **c, d. rr can't single out C>G.** It scales expected counts per 3-base context, so
  every substitution of a base gets the same lift: ridge raises C sites in 8p and 16q by
  11-16% (C>G, C>A and C>T alike) and A sites by 1-5%, and 2p16-22 by at most 4%. The
  Gnocchi way adds less (C>G +4%, +9% and 0%). Both also raise CpG C>T sites (ridge
  +10-16%, Gnocchi up to +14%), which are already ~99% observed and can't gain variants.
- **e. So with ridge, C>G is still 1.30-1.62 in the three regions,** and CpG C>T falls
  to 0.88-0.92 in 8p, 16q and near other chromosome ends.
- **f. Why rr's maternal-cluster feature doesn't account for it.** The training DNMs
  confirm the faster mutation: 46%, 36% and 12% more DNMs in 8p, 16q and 2p16-22 than
  each context's average predicts. The maternal clustered-DNM features flag these
  regions (training sites there sit 2.0-3.6 SD above average), and a model fit with no
  penalty on the other chromosomes predicts most of it (19%, 8% and 4% left). Ridge 0.3
  leaves 35%, 20% and 10%: the penalty, tuned on genome-wide held-out loss where these
  regions hold under 2% of the DNMs, shrinks those features' weights to about 0.01 per
  SD. The Gnocchi way's feature screen drops them altogether.
- **What the other unexplained outliers look like, variant by variant:** the excess is
  spread along each gene and across every class that isn't saturated, at sites with full
  coverage and outside low-complexity and segdup sequence. In the short GC-rich genes
  (IRF2BPL, MAZ, ZFP36L2, IRF2BP2) 56-73% of possible non-CpG transitions are observed,
  against 33% in the controls. GPRIN2 is 1.5 times its expected in every class and along
  the whole gene, which fits extra copies of the gene in some people (it sits among
  copy-number-variable segmental duplications on 10q11.22).

<a id="s2-4"></a>
### 2.4 By s_het decile

<a id="fig11"></a>

![Synonymous o/e and rr's LOEUF change by s_het decile](figures/rr/fig5_shet.png)

*Data: 16,901 autosomal Ensembl MANE Select transcripts without a gene flag that have a
gnomAD v4 LoF s_het (Kar et al. 2026, Supplementary Table 3, posterior mean); decile 0 =
highest s_het. a: Poisson 95% CIs; b: bootstrap 95% CIs of the median.*

- **a. Binned by s_het, synonymous o/e is nearly flat in every run**: range 0.028 without
  rr, 0.025 ridge, 0.036 Gnocchi (whose level is lower, unnormalized), 0.024 ridge + curve
  (lower again, total 1.000). The
  top LOEUF decile's 1.11 is mostly how LOEUF sorts genes, so the LOEUF-decile flattening
  above is weak evidence for either variant.
- **b. Ridge raises LOEUF about evenly across s_het deciles** (median +1.6% in decile 0 to
  +2.5% in decile 9); Gnocchi by 0.2-1.5%, ridge + curve by 0.3-1.2%.

<a id="s2-5"></a>
### 2.5 Gene lists

<a id="fig12"></a>

![Gene lists by LOEUF decile](figures/rr/fig6_gene_lists.png)

*Data: ranked Ensembl MANE Select transcripts of each list's genes; the share in the
decile(s) where the list should sit, with 95% Wilson intervals.*

<a id="fig12b"></a>

![Gene lists across all deciles](figures/rr/fig6b_gene_lists_by_decile.png)

*Data: the same genes, the share of each list in every LOEUF decile.*

- **The gene lists barely move under any variant; every interval overlaps.**
  Haploinsufficient genes in decile 0: 65.6% no rr, 67.2% ridge, 67.2% Gnocchi, 67.8%
  ridge + curve; 311 genes, so 1.6 points is 5 genes. Olfactory receptors in decile 9:
  59% no rr, 62.5% ridge, 63% Gnocchi, 65% ridge + curve.
- So rr reshuffles LOEUF within deciles more than it changes which genes look
  constrained. The case for it rests on the synonymous noise and outliers.

**For discussion:** ridge fits synonymous counts best (noise and outliers), keeps every
context's model, and stays normalized. Gnocchi drops 18 contexts' models and shifts totals.
Ridge is the one to ship; the saturating curve (§4) is a separate fix that could ship with
it.

<details><summary>Click to expand: the numbers</summary>

| Synonymous o/e by LOEUF decile | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | range |
|---|---|---|---|---|---|---|---|---|---|---|---|
| no rr | 1.000 | 1.003 | 1.012 | 1.006 | 1.007 | 1.008 | 1.026 | 1.044 | 1.074 | 1.114 | 0.113 |
| ridge 0.3 | 1.004 | 1.006 | 1.011 | 1.010 | 1.007 | 1.017 | 1.024 | 1.042 | 1.061 | 1.091 | 0.087 |
| Gnocchi way | 0.990 | 0.990 | 0.995 | 0.998 | 0.994 | 1.002 | 1.011 | 1.032 | 1.049 | 1.076 | 0.086 |
| ridge + curve | 0.986 | 0.989 | 0.989 | 0.991 | 0.988 | 0.996 | 1.004 | 1.021 | 1.042 | 1.067 | 0.082 |

| Run | noise, core (17,027) | noise, all (18,341) | unflagged excess outliers | all outliers | total synonymous o/e |
|---|---|---|---|---|---|
| no rr | 3.51 | 5.00 | 76 | 247 | 1.020 |
| ridge 0.3 | 2.82 | 4.29 | 38 | 209 | 1.020 |
| Gnocchi way | 3.10 | 4.56 | 51 | 221 | 1.006 |
| ridge + curve | 2.81 | 4.29 | 38 | 210 | 1.000 |

| Synonymous o/e by s_het decile | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | range |
|---|---|---|---|---|---|---|---|---|---|---|---|
| no rr | 1.030 | 1.025 | 1.024 | 1.027 | 1.018 | 1.024 | 1.023 | 1.030 | 1.032 | 1.045 | 0.028 |
| ridge 0.3 | 1.030 | 1.024 | 1.020 | 1.024 | 1.020 | 1.027 | 1.022 | 1.028 | 1.036 | 1.045 | 0.025 |
| Gnocchi way | 1.013 | 1.009 | 1.002 | 1.009 | 1.005 | 1.015 | 1.010 | 1.015 | 1.024 | 1.039 | 0.036 |
| ridge + curve | 1.011 | 1.004 | 1.000 | 1.004 | 1.000 | 1.006 | 1.002 | 1.007 | 1.015 | 1.024 | 0.024 |

| Gene list (n) | Decile(s) | no rr | ridge | Gnocchi | ridge + curve |
|---|---|---|---|---|---|
| Haploinsufficient (311) | 0 | 65.6% | 67.2% | 67.2% | 67.8% |
| Autosomal dominant (694) | 0 | 22.2% | 22.2% | 21.8% | 22.0% |
| Autosomal recessive (1,143) | 0-1 | 7.8% | 7.5% | 7.1% | 7.5% |
| Olfactory receptors (120) | 9 | 59.2% | 62.5% | 63.3% | 65.0% |
| Homozygous LoF tolerant (301) | 9 | 12.6% | 14.0% | 14.3% | 13.6% |

</details>

---

<a id="s3"></a>
## 3. Gene sanity checks

<a id="fig13"></a>

![Well-known haploinsufficient genes](figures/rr/fig7_known_genes.png)

*Data: the Ensembl MANE Select transcript of 17 well-known haploinsufficient genes,
sorted by LOEUF without rr; the grey bar is the pLoF o/e 90% CI without rr.*

- All 17 genes keep their decile in every run: decile 0, except NF1 (decile 1) and PTEN
  (decile 2). SHANK3 has no Ensembl MANE Select row in these releases, so it's left
  out.
- The largest rr shifts here are PTEN (0.60 → 0.64 with ridge, Gnocchi or ridge +
  curve), TSC2 (0.20 → 0.17) and ANKRD11 (0.13 → 0.12 with ridge or ridge + curve, 0.11
  with Gnocchi).

<details><summary>Click to expand: LOEUF per gene</summary>

| Gene | no rr | ridge | Gnocchi | ridge + curve |
|---|---|---|---|---|
| SCN2A | 0.155 | 0.163 | 0.164 | 0.162 |
| SYNGAP1 | 0.125 | 0.127 | 0.125 | 0.125 |
| ARID1B | 0.193 | 0.193 | 0.192 | 0.188 |
| CHD8 | 0.151 | 0.157 | 0.154 | 0.156 |
| DYRK1A | 0.199 | 0.207 | 0.208 | 0.204 |
| ANKRD11 | 0.132 | 0.117 | 0.112 | 0.116 |
| KMT2D | 0.135 | 0.137 | 0.133 | 0.135 |
| NSD1 | 0.150 | 0.149 | 0.148 | 0.148 |
| PTEN | 0.603 | 0.639 | 0.643 | 0.639 |
| NF1 | 0.439 | 0.458 | 0.451 | 0.455 |
| TSC2 | 0.197 | 0.174 | 0.174 | 0.170 |
| SCN1A | 0.108 | 0.113 | 0.114 | 0.112 |
| STXBP1 | 0.100 | 0.100 | 0.096 | 0.099 |
| FOXP1 | 0.236 | 0.246 | 0.248 | 0.243 |
| MED13L | 0.060 | 0.062 | 0.061 | 0.062 |
| KMT2A | 0.071 | 0.072 | 0.071 | 0.072 |
| EHMT1 | 0.158 | 0.151 | 0.150 | 0.149 |

</details>

---

<a id="s4"></a>
## 4. Ridge with a saturating plateau curve

The plateau models predict the share of possible sites observed from the mutation rate
with a straight line per model group (CpG or not, by genomic region). The share saturates
with gnomAD's sample size, so a line misses at both ends. This run keeps ridge's rr and
replaces each group's line with 1 − exp(−(a + b·μ)), fit by binomial likelihood to the
same high-coverage training sites.

<a id="fig14"></a>

![The v4.1.3 plateau fits: straight line and saturating curve, non-CpG and CpG](figures/rr/fig14_plateau_fits.png)

*Data: the v4.1.3 high-coverage synonymous training sites on the autosomes and PARs, one
point per context (89 non-CpG, 12 CpG); the straight lines are the release's (refit
unweighted, as gnomad_methods fits them) and the curves are the ones the ridge + curve run
uses. c: O/E relative to all these sites under each fit, with Poisson 95% CIs. The same
plots as the mu calibration report's [Figs. 4 and 5](../mu_calibration/report.md#fig4),
for v4.1.3 only.*

- **a. Non-CpG: the line starts too high.** Its intercept is 0.031, 42% of the expected
  count of the least mutable 5% of sites, while the curve starts at 0.004 and bends with
  the points: the line runs above the least mutable contexts and below the middle ones.
  The point at 0 is ACT C>A, which has only 2 possible sites but counts as much as any
  other context in the unweighted fit ([fixes report §2](report_v413_fixes.md#s2)).
- **b. CpG: the line starts at 0.60 and passes 1** above μ ≈ 12 × 10⁻⁸ (shaded), so its
  highest prediction, 1.06, is more variants than there are sites. The curve stays under
  1 (highest 0.99).
- **c. The curve fixes CpG methylation levels 0 and 2 but not 1.** CpG O/E goes from
  0.946, 1.019 and 0.964 under the line to 1.008, 0.947 and 1.006 under the curve: one
  curve through all CpG contexts runs above the methylation-1 contexts, which sit between
  the other two levels.

<a id="fig15"></a>

![Each non-CpG context's share of synonymous sites observed, pooled and across genes](figures/rr/plateau_gene_spread.png)

*Data: high-coverage synonymous sites of autosomal Ensembl MANE Select transcripts, from the
mu calibration report's per-transcript counts; one column per non-CpG context, ordered by
μ. Dot: all genes pooled. Bars: the share observed per gene, for genes with at least 20
possible sites of the context (median 2,271 genes per context; thick 25-75%, thin
10-90%). Grey: the 10-90% spread binomial sampling alone gives the same genes. Lines: the
straight line and the curve at each context's μ. b: the genes' 10-90% spread over the
sampling-only spread; pale bars have fewer than 50 genes.*

- **a. Context by context, the pooled share sits below the straight line at the least
  mutable end and follows the curve**, as in Fig. 14a. The point at 0 is A[C>A]T, the
  2-site context.
- **b. Genes vary little beyond sampling:** the median ratio is 1.07. Contexts with an A
  reference sit at about 1.0, C contexts a bit higher (C>A 1.09, C>G 1.11, C>T 1.16),
  the widest with many genes being C[C>G]G (1.30) and G[C>A]G (1.27), which fits regional
  effects such as the maternal C>G hotspots (§2.3).

<a id="fig16"></a>

![The training contexts by exome AN%](figures/rr/plateau_by_an.png)

*Data: the v4.1.3 synonymous training sites on the autosomes and PARs at every exome AN%
(the share of samples with an allele number at the site) from 20 to 100. b: each
context's share observed relative to its own share at AN ≥ 90%, one line per context;
black: the released coverage correction, −0.137 + 0.0147 × AN% below 90% and 1 above.
c: O/E under the released model (straight line × coverage correction), relative to all
these sites, with Poisson 95% CIs.*

- **a. 96% of training sites have AN ≥ 90%** (91% at 95-99%), so the coverage model
  touches only 4% of them.
- **b, c. The coverage correction is too high just below the cutoff and too low far below
  it.** It isn't capped, so it gives 1.11-1.17 at AN 85-89% and then drops to 1 at 90%:
  O/E is 0.91 at 85-89% and 0.96 at 80-84%, but 1.24-1.37 at 20-49%. Genes with mostly
  very low AN get too few expected variants, which fits the `low_exome_coverage` genes
  among the excess outliers (§2.2). gnomad_methods can cap the correction
  (`max_coverage_correction`; 1 would keep low-coverage sites from getting more expected
  than high-coverage ones), but the constraint pipeline doesn't use it.
- **c. The offsets between substitution types hold at every AN%** (C>G high, A>T low).
  C>A falls from 1.08 at AN 90-94% to 0.80 at 100%, which isn't explained yet.

<a id="fig17"></a>

![Ridge with and without a saturating plateau curve](figures/rr/fig14_ridge_sat.png)

*Data: a: the v4.1.3 autosomal high-coverage training contexts, pooled into mutation-rate
bins (CpG contexts hollow), observed over each fit's prediction. b, c: the 300 control
genes of Fig. 10 (367,965 synonymous sites); the curve run's per-variant expected is
ridge's times curve over line, which reproduces its released counts for every gene; o/e
relative to each run's total over these genes. b adds sites least mutable first and shows
the o/e of those included; D(−μ) is 1 minus it at 5%. d: Ensembl MANE Select transcripts
ranked in the ridge run (17,818), grouped by its LOEUF deciles. e: the 16,901 transcripts
of Fig. 11. g: per Ensembl MANE Select transcript, expected count with the curve over
expected with ridge, and for missense and pLoF also divided by the same transcript's
synonymous ratio. Poisson 95% CIs in a-e. The curve run computes metrics for the full
dataset only (no downsamplings or genetic ancestry groups).*

- **a. The curve fits the plateau better.** Across mutation-rate bins, non-CpG contexts
  run from 0.88 to 1.10 times what the straight line predicts, and from 0.97 to 1.04
  with the curve; CpG contexts go from 0.97-0.99 to 1.00-1.01.
- **b. It fixes the Genetics Gym D(−μ) issue** ([mu calibration report](../mu_calibration/report.md)):
  the least mutable 5% of synonymous sites in the control genes are 16% short of their
  expected count with the straight line (D(−μ) 0.16), and on target with the curve
  (−0.01). At the other end the most mutable 5% go from 6% short to 2% (D(+μ) 0.06 →
  0.02). Genetics Gym measures it on missense sites, where selection also plays a part:
  there the mu calibration report finds D(−μ) 0.20 with the straight lines and 0.04
  with the curves, against about 0.06 expected from selection alone (its Fig. 12), so
  the curve leaves only what biology explains. That report works without rr, but ridge
  barely moves D(−μ) in these genes (0.156 without rr and 0.161 with it under the line,
  −0.013 and −0.007 under the curve), so its missense numbers carry over.
- **c. What's left is between substitution types, not along the mutation rate.** The
  curve lifts the least mutable types (A>T 0.83 → 0.93, A>C 0.97 → 1.04) and CpG C>T
  (0.97 → 1.01), but C>A stays low (0.90 → 0.88) next to C>G (1.04) at about the same
  rate. That offset is the same in v2.1.1 and no curve in the mutation rate alone can
  remove it; per-context levels would (mu calibration report, Section 8).
- **d, e. It sets the overall level, not the shape.** Synonymous o/e over MANE Select
  goes from 1.020 to 1.000 (missense 0.906 → 0.891, pLoF 0.581 → 0.573). Every LOEUF
  decile drops by about 0.02, so the climb in the top deciles stays, and every s_het
  decile drops by about 0.02 (1.020-1.045 → 1.000-1.024), so that profile stays too.
  Gene-level noise is unchanged (core 2.82 → 2.81), and so are the unflagged excess
  outliers (38 in both).
- **f. LOEUF falls a median 1.5%** (5-95%: -2.8% to -0.3%), about evenly across
  deciles. 614 of 17,818 ranked transcripts (3.4%) change decile, and 113 drop below
  LOEUF 0.6, the usual cutoff for a constrained gene, while none rise above it (the mu
  calibration report's Fig. 15 finds 120 without rr).
- **g. Missense and pLoF expected counts rise a little less than synonymous:** +1.7% and
  +1.4% over all transcripts, against +2.0%, since their sites sit at different mutation
  rates along the curve. Per transcript, relative to synonymous, missense moves a median
  −0.3% (5-95%: −0.9% to +0.3%) and pLoF −0.5% (−1.7% to +0.9%), so for most genes the
  curve shifts missense and pLoF against synonymous by under 1%.
- **So:** the curve fixes how the plateau is calibrated across mutation rates, which is
  the D(−μ) issue and which ridge doesn't touch, but it doesn't reduce the gene-level
  noise or outliers, or the offsets between substitution types. The two fixes are
  independent and could ship together.

<a id="s4-1"></a>
### 4.1 The curve in the mu calibration report

These figures come from the [mu calibration report](../mu_calibration/report.md), which compares the straight
lines with the same saturating curves on the v4.1.3 training sites and per-variant
expected counts, without rr. Ridge barely changes what they measure (D(−μ) in the
control genes: 0.156 without rr and 0.161 with it under the line, −0.013 and −0.007 under
the curve), so they describe the ridge + curve run too. "Released lines" in them means
v4.1.3 without rr.

<a id="fig18"></a>

![Each context's synonymous O/E along the ranking by mutation rate, under the straight lines and the curves](../mu_calibration/figures/fig6_calibration.png)

*Data: the v4.1.3 high-coverage synonymous training sites, all 101 contexts, sized by
possible sites; a, b by percentile of sites ranked by μ (the ranking Genetics Gym uses),
c, d by μ on a log scale. Line: O/E of all sites near each point (mu calibration report
[Fig. 6](../mu_calibration/report.md#fig6)).*

- **a, c. Under the straight lines the trend bends:** 0.82 at the least mutable end, about
  1.1 in the middle. **b, d. Under the curves it is close to flat** (0.97-1.00 at both
  ends).
- **Most of the spread left is between substitution types at the same μ**, not along μ:
  the offsets of Fig. 17c.

<a id="fig19"></a>

![Cumulative O/E of the least mutable sites under the straight lines and the curves, and what they are made of](../mu_calibration/figures/fig7_cumulative_substitution_linear.png)

*Data: the same sites, added least mutable first; a coloured by the substitution type
being added, b the share of each type in the first q% ([Fig. 7](../mu_calibration/report.md#fig7)).*

- **a. At the Genetics Gym cutoff (5%) O/E is 0.82 with the straight lines and 0.98 with
  the curves.** The shortfall narrows as more mutable contexts come in.
- **b. The first 5% are all A>T and A>C sites**, so D(−μ) is a test of those two types.

<a id="fig20"></a>

![D at every cutoff in three releases, the cumulative observed-minus-expected gap, and how much of the context spread is a function of μ](../mu_calibration/figures/fig10_continuous.png)

*Data: the training sites of v2.1.1, v4.1.1 and v4.1.3 under each release's straight
lines ([Fig. 10](../mu_calibration/report.md#fig10)).*

- **a. D(−μ) depends on the cutoff:** 0.21 at 1%, 0.18 at 5% and 0.03 at 50% in v4.1.3;
  v2.1.1 is about two thirds of that.
- **b, c. It's a small share of all variants:** the cumulative gap stays within 2% of
  variants, and a smooth function of μ explains 24% of the context spread in v4.1.3 (7%
  in v2.1.1).

<a id="fig21"></a>

![Missense against synonymous O/E along the ranking by μ, under the lines and the curves, and missense against synonymous per context](../mu_calibration/figures/fig12_missense.png)

*Data: high-coverage MANE Select sites of the v4.1.3 per-variant expected Table (64.8 M
possible missense, 19.7 M synonymous); dotted: missense with expected counts from
synonymous sites of the same context ([Fig. 12](../mu_calibration/report.md#fig12)).*

- **a. On missense, what Genetics Gym measures, D(−μ) at 5% is 0.20 with the straight
  lines and 0.04 with the curves.** Calibrating each context on its own synonymous sites
  leaves 0.06, which is selection rather than calibration.
- **b. Missense differs from synonymous by substitution type** (A>T, A>C and C>G 3-6% more
  depleted, A>G and CpG C>T 6-8% less), which is biology and stays under any model.

<a id="fig22"></a>

![Straight line against saturating curve: O/E by mutation rate, D at every cutoff, and summary measures](../mu_calibration/figures/fig13_saturating.png)

*Data: the training sites of v2.1.1 and v4.1.3, each straight line replaced by the curve
fit to the same group ([Fig. 13](../mu_calibration/report.md#fig13)).*

- **a. The least mutable 5% go from 0.82 to 0.98 in v4.1.3** (0.88 to 1.02 in v2.1.1),
  and the middle bins from 1.06-1.08 to 1.03.
- **b, c. On v4.1.3 synonymous sites D(−μ) goes from 0.18 to 0.02 and D(+μ) from 0.07 to
  0.03;** contexts more than 10% off go from 44% of sites to 25%, and the context SD from
  0.11 to 0.09.

<a id="fig23"></a>

![Gene-level O/E and its upper 95% CI under the curves against the straight lines, for synonymous, missense and pLoF](../mu_calibration/figures/fig15_gene_level.png)

*Data: unflagged MANE Select transcripts with at least 10 expected; expected under the
curves is each row's expected times its context's curve ÷ line ratio, without rr
([Fig. 15](../mu_calibration/report.md#fig15)).*

- **Genes hardly move against each other:** O/E falls by a median 1.9% (synonymous), 1.6%
  (missense) and 1.5% (pLoF), within a narrow band. 120 genes cross LOEUF 0.6 here, close
  to the 113 in the ridge + curve run (Fig. 17f).

---

## How this was made

- **Runs:** `--version 4.1.3`, from `--prepare-context-ht` on, with v4.1.1's settings and
  every open PR merged (gnomad-constraint #51, #64-#67; gnomad_methods #863, #865, #867).
  The rr variants share the upstream Tables and differ only from `--create-rr-training-set`
  on.
- **Data:** `scripts/export_release_compare.py` (Dataproc) writes one slim table per
  release to `data/`.
- **Analysis:** `scripts/analysis.py` (run from this folder) makes the figures in
  `figures/rr/` and writes `figures/numbers.json`.
- **Outliers against v2.1.1:** `../syn_outliers/scripts/analysis.py` makes Figs. 5 and 6
  from the public v2.1.1 by-gene constraint file and the slim exports in `data/`;
  `chromosome_ends.py` makes Fig. 7.
- **Replication timing:** ENCODE UW Repli-seq wavelet signal (hg19) for GM12878, BG02ES
  and IMR90, from
  [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeUwRepliSeq/).
  `../syn_outliers/scripts/replication_timing.py` takes gene-body means (Fig. 8), and
  `rr_replication_timing.py` takes them around each rr training site, lifted over to
  GRCh37 with Hail, and refits the rr models (Fig. 9).
- **Per-variant breakdown:** `../syn_outliers/scripts/per_variant_breakdown.py`
  (Dataproc) exports per-variant counts from the v4.1.3 per-variant expected Table with
  each run's rr, local GC share, and LCR and segdup status;
  `per_variant_analysis.py` writes the gene lists, summarises the exports into
  `data/per_variant_by_substitution.tsv`, refits the rr models on the ridge run's training
  set for `data/rr_dnms_by_cg_region.tsv`, and makes Fig. 10.
- **Ridge + curve:** `scripts/fit_saturating_curve.py` fits the curves
  (`data/saturating_curve_v4.1.3.json`); `scripts/run_ridge_sat.py` (Dataproc) makes the
  run from the ridge run's per-variant expected counts and rr, for the full dataset only;
  `scripts/ridge_sat.py` makes Figs. 14 and 17 and `figures/numbers_ridge_sat.json`;
  `scripts/plateau_detail.py` makes Figs. 15 and 16 from the training table and the mu
  calibration report's per-transcript counts (local only; summaries in
  `data/plateau_gene_spread.tsv` and `data/plateau_by_an.tsv`).
- **s_het:** gnomAD v4 LoF s_het, Kar et al. 2026, Supplementary Table 3 (posterior mean),
  in `data/shet/`.
- **Gene lists:** [macarthur-lab/gene_lists](https://github.com/macarthur-lab/gene_lists/tree/fcc849637bd71e683bffc618e1a48081a8df08f8/lists):
  - haploinsufficient: the three 2016 curated haploinsufficiency lists plus ClinGen level 3
    (2018);
  - `all_ad`, `all_ar`, `olfactory_receptors`, and `homozygous_lof_tolerant_twohit`.
