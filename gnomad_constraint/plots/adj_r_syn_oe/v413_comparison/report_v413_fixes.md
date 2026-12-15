# v4.1.3 constraint vs the v4.1.2 release: what #51's fixes change

> **Archived.** This branch is no longer updated. The current version of this
> report is [`v413_comparison/report_v413_fixes.md`](https://github.com/broadinstitute/gnomad-constraint-analysis/blob/main/v413_comparison/report_v413_fixes.md) in the private
> [gnomad-constraint-analysis](https://github.com/broadinstitute/gnomad-constraint-analysis) repo, with the other constraint analyses.

This compares the v4.1.2 release with a full-scale v4.1.3 run **without rr**: v4.1.1's
settings, with every fix merged ([gnomad-constraint #51](https://github.com/broadinstitute/gnomad-constraint/pull/51),
[#67](https://github.com/broadinstitute/gnomad-constraint/pull/67), [gnomad_methods #865](https://github.com/broadinstitute/gnomad_methods/pull/865)),
written to `gs://gnomad/v4.1.3/constraint_final_fixes/`. The regional mutation rate (rr) is
in [its own report](report_rr.md).

Both releases have the same 221,898 transcripts. Unless stated otherwise, the numbers are
over the 18,411 Ensembl MANE Select transcripts, and "ranked" means having a LOEUF decile.

## What caused each difference

Everything comes from #51's fixes, plus one from gnomad_methods #865. The rows follow the
order of the sections, figures and panels below.

| Difference seen | Fix that caused it | PR / commit | Impact shown in |
|---|---|---|---|
| **Expected counts −0.5 to −0.8% (autosomes), −5 to −6% (chrY); LOEUF +0.74% median** | Possible variants absent from or filtered in the exomes count as 0 observed, not missing ([gnomad_production#2294](https://github.com/broadinstitute/gnomad_production/issues/2294)). Side effect: contexts with nothing observed now enter the plateau fit at 0 | [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51), [9c22578](https://github.com/broadinstitute/gnomad-constraint/pull/51/commits/9c2257835bdc1eef8b11bbcb6dfe6d64835b671b) | [§1 / Fig. 1a-c](#fig1), [§2 / Fig. 2a-c](#fig2) |
| **393 MANE Select transcripts get a LOEUF** (all with 0 observed pLoF) | Same fix (#2294) | [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51), [9c22578](https://github.com/broadinstitute/gnomad-constraint/pull/51/commits/9c2257835bdc1eef8b11bbcb6dfe6d64835b671b) | [§3 / Fig. 3a](#fig3) |
| **Their o/e CI lower bound is 0** | Gamma CI lower bound set to 0 when nothing is observed | [gnomad_methods #865](https://github.com/broadinstitute/gnomad_methods/pull/865), [b4399df](https://github.com/broadinstitute/gnomad_methods/commit/b4399df78447a53325d868b34addd7ecbe349cfb) | [Fig. 3b](#fig3) |
| **`no_exp_*` flags drop:** pLoF 986 → 593, missense 54 → 4, synonymous 70 → 5 | Same fix (#2294) | [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51), [9c22578](https://github.com/broadinstitute/gnomad-constraint/pull/51/commits/9c2257835bdc1eef8b11bbcb6dfe6d64835b671b) | [Fig. 3c](#fig3) |
| **`no_variants` flag on 51 transcripts** | `no_variants` restored in `constraint_flags` | [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51), [a40c608](https://github.com/broadinstitute/gnomad-constraint/pull/51/commits/a40c608677d0da9b63c515f6fb8732294a29c6f7) | [Fig. 3c](#fig3) |
| **pLoF possible counts lower for 287 MANE Select transcripts** (LOEUF +0.93% median) | Filtered variants above `max_af` no longer counted as possible | [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51), [868ee95](https://github.com/broadinstitute/gnomad-constraint/pull/51/commits/868ee950f9002b512c81d5ab95231966487b7b6f) | [§4 / Fig. 4a](#fig4) |
| **`lof_hc_lc.pLI` differs from `lof.pLI`** (v4.1.2: identical for all 17,425) | `lof_hc_lc` pLI computed from HC+LC counts instead of copied from HC | [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51), [3aae214](https://github.com/broadinstitute/gnomad-constraint/pull/51/commits/3aae21418cf48a9a1378d0e4b42ee7e15979cc0a) | [Fig. 4b](#fig4) |
| **`exome_prop_bp_AN90` changes** (17 MANE Select, 1,717 in all; 2 non-MANE gain `low_exome_coverage`) | CDS bases with no exome AN count as not covered | [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51), [0f2a399](https://github.com/broadinstitute/gnomad-constraint/pull/51/commits/0f2a399f380343dad783b4d0508ec162698bd6ae) | [Fig. 4c](#fig4) |
| **`exome_prop_segdup`/`_LCR` double for IL9R, WASH6P, PPP2R3B** | chrY PAR copies dropped from the CDS positions | [#51](https://github.com/broadinstitute/gnomad-constraint/pull/51), [f43ea5d](https://github.com/broadinstitute/gnomad-constraint/pull/51/commits/f43ea5d7ef04785e8e7004719c86856132c68bf9) | [Fig. 4d](#fig4) |
| **769 MANE Select change LOEUF decile** | Follows from the rows above, mostly the 393 newly ranked | — | [§5 / Fig. 5a-b](#fig5) |

Unchanged: the transcript set, observed counts (apart from missing → 0), and the
per-context mutation rates.

## Summary

- **The fixes move every expected count, not only the ones #51 lists** ([§1](#s1),
  [§2](#s2)). Autosomal expected counts drop by a median 0.5-0.8% and chrY's by 5-6%, so
  LOEUF rises by a median 0.74%. The cause is #2294's fix reaching the plateau model
  fit. **This needs a decision before 4.1.3.**
- **#2294 gives 393 MANE Select transcripts a LOEUF they didn't have** ([§3](#s3)). All
  have 0 observed pLoF; 101 land in decile 0 and 209 in decile 9. The `no_exp_*` flags
  drop accordingly, and `no_variants` is back.
- **The other fixes do what #51 says** ([§4](#s4)): 287 transcripts lose 1-5 filtered
  pLoF possible variants, `lof_hc_lc` pLI is its own, AN90 counts bases with no AN as
  uncovered, and PAR genes stop counting chrY.
- **769 of 17,425 MANE Select transcripts ranked in both change decile, all by one**
  ([§5](#s5)), mostly because the newly ranked transcripts shift the cutoffs. 17
  well-known haploinsufficient genes keep their deciles.

---

<a id="s1"></a>
## 1. LOEUF and expected counts

<a id="fig1"></a>

![LOEUF and expected counts, v4.1.2 vs v4.1.3](figures/fixes/fig1_loeuf_and_expected.png)

*Data: 18,411 Ensembl MANE Select transcripts, v4.1.2 release vs the v4.1.3 run without
rr; b the 17,138 "models only" transcripts; c only transcripts whose possible count is
unchanged in each group.*

- **a. Almost every transcript sits just above the diagonal.** Grey: same pLoF possible
  count in both, so only the models differ ("models only"). Orange: pLoF possible count
  changed ([§4](#s4)). Blue: no LOEUF in v4.1.2 ([§3](#s3)).
- **b. The "models only" shift is tight:** median +0.74% (95% CI +0.742 to +0.747%),
  10-90% +0.51% to +0.93%.
- **c. Expected counts fall on every autosome:** about 0.45% for synonymous and 0.75% for
  missense and pLoF. chrX is unchanged, and chrY drops 5-6%. [§2](#s2) explains why.

<details><summary>Click to expand: the numbers</summary>

| MANE Select transcripts | n |
|---|---|
| LOEUF in both, same pLoF possible count ("models only") | 17,138 |
| LOEUF in both, pLoF possible count changed ([§4](#s4)) | 287 |
| LOEUF only in v4.1.3 ([§3](#s3)) | 393 |
| LOEUF in neither | 593 |

| Median expected count ratio, v4.1.3 / v4.1.2 (same possible count) | |
|---|---|
| synonymous | 0.9955 |
| missense | 0.9924 |
| pLoF | 0.9926 |

| Relative LOEUF change, models only | 1% | 10% | 50% | 90% | 99% |
|---|---|---|---|---|---|
| | -0.15% | +0.51% | +0.74% | +0.93% | +1.20% |

</details>

<a id="s2"></a>
## 2. Why every expected count moved: the plateau model

<a id="fig2"></a>

![Plateau model fits](figures/fixes/fig2_plateau_model.png)

*Data: the 89 non-CpG autosomal contexts of the high-coverage synonymous training sites,
summed per context, from the v4.1.1 and v4.1.3 training sets; points with 95% Wilson
intervals. c is the expected count of those sites under each fit, relative to v4.1.1's.*

- **a, b. One point at 0 with a huge interval moves the line.** ACT C>A's interval runs
  from 0 to 66%, yet it counts as much as any other context. Below a mutation rate of
  about 0.8 × 10⁻⁸, where most contexts sit, the v4.1.3 line is under v4.1.1's (b).
- **c. Fit options:** keeping the context gives -0.53%; requiring ≥ 100 possible sites
  gives +0.01% (v4.1.1's fit); weighting by possible count gives +1.97%.
- The plateau model regresses each context's proportion observed on its mutation rate.
  The fit is unweighted, over per-context sums of the high-coverage synonymous training
  sites (gnomad_methods `build_plateau_models`). Each context counts as one point,
  whether it has 2 sites or 5 million.
- In v4.1.1 (and so v4.1.2), a context whose high-coverage sites were all unobserved had
  a missing observed count (#2294), so it **dropped out of the fit**. With the fix it
  enters at 0.
- For non-CpG autosomal sites that is one context: **ACT C>A, with 2 possible synonymous
  sites and 0 observed**. A C>A change at a codon's third base after an A is almost never
  synonymous, hence 2 sites. As a single unweighted point at 0, it pulls the intercept
  from 0.0336 to 0.0310 and the slope up 0.8%. That lowers the expected count of the
  training sites by 0.53%, the shift in Fig. 1c.
- chrY lost 10 contexts this way in v4.1.1. These have 19-141 sites each (1 site each
  for the 3 CpG contexts), so the 5-6% drop there is mostly real zeros entering. chrX
  lost none.
- The synonymous total o/e over MANE Select moves from 1.015 (v4.1.2) to 1.020 (v4.1.3):
  the 2-site point moves the calibration slightly further from 1.

**Decision needed:** keep the fit as is, or keep #2294's fix and stop near-empty contexts
from driving an unweighted fit. Requiring at least 100 possible sites per context
reproduces v4.1.1's model to within 0.01% (refit below). Weighting by possible count would change
the model more than either.

<details><summary>Click to expand: the fits (non-CpG, autosome_or_par, adj)</summary>

| Fit | intercept | slope | contexts |
|---|---|---|---|
| v4.1.1 released model | 0.033619 | 43,411,368 | 88 |
| v4.1.1 training set, refit here | 0.033618 | 43,411,758 | 88 |
| v4.1.3 released model = refit here | 0.030977 | 43,742,926 | 89 |
| v4.1.3, contexts with ≥ 100 possible sites | 0.033618 | 43,414,462 | 88 |
| v4.1.3, weighted by possible count | 0.037254 | 43,585,838 | 89 |

Contexts the v4.1.1 plateau fits lost to a missing observed count:

| Model group | Contexts | Lost |
|---|---|---|
| autosome_or_par, non-CpG | 89 | ACT C>A (2 sites) |
| chrX non-PAR | 88 + 12 | none |
| chrY non-PAR, non-CpG | 88 | AAA A>C (69), AAC A>C (36), ACA C>A (63), ACG C>G (19), CCT C>G (141), GAT A>T (34), TAT A>C (50) |
| chrY non-PAR, CpG | 11 | ACG, GCG, TCG C>T (1 site each) |

The training sets themselves agree: identical observed totals, possible counts 0.006%
lower in v4.1.3 (the filtered-variant fix), and 6,866 cells going from missing to 0
observed. The coverage model also moved (intercept -0.145 → -0.137, slope unchanged). It
is fit on observed over plateau-expected counts at lower coverage, so it follows the
plateau change, and the newly counted zero cells enter it too.

</details>

<a id="s3"></a>
## 3. Transcripts with nothing observed

With #2294's fix, a group with no observed variants has 0 observed instead of missing, so
it gets an o/e, a LOEUF and a decile where v4.1.2 had none.

<a id="fig3"></a>

![Transcripts with nothing observed](figures/fixes/fig3_nothing_observed.png)

*Data: Ensembl MANE Select transcripts; a and b the 393 ranked only in v4.1.3, c all
18,411.*

- **a. The newly ranked transcripts split by size.** 101 land in decile 0: they have
  enough expected pLoF that observing none is significant. 209 land in decile 9: so few
  expected that the upper bound is high.
- **b. All 393 have 0 observed pLoF**, so LOEUF follows the expected count (one line on
  log scales), and the o/e CI lower bound is 0 for all 393 (gnomad_methods #865).
- **c. Fewer `no_exp_*` flags:** pLoF 986 → 593, missense 54 → 4, synonymous 70 → 5, as
  groups with nothing observed now get an o/e. `no_variants` is back, on 51 transcripts.
  The outlier flags barely move.

<details><summary>Click to expand: the numbers</summary>

Deciles of the 393 newly ranked MANE Select transcripts: 0: 101, 1: 23, 2: 19, 3: 9, 4: 1,
5: 7, 6: 6, 7: 9, 8: 9, 9: 209.

| Flag (MANE Select) | v4.1.2 | v4.1.3 |
|---|---|---|
| no_exp_lof | 986 | 593 |
| no_exp_mis | 54 | 4 |
| no_exp_syn | 70 | 5 |
| no_variants | 0 | 51 |
| outlier_lof | 7 | 7 |
| outlier_mis | 226 | 231 |
| outlier_syn | 267 | 271 |

</details>

<a id="s4"></a>
## 4. The other fixes

<a id="fig4"></a>

![The other fixes](figures/fixes/fig4_other_fixes.png)

*Data: a the 287 MANE Select transcripts whose pLoF possible count changed; b Ensembl
MANE Select transcripts; c the 1,717 transcripts whose `exome_prop_bp_AN90` changed; d
the 5 PAR-gene values that changed.*

- **a. Filtered variants above `max_af` no longer count as possible:** 287 MANE Select
  transcripts lose 1-5 pLoF possible variants (225 lose one), a median 0.31% of their
  count. Their LOEUF rises a median 0.93%, against 0.74% for the rest, and more in
  transcripts that lose a larger share (99th percentile +6.6%).
- **b. `lof_hc_lc.pLI` is no longer a copy of `lof.pLI`**: identical for all 17,425 in
  v4.1.2, for 7,989 of 17,818 now. HC+LC pLI ≥ 0.9: 3,531 → 3,636.
- **c. `exome_prop_bp_AN90` only falls** (median −0.066 where it changed); 2 non-MANE
  transcripts drop below 0.1 and gain `low_exome_coverage`.
- **d. PAR genes' segdup and LCR proportions double**, as the chrY copies no longer count
  in the denominator.

<details><summary>Click to expand: the numbers</summary>

| Relative LOEUF change, pLoF possible count changed | 1% | 10% | 50% | 90% | 99% |
|---|---|---|---|---|---|
| | -0.02% | +0.64% | +0.93% | +1.94% | +6.64% |

pLoF possible variants lost: 1 for 225 transcripts, 2 for 54, 3 for 5, 4 for 1, 5 for 2.

| PAR gene | Transcript | Field | v4.1.2 | v4.1.3 |
|---|---|---|---|---|
| IL9R (MANE Select) | ENST00000244174 | `exome_prop_segdup` | 0.491 | 0.982 |
| IL9R | ENST00000369423 | `exome_prop_segdup` | 0.479 | 0.957 |
| WASH6P | ENST00000359512 | `exome_prop_segdup` | 0.500 | 1.000 |
| IL9R (MANE Select) | ENST00000244174 | `exome_prop_LCR` | 0.011 | 0.022 |
| PPP2R3B | ENST00000381625 | `exome_prop_LCR` | 0.062 | 0.124 |

Also: one IFIT3 transcript's `exome_prop_segdup`/`_LCR` goes from missing to 0, and
`gene_flags` change for 2 transcripts, both non-MANE (the `low_exome_coverage` gains in c).

</details>

<a id="s5"></a>
## 5. LOEUF deciles

<a id="fig5"></a>

![LOEUF decile moves](figures/fixes/fig5_deciles.png)

*Data: the 17,425 Ensembl MANE Select transcripts ranked in both releases.*

- **a, b. 769 change decile, all by one.** Most moves come from the 393 newly ranked
  transcripts ([§3](#s3)), which land at both ends and push the rest toward the middle:
  163 move up, nearly all from deciles 0-3, and 606 move down, nearly all from deciles
  4-9.
- Without them the 0.74% rise would move few: ranking only the transcripts ranked in both
  releases (an approximation of the pipeline's cut) moves about 150 instead of about 700,
  evenly up and down.
- **Sanity check:** 17 well-known haploinsufficient genes keep their deciles (15 in
  decile 0, NF1 in 1, PTEN in 2), with LOEUF up 0-1%.

<details><summary>Click to expand: the known genes</summary>

| Gene | LOEUF v4.1.2 | LOEUF v4.1.3 | Decile |
|---|---|---|---|
| MED13L | 0.060 | 0.060 | 0 |
| KMT2A | 0.070 | 0.071 | 0 |
| STXBP1 | 0.099 | 0.100 | 0 |
| SCN1A | 0.107 | 0.108 | 0 |
| SYNGAP1 | 0.124 | 0.125 | 0 |
| ANKRD11 | 0.130 | 0.132 | 0 |
| KMT2D | 0.134 | 0.135 | 0 |
| NSD1 | 0.149 | 0.150 | 0 |
| CHD8 | 0.150 | 0.151 | 0 |
| SCN2A | 0.154 | 0.155 | 0 |
| EHMT1 | 0.157 | 0.158 | 0 |
| ARID1B | 0.192 | 0.193 | 0 |
| TSC2 | 0.196 | 0.197 | 0 |
| DYRK1A | 0.197 | 0.199 | 0 |
| FOXP1 | 0.235 | 0.236 | 0 |
| NF1 | 0.435 | 0.439 | 1 |
| PTEN | 0.597 | 0.603 | 2 |

SHANK3 is left out: it has no MANE Select transcript in either release.

</details>

---

## How this was made

- **Run:** `--version 4.1.3 --directory-post-fix final_fixes`, from `--prepare-context-ht`
  on, with v4.1.1's settings (including `--genetic-ancestry-groups afr amr eas nfe sas
  --include-downsamplings`) and every open PR merged.
- **Data:** `scripts/export_release_compare.py` (Dataproc) writes one slim table per
  release to `data/`. `scripts/compare_models.py` printed the plateau and coverage models
  and preprocessing globals into `data/models_and_globals.log`. The v4.1.1 and v4.1.3
  training sets are the pipeline's own TSV exports.
- **Analysis:** `scripts/analysis.py` (run from this folder) makes the figures in
  `figures/fixes/` and writes `figures/numbers.json`.
