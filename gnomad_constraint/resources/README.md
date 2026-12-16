# gnomad_constraint resources

This package wires every Hail Table produced by the constraint pipeline to a
canonical GCS path. The functions live in [resource_utils.py](resource_utils.py)
and the constants they consume live in [constants.py](constants.py).

This document is the schema reference for every **pipeline output** of the
constraint pipeline. The schemas were first captured with
`ht.describe()` from the v4.1.1 tables on GCS and have been updated by hand as the
pipeline changed, so the released v4.1.1 tables differ from them in places. For upstream **input**
resources (VEP context, sites,
coverage, methylation, GERP, GENCODE, `all_sites_an`) see
[`gnomad.resources.grch38`](https://github.com/broadinstitute/gnomad_methods/tree/main/gnomad/resources/grch38).

> **Scope.** This README documents v4.1.1. Older versions (`4.0`, `4.1`)
> follow the same general layout but partition some artifacts by
> genomic region (e.g. `*.autosome_par.ht`, `*.chrx_nonpar.ht`,
> `*.chry_nonpar.ht`). v4.1.1 keeps all regions in one Table and labels each
> site with a `genomic_region` annotation (`autosome_or_par`, `chrx_nonpar`, or
> `chry_nonpar`).

---

## Path conventions

Built by [`get_constraint_root`](resource_utils.py) and
[`get_constraint_data`](resource_utils.py):

```
gs://gnomad/v{version}/constraint/
├── preprocessed_data/
│   ├── gnomad.v{version}.annotated_context.ht
│   └── gnomad.v{version}.context.preprocessed.ht
├── mutation_rate/
│   └── gnomad.v{version}.mutation_rate.ht
├── training_data/
│   ├── gnomad.v{version}.constraint_training.ht
│   └── gnomad.v{version}.constraint_training.tsv.bgz
├── models/
│   ├── gnomad.v{version}.plateau.he
│   └── gnomad.v{version}.coverage.he
├── gencode/
│   ├── gencode_{GENCODE version}_with_versions.ht
│   └── gencode_cds_positions.no_y_par.ht
├── imported_data/
│   ├── gnomad.v{version}.dnm.ht
│   └── gnomad.v{version}.genomic_features13_1kb.ht
├── regional_rate/
│   ├── gnomad.v{version}.rr_site_features.ht
│   ├── gnomad.v{version}.rr_feature_screen.ht
│   ├── gnomad.v{version}.rr_training.ht
│   ├── gnomad.v{version}.rr_penalty_tuning.ht
│   ├── gnomad.v{version}.rr_models.ht
│   └── gnomad.v{version}.syn_dnm_rr_1kb.ht
├── apply_models/transcript_consequences/
│   ├── gnomad.v{version}.per_variant_expected.ht
│   ├── gnomad.v{version}.per_variant_expected.aggregated.ht
│   ├── gnomad.v{version}.aggregated_expected.ht
│   └── gnomad.v{version}.constraint_group.ht
├── metrics/
│   ├── gnomad.v{version}.gene_quality_metrics.ht
│   └── transcript_consequences/
│       ├── gnomad.v{version}.constraint_metrics_pre_rank.ht
│       └── gnomad.v{version}.constraint_metrics.ht
└── release/
    ├── gnomad.v{version}.constraint_metrics.ht
    ├── gnomad.v{version}.constraint_metrics.tsv.bgz
    ├── gnomad.v{version}.constraint_metrics.downsampling.tsv.bgz
    ├── gnomad.v{version}.loeuf_percentile_thresholds.tsv
    ├── gnomad.v{version}.mutation_rate.ht
    └── gnomad.v{version}.mutation_rate.tsv
```

Tests use `gs://gnomad-tmp/gnomad_v{version}_testing/constraint/...` (`test=True`).
This applies to every output, including the release files.
The two GENCODE checkpoints in `gencode/` are built on first use and reused after
that (`--overwrite` rebuilds them). They follow `--test` and
`--directory-post-fix` like the outputs, so a test run and a production run never
share them, and a production run reads none from the scratch bucket.
`--directory-post-fix` changes `constraint/` to `constraint_{post_fix}/`, and
`--path-post-fix` adds `.{post_fix}` before the file extension of training, model,
apply-models, metrics, and constraint-metrics release outputs. The rr imports
(§14-15) take neither post-fix, the rr model Tables (§16-19, 21) only the
directory post-fix, and the rr Table (§20) both.
`constraint_metrics.py --apply-regional-rr` adds `.rr` (after the path post-fix, if
any) to its outputs from the aggregated per-variant expected Table (§7) through the
constraint metrics (§10), so they sit beside the ones without rr. The release Table
(§12) and TSVs keep their standard names, so an rr run's release replaces one
without rr.
A `--gnocchi-rr` run adds `.gnocchi` (`RR_GNOCCHI_POST_FIX`, after the path
post-fix, if any) to its training set, penalty tuning, models and rr Table
(§17-20), and its `--apply-regional-rr` outputs, its release Table and TSVs
included, get `.rr_gnocchi`, so they sit beside the default rr run's and the
release. The site features (§16) and feature screen (§21) are shared.
Since the pipeline adds those tags itself, the last dot-separated part of a
`--path-post-fix` can't be `rr`, `rr_gnocchi` or `gnocchi`, and since
`per_variant_expected.aggregated` and `constraint_metrics.downsampling` are output
names, its first can't be `aggregated` or `downsampling`: either would give the run
a path that another run uses, so `get_constraint_resources` raises an error.

---

## Shared structures

Several tables carry identical **pipeline-parameter globals** that capture the
arguments used to produce them. They are written by
[`calculate_mu_by_downsampling`](../utils/constraint.py), [`build_models`](../utils/constraint.py),
and the apply-models steps:

### `calculate_mu_globals` — `struct`
Parameters passed to `calculate_mu_by_downsampling`.
- `freq_meta: array<dict<str,str>>` — frequency metadata entries (one per
  freq-array index): `{group: adj}` for the global adj entry plus one
  `{downsampling, group, pop}` entry per downsampling × genetic-ancestry-group.
- `ac_cutoff: int32` — variants with `AC > ac_cutoff` are excluded from mu
  calculation (typical value: 5).
- `min_cov: int32` — minimum mean genome coverage filter for mu sites (15).
- `max_cov: int32` — maximum mean genome coverage filter (60).
- `gerp_lower_cutoff: float64` — lower GERP bound for the mu site set (−3.9885).
- `gerp_upper_cutoff: float64` — upper GERP bound (2.6607).
- `genetic_ancestry_groups: array<str>` — gen-anc groups used for downsampling
  (`global, afr, amr, eas, nfe, sas`).
- `downsampling_level: int32` — the downsampling size used for the canonical
  mu calculation (1000).
- `downsampling_idx: int32` — index into the parallel freq arrays whose entry
  was used as `mu_snp` (the global×1000 entry).
- `most_severe_consequence: array<str>` — VEP `most_severe_consequence` values
  retained as putatively neutral for mu fitting
  (`intron_variant`, `intergenic_variant`).

### `build_models_globals` — `struct`
Parameters passed to the plateau/coverage model fit.
- `synonymous_transcript_filter_field: str` — transcript filter used when
  selecting synonymous training variants (e.g. `canonical`).
- `low_cov_cutoff: int32` — sites at or below this coverage are left out of the
  low-coverage model (19 for v4.1.x and the pipeline default; 0 when
  `prepare_ht_for_constraint_calculations` is called with no low cutoff).
- `high_cov_cutoff: int32` — coverage at or above this is the high-coverage
  regime that the plateau model is fit to (90).
- `upper_cov_cutoff: int32` — upper bound for the coverage model fit (nullable).
- `skip_coverage_model: bool` — whether the coverage model fit was skipped.

### `apply_models_globals` — `struct`
Carries the previous two plus the fitted models (after `--apply-models-*`).
- `low_cov_cutoff`, `high_cov_cutoff`, `skip_coverage_model` — as above.
- `exome_coverage_metric: str` — the `--exome-coverage-metric` used for
  `exomes_coverage` (`AN_percent`, `median`, or `AN`). The cutoffs are in its
  units, and `--compute-gene-quality-metrics` requires `AN_percent`.
- `plateau_models` — the fitted plateau models (§5), exponential
  (`dict<struct{genomic_region: str}, array<struct{c: float64, c0: float64, k: float64}>>`,
  the default) or linear
  (`dict<struct{cpg: bool, genomic_region: str}, array<array<float64>>>`,
  `[intercept, slope]`). Each value is an array parallel to `exomes_freq_meta` (one
  fit per frequency entry).
- `coverage_model: array<float64>` — `[intercept, slope]` of the coverage
  correction regression.
- `log10_coverage: bool` — whether the coverage model is in log10 space.
- `groupings: tuple(str×7)` or `array<str>` — the field names used to group
  variants when applying models (annotation, modifier, gene, gene_id,
  transcript, canonical, mane_select). Stored as a tuple on the per-variant
  path, as an array on the aggregated path.

### Other shared globals
- `exomes_freq_meta: array<dict<str,str>>` — frequency metadata of the exomes
  freq array (one entry per `(downsampling, gen_anc)`).
- `genetic_ancestry_groups: array<str>` — copy of the gen-anc groups list.
- `downsamplings: array<int32>` — ordered list of downsampling sizes the freq
  array covers (e.g. `[10, 20, ..., 1000, ...]`).
- `max_af: float64` — full-dataset adj AF cap for observed and possible
  variants, applied to every freq entry.

---

# Pipeline output tables

Each section below lists the **canonical path**, the **key**, the **globals**
and the **row fields** with sub-struct expansion. Producing function is the
`--<step>` flag of one of the [pipeline scripts](../pipeline/).

---

## 1. `annotated_context.ht`

The fully annotated universe of all possible single-nucleotide substitutions
in the genome, produced by `--prepare-context-ht` /
[`prepare_context_ht`](../utils/constraint.py).

- **Path:** `gs://gnomad/v{version}/constraint/preprocessed_data/gnomad.v{version}.annotated_context.ht`
- **Resource fn:** [`get_annotated_context_ht`](resource_utils.py)
- **Key:** `locus`, `alleles`

### Globals
- `grange: array<int32>` — methylation-level grange bin edges (10 bins).
- `vep_help: str` — captured `vep --help` text from the run that annotated VEP.
- `vep_config: str` — JSON-serialized VEP runner config (cache version, plugins,
  command).
- `version: str` — gnomAD version string.
- `an_globals: struct{exomes, genomes}` — AN strata metadata (from
  [`all_sites_an`](https://github.com/broadinstitute/gnomad_methods)) for each data type:
  - `strata_sample_count: array<int32>` — sample count for each strata index.
  - `strata_meta: array<dict<str,str>>` — strata key (e.g. `{group: adj, gen_anc: afr}`).
- `freq_globals: struct{exomes, genomes}` — frequency strata metadata:
  - `exomes.freq_meta_sample_count: array<int32>`
  - `exomes.freq_meta: array<dict<str,str>>`
  - `genomes.freq_meta: array<dict<str,str>>`

### Rows
- `locus: locus<GRCh38>`
- `alleles: array<str>` — `[ref, alt]` of one SNV.
- `context: str` — trinucleotide context (ref-strand-collapsed via
  gnomad_methods' `collapse_strand`: rows with G/T ref are reverse-complemented and
  `was_flipped` is set true).
- `vep: struct` — minimal VEP output kept for constraint:
  - `most_severe_consequence: str`
  - `transcript_consequences: array<struct>` — per-transcript VEP entries with
    `transcript_id, gene_id, gene_symbol, biotype, most_severe_consequence,
    mane_select, canonical, lof, lof_flags, sift_score, polyphen_score,
    domains, uniprot_isoform, amino_acids, codons`.
- `ref: str`, `alt: str` — ref-strand-collapsed alleles.
- `was_flipped: bool` — `true` if the original ref was G or T and
  ref/alt/context were reverse-complemented.
- `transition: bool` — purine↔purine or pyrimidine↔pyrimidine.
- `cpg: bool` — variant is in a CpG dinucleotide context.
- `mutation_type: str` — coarse mutation type (e.g. `CpG`, `non-CpG transition`,
  `transversion`).
- `mutation_type_model: str` — mutation-type label used as the model group.
- `methylation_level: int32` — discretized methylation level (0–`len(grange)-1`).
- `gerp: float64` — GERP RS score at the locus.
- `coverage: struct{exomes, genomes}` — coverage from gnomAD coverage HT:
  - `<dt>.mean: float64`, `<dt>.median_approx: int32`.
- `AN: struct{exomes: int64, genomes: int64}` — global-adj allele number from
  [`all_sites_an`](https://github.com/broadinstitute/gnomad_methods).
- `freq: struct{exomes, genomes}` — per-downsampling allele freqs from the
  sites table. Each entry is `array<struct{AC, AF, AN, homozygote_count}>`
  parallel to `freq_globals.<dt>.freq_meta`. (Note: exomes
  `homozygote_count` is `int64`, genomes `int32`.)
- `filters: struct{exomes: set<str>, genomes: set<str>}` — site filters
  inherited from the corresponding release sites table.
- `genomic_region: str` — `autosome_or_par`, `chrx_nonpar`, or `chry_nonpar`.
- `adj_r: float64` — per-context regional depletion correction (see
  `adj_r.ht`).
- `syn_adj_r: float64` — synonymous-DNM variant of `adj_r` (see `syn_adj_r.ht`).
- `sfs_bin: int32` — site-frequency-spectrum bin assigned in
  [`prepare_context_ht`](../utils/constraint.py) from `SFS_BIN_CUTOFFS` (0 if AF
  is missing; otherwise index of first cutoff `af_expr <= cutoff` is true).

---

## 2. `context.preprocessed.ht`

Context joined with exomes/genomes frequency, coverage, AN, and the
pre-computed mu inputs (`compute_mu`, `calibrate_mu` structs). Produced by the
`--preprocess-data` step /
[`prepare_ht_for_constraint_calculations`](../utils/constraint.py) — the shared
upstream input for nearly every downstream step.

- **Path:** `gs://gnomad/v{version}/constraint/preprocessed_data/gnomad.v{version}.context.preprocessed.ht`
- **Resource fn:** [`get_preprocessed_ht`](resource_utils.py)
- **Key:** `locus`, `alleles`

### Globals
`calculate_mu_globals`, `build_models_globals`, `apply_models_globals`,
`exomes_freq_meta`, `genetic_ancestry_groups`, `downsamplings`, `max_af` —
see [Shared structures](#shared-structures).

### Rows
Carries every annotated_context row field *except* `freq` (which is split
into `compute_mu.genomes_freq` / `calibrate_mu.exomes_freq`), plus:
- `exomes_coverage: int32` — exome coverage from `get_exome_coverage_expr`,
  set by `--exome-coverage-metric`: the percent of exome samples with a
  genotype (`AN_percent`, the default), the median coverage (`median`), or the
  allele number (`AN`). It isn't clamped; the model coverage cutoffs are
  applied to it when assigning `build_model` and `apply_model`.
- `compute_mu: struct` — fields used to fit the mutation-rate model on the
  *genome* SNVs:
  - `genomes_freq: array<struct{AC, AF, AN, homozygote_count}>` — genomes freq
    array (parallel to `calculate_mu_globals.freq_meta`). No later step reads
    it; it is kept for analyses that start from this Table.
  - `observed_variants: array<int32>` — observed counts (one per freq entry).
  - `possible_variants: int32` — count of possible SNVs at this site (always 1
    for context rows; used by aggregation).
- `calibrate_mu: struct` — fields used to *apply* mu (i.e. calibrate by
  comparison to *exome* SNVs):
  - `exomes_freq: array<struct{AC, AF, AN, homozygote_count}>` — exomes freq
    array (parallel to `exomes_freq_meta`), missing for variants that fail the
    exome filters. No later step reads it; it is kept for analyses that start
    from this Table.
  - `observed_variants: array<int32>` — 1 for each freq entry where the
    variant has AC > 0, if its full-dataset adj AF is at most `max_af` (the
    same rarity test for every entry, so small downsamplings can observe
    variants).
  - `possible_variants: int32`
  - `build_model: struct{high_or_low_coverage: str, model_group: struct{cpg: bool, genomic_region: str}}`
    — which plateau model bucket this row was fit into.
  - `apply_model: struct{high_or_low_coverage: str, model_group: struct{cpg: bool, genomic_region: str}}`
    — which plateau model bucket this row will be evaluated against.

---

## 3. `mutation_rate.ht`

Per-context mutation rate, produced by `--calculate-mutation-rate` /
[`calculate_mu_by_downsampling`](../utils/constraint.py).

- **Path:** `gs://gnomad/v{version}/constraint/mutation_rate/gnomad.v{version}.mutation_rate.ht`
- **Resource fn:** [`get_mutation_ht`](resource_utils.py)
- **Key:** `context`, `ref`, `alt`, `methylation_level` (the `MU_GROUPING`)

### Globals
`calculate_mu_globals`, `build_models_globals`, `apply_models_globals`,
`exomes_freq_meta`, `genetic_ancestry_groups`, `downsamplings`, `max_af` —
see [Shared structures](#shared-structures).

### Rows
- `context: str`, `ref: str`, `alt: str`, `methylation_level: int32` — key.
- `observed_variants: array<int64>` — observed counts per freq-meta entry.
- `possible_variants: int64` — count of possible SNVs of this trinucleotide
  context/substitution.
- `proportion_observed: array<float64>` — `observed / possible` per freq entry.
- `mu: array<float64>` — scaled mutation rate per freq entry.
- `mu_snp: float64` — scalar mutation rate at the canonical
  `(global, downsampling=downsampling_level)` index (typically global×1000).
- `transition: bool`, `cpg: bool`, `mutation_type: str`, `mutation_type_model: str`
  — mutation-type annotations propagated from
  [`annotate_mutation_type`](../utils/constraint.py).

---

## 4. `constraint_training.ht`

Training set for plateau / coverage model fit. Produced by
`--create-training-set` from synonymous high-coverage SNVs.

- **Path:** `gs://gnomad/v{version}/constraint/training_data/gnomad.v{version}.constraint_training.ht`
- **Resource fn:** [`get_training_dataset`](resource_utils.py)
- **Key:** `context, ref, alt, methylation_level, cpg, transition, mutation_type, mutation_type_model, genomic_region, build_model, exomes_coverage`

### Globals
Same shared pipeline parameter globals as `mutation_rate.ht`.

### Rows
- `context`, `ref`, `alt`, `methylation_level` — substitution / methylation key.
- `cpg`, `transition`, `mutation_type`, `mutation_type_model` — mutation-type annotations.
- `genomic_region: str` — `autosome_or_par` / `chrx_nonpar` / `chry_nonpar`.
- `build_model: struct{high_or_low_coverage: str, model_group: struct{cpg: bool, genomic_region: str}}`
  — the coverage band and (cpg × region) group of this row. The linear plateau models
  are fit per group, the exponential ones per region.
- `exomes_coverage: int32` — exome coverage, as in §2; rows are grouped by it.
- `observed_variants: array<int64>` — aggregated observed SNV counts per freq entry.
- `possible_variants: int64` — aggregated possible SNV count.
- `mu_snp: float64` — joined-in mu_snp for this (context, ref, alt, methylation).

A `tsv.bgz` mirror of this table is written to the same directory.

---

## 5. `plateau.he` and `coverage.he`

Fitted Hail Expressions produced by `--build-models` / gnomad_methods'
`build_models`. These are *not* tables — they are
pickled Hail expressions reread by `apply_models_globals`.

- **Paths:**
  - `gs://gnomad/v{version}/constraint/models/gnomad.v{version}.plateau.he`
  - `gs://gnomad/v{version}/constraint/models/gnomad.v{version}.coverage.he`
- **Resource fn:** [`get_models`](resource_utils.py)

### Types and meaning
- `plateau.he` — the plateau models, which give the proportion of possible variants
  observed at a site from its `mu_snp`, in the form set by `--plateau-model-form`.
  The apply steps read the form from the type, so models of either form apply:
  - exponential (the default):
    `dict<struct{genomic_region: str}, array<struct{c: float64, c0: float64, k: float64}>>`
    — for each genomic region, a model of `1 - c - c0 * exp(-k * mu_snp)` per
    frequency entry, fit by binomial maximum likelihood to the high coverage
    synonymous sites of each context, substitution, and methylation level
    (gnomad_methods `build_models`). It levels off at `1 - c` at high mutation
    rates, so CpG and non-CpG sites share a model. `k` is per unit of `mu_snp`
    (`k * 1e-8` is per 1e-8).
  - linear (`--plateau-model-form linear`, as for v4.1.2 and earlier):
    `dict<struct{cpg: bool, genomic_region: str}, array<array<float64>>>` — for each
    (cpg, genomic_region) bucket, an `[intercept, slope]` per frequency entry.

  Each value is a list parallel to `exomes_freq_meta` (one entry per exome frequency
  index). The global-adj fit is at the index of `{group: adj}` in `exomes_freq_meta`;
  `calculate_mu_globals.downsampling_idx` instead indexes the genome mutation rates.
- `coverage.he : struct{coefficients: array<float64>, log10_coverage: bool}` —
  `coefficients` is the `[intercept, slope]` of the linear regression mapping
  exome coverage (`--exome-coverage-metric`), or its log10 when
  `log10_coverage` is True, to the multiplicative coverage correction in the
  low-coverage regime. The apply steps use the saved scale. Models built before
  the scale was saved, including v4.1.1, are only the `array<float64>` of
  coefficients, and are applied on the scale set by
  `--use-logarithmic-coverage-model`. For these, the apply steps raise an error
  if the model's correction at the high coverage cutoff is further from 1 on
  that scale than on the other.

These expressions are read back into `apply_models_globals.plateau_models`,
`apply_models_globals.coverage_model` (the coefficients), and
`apply_models_globals.log10_coverage` on every downstream apply step.

---

## 6. `per_variant_expected.ht`

Per-SNV expected counts, produced by `--apply-models-per-variant`. One row per
locus×allele pair, exploded through `transcript_consequences`. It keeps every
preprocessed field and every consequence, including the non-coding ones that
`--aggregate-per-variant-expected` drops, because downstream analyses read this
Table directly.

- **Path:** `gs://gnomad/v{version}/constraint/apply_models/transcript_consequences/gnomad.v{version}.per_variant_expected.ht`
- **Resource fn:** [`get_per_variant_expected_dataset`](resource_utils.py)
- **Key:** `locus`, `alleles`

### Globals
`calculate_mu_globals`, `build_models_globals`, `apply_models_globals` (now
populated with `plateau_models` and `coverage_model`), `exomes_freq_meta`,
`genetic_ancestry_groups`, `downsamplings`, `max_af`.

### Rows
All preprocessed-context fields (`locus, alleles, context, ref, alt,
was_flipped, transition, cpg, mutation_type, mutation_type_model,
methylation_level, gerp, coverage, AN, filters, genomic_region, adj_r,
syn_adj_r, sfs_bin, exomes_coverage, compute_mu, calibrate_mu`) plus the
applied-model fields:
- `annotation: str` — VEP `most_severe_consequence` for this transcript row.
- `modifier: str` — finer-grained consequence sub-class (e.g. LOFTEE HC/LC,
  `missense_variant` modifier, etc.).
- `gene: str`, `gene_id: str`, `transcript: str` — VEP transcript identity.
- `canonical: bool`, `mane_select: bool` — transcript flags.
- `mu_snp: float64` — joined per-context mu (scalar).
- `mu: float64` — `mu_snp * possible_variants * coverage_correction` (the
  per-variant mu mass, with the coverage correction).
- `predicted_proportion_observed: array<float64>` — plateau-applied predicted
  observed proportion per freq entry (one element per `freq_meta` row).
- `expected_variants: array<float64>` — `predicted_proportion_observed *
  possible * coverage_correction` per freq entry.
- `coverage_correction: float64` — coverage-model multiplicative correction
  evaluated at this row's `exomes_coverage`.

---

## 7. `per_variant_expected.aggregated.ht`

Sum of `per_variant_expected.ht` over variants within each
`(annotation, modifier, gene, gene_id, transcript, canonical, mane_select)`
tuple. Produced by `--aggregate-per-variant-expected`.

- **Path:** `gs://gnomad/v{version}/constraint/apply_models/transcript_consequences/gnomad.v{version}.per_variant_expected.aggregated.ht`
- **Resource fn:** [`get_aggregated_per_variant_expected`](resource_utils.py)
- **Key:** `annotation, modifier, gene, gene_id, transcript, canonical, mane_select`

### Globals
Identical pipeline-parameter globals as `per_variant_expected.ht`. With
`--apply-regional-rr`, also `regional_rr_globals`, a copy of the rr Table's
`rr_globals`: `ridge_penalty: float64` (ridge penalty of the rr models),
`feature_selection: str` (how their features were chosen, §17), `normalized: bool`
(whether rr was normalized),
`normalization_factors: dict<str, float64>` (per-context factor rr was divided by;
empty when it wasn't normalized), `training_sites: struct` (how the rr training
sites were chosen, §16), `no_model_contexts: array<str>` and
`non_converged_contexts: array<str>` (contexts with no model, because no feature
was selected or the fit had too few usable sites, or whose model
didn't converge, which get rr 1), `per_variant_apply_models_globals: struct` (the `apply_models_globals` of the
per-variant expected Table rr was normalized on) and `per_variant_row_count: int64`
(that Table's row count); `--apply-regional-rr` stops with an error if either differs
from the per-variant expected Table being aggregated, or if the rr models changed
after rr was computed from them (§20).

### Rows
- `annotation, modifier, gene, gene_id, transcript, canonical, mane_select` — key.
- `mu_snp: float64` — summed `mu_snp * possible_variants` (i.e. total per-context
  mu mass over the bucket; despite the name, this is no longer a per-SNV rate).
- `mu: float64` — summed per-variant `mu` (`mu_snp * possible *
  coverage_correction` over the bucket).
- `observed_variants: array<int64>` — summed observed counts per freq entry.
- `possible_variants: int64` — total possible SNV count in the bucket.
- `predicted_proportion_observed: array<float64>` — `Σ predicted_proportion_observed
  · possible` (note: weighted by `possible`, divide by `possible_variants` to
  recover the bucket-mean fraction).
- `coverage_correction: float64` — `Σ coverage_correction · possible`.
- `expected_variants: array<float64>` — summed expected counts per freq entry.
  With `--apply-regional-rr`, each variant's expected counts are first multiplied
  by the rr of its window and context (`adj_r[context]` of the rr Table, keyed by
  `interval`), or by 1 where there is none.

---

## 8. `aggregated_expected.ht`

Alternative path: aggregate *first*, then apply models. Produced by
`--apply-models-aggregated` and has the same schema as
`per_variant_expected.aggregated.ht`.

- **Path:** `gs://gnomad/v{version}/constraint/apply_models/transcript_consequences/gnomad.v{version}.aggregated_expected.ht`
- **Resource fn:** [`get_aggregated_expected`](resource_utils.py)
- **Key:** identical to §7.

### Globals
Same as §7, except `apply_models_globals.groupings` is `array<str>` (rather
than `tuple(str×7)`) because aggregation happens before per-variant grouping.

### Rows
Identical to §7. Use this table to compare aggregate-before-apply vs.
apply-then-aggregate (§7) results; the canonical downstream input is §7.

---

## 9. `constraint_group.ht`

Pre-metric per-transcript table organized into constraint groups (`syn`, `mis`,
`lof_classic`, `lof_hc_lc`, `lof_hc`, plus any additional groupings). Produced by
`--aggregate-by-constraint-groups` /
[`aggregate_by_constraint_groups`](../utils/constraint.py).

- **Path:** `gs://gnomad/v{version}/constraint/apply_models/transcript_consequences/gnomad.v{version}.constraint_group.ht`
- **Resource fn:** [`get_constraint_group_ht`](resource_utils.py)
- **Key:** `gene, gene_id, transcript, canonical, mane_select`

### Globals
Pipeline-parameter globals (same as §7) plus:
- `constraint_group_meta: array<dict<str,str>>` — one dict per
  `constraint_groups[i]` describing the group's filter: `{csq_set: syn}`,
  `{csq_set: mis}`, `{lof: classic}` (stop gained, splice donor, and splice
  acceptor variants), `{lof: hc_lc}` (LOFTEE HC or LC), and `{lof: hc}`
  (LOFTEE HC). Position in this array matches position in the row-level
  `constraint_groups` array.

### Rows
- `gene, gene_id, transcript, canonical, mane_select` — key.
- `constraint_groups: array<struct>` — one element per metadata entry in
  `constraint_group_meta`, each carrying summed counts:
  - `mu_snp: float64` — `Σ mu_snp · possible` over variants in this group.
  - `mu: float64` — `Σ mu` (i.e. `Σ mu_snp · possible · coverage_correction`).
  - `possible_variants: int64` — total possible SNVs.
  - `coverage_correction: float64` — `Σ coverage_correction · possible`.
  - `oe_info: array<struct{observed_variants: int64, predicted_proportion_observed: float64, expected_variants: float64}>`
    — one entry per freq-meta index. `observed_variants` is the summed
    observed count, `expected_variants` is the summed predicted expected
    count, and `predicted_proportion_observed` is the `Σ ppo·possible` sum.
- `no_variants: bool` — true if the `syn`, `mis`, and `lof_hc` groups have zero
  observed variants at the global-adj index. Rows with no observed and no
  expected variants in any group are dropped.

---

## 10. `constraint_metrics.ht` (internal)

Per-transcript metrics: pLI (LoF groups), OE confidence intervals (two estimators),
raw and standardized z-scores, percentile/decile/sextile bins. Produced by
`--compute-constraint-metrics`. This is the *internal* metrics table; the
public release table (§12) is a renamed/flattened projection.

- **Path:** `gs://gnomad/v{version}/constraint/metrics/transcript_consequences/gnomad.v{version}.constraint_metrics.ht`
- **Resource fn:** [`get_constraint_metrics_dataset`](resource_utils.py)
- **Key:** `gene, gene_id, transcript, canonical, mane_select`

### Globals
Pipeline-parameter globals (as §9) plus:
- `constraint_group_meta` — see §9.
- `sd_raw_z: array<float64>` — per-constraint-group standard deviation of the
  raw z-statistic across all transcripts (parallel to `constraint_group_meta`).
  Used to scale `z_raw → z_score`.
- `percentile_thresholds: struct` — exact cutoffs of the adj
  `oe_ci_gamma.upper` distribution over MANE Select transcripts with no
  `constraint_flags`. With n values and K bins, cutoff k is the value at
  0-based rank ⌈k·n/K⌉, so on that set the threshold bins match rank-based
  bins apart from ties. One sub-struct per metric:
  - `syn`, `mis`, `lof: struct{percentile: array<float64>, decile: array<float64>, sextile: array<float64>}`
    — each granularity's boundary values (e.g.
    `percentile_thresholds.lof.decile[0]` = 10th-percentile of LOEUF upper).

### Rows
- `gene, gene_id, transcript, canonical, mane_select` — key.
- `constraint_groups: array<struct>` — one element per group (parallel to
  `constraint_group_meta`). Each element extends §9's struct:
  - `mu_snp`, `mu`, `possible_variants`, `coverage_correction` — as in §9.
  - `oe_info: array<struct>` — extended with metric fields:
    - `observed_variants: int64`, `predicted_proportion_observed: float64`,
      `expected_variants: float64`
    - `oe: float64` — `observed / expected` ratio.
    - `oe_ci_discretized_poisson: struct{lower: float64, upper: float64}` — OE
      CI using a discretized-Poisson estimator.
    - `oe_ci_gamma: struct{lower: float64, upper: float64}` — OE CI using a
      Gamma estimator (the LOEUF estimator). For both CIs, `lower` is 0 when
      `observed_variants` is 0 and `expected_variants` is above 0.
    - `z_raw: float64` — `(expected - observed) / sqrt(expected)`, so it is
      positive when there are fewer variants than expected.
  - `flags: set<str>` — per-group QC flags: `no_exp_{syn,mis,lof}` when the
    expected count is missing or 0, and `outlier_{syn,mis,lof}` when `z_raw`
    is outside the group's outlier thresholds. Every LoF group uses the `lof`
    name and thresholds.
  - `z_score: float64` — `z_raw / sd_raw_z[group_idx]`, taken at the
    canonical (global-adj) freq index.
  - `pNull: float64`, `pRec: float64`, `pLI: float64` — pNull / pRec / pLI
    scores computed from this group's global-adj observed / expected via
    [`compute_pli`](https://github.com/broadinstitute/gnomad_methods). Defined
    only for the groups in `RELEASE_GROUPS_WITH_PLI` (`lof_hc`, `lof_hc_lc`);
    missing for every other group.
  - `oe_ci_discretized_poisson_rank: struct` and `oe_ci_gamma_rank: struct` —
    rank/bin annotations for the `upper` bound of each CI:
    - `upper_rank: int64` — 0-based ascending rank within the group.
    - `upper_bin_percentile: int32` — percentile bin (0–99).
    - `upper_bin_decile: int32` — decile bin (0–9).
    - `upper_bin_sextile: int32` — sextile bin (0–5).
- `no_variants: bool` — as §9.
- `constraint_flags: set<str>` — transcript-level QC flags: the union of the
  `syn`, `mis`, and `lof_hc` groups' `flags` (the `no_exp_*` and `outlier_*`
  flags), plus `no_variants` when `no_variants` is true. Flagged transcripts are
  left out of the percentile thresholds.
- `constraint_bins: struct{percentile, decile, sextile}` — convenience bins
  per metric, where each is `struct{syn: int32, mis: int32, lof: int32}`.
- `gene_quality_metrics: struct` — joined-in from §11:
  - `exome_prop_bp_AN90: float64` — fraction of transcript CDS bp with
    exome AN ≥ 90% of max. CDS bp with no exome AN count as not covered.
  - `exome_mean_AS_MQ: float64` — mean AS_MQ over the transcript.
  - `exome_prop_segdup: float64` — fraction of transcript CDS in segmental
    duplications.
  - `exome_prop_LCR: float64` — fraction in low-complexity regions.
- `gene_flags: set<str>` — joined-in from §11 (`low_exome_coverage`,
  `low_exome_mapping_quality`).
- `level: str`, `transcript_type: str`, `chromosome: str`,
  `start_position: int32`, `end_position: int32`,
  `gene_id_version: str`, `transcript_id_version: str`,
  `cds_length: int64`, `num_coding_exons: int64` — GENCODE annotations.

---

## 11. `gene_quality_metrics.ht`

Per-transcript coverage / mapping-quality and region-overlap metrics. Produced
by `--compute-gene-quality-metrics`.

- **Path:** `gs://gnomad/v{version}/constraint/metrics/gnomad.v{version}.gene_quality_metrics.ht`
- **Resource fn:** [`get_gene_quality_metrics_ht`](resource_utils.py)
- **Key:** `transcript`

### Globals
*(none)*

### Rows
- `transcript: str` — key.
- `gene_quality_metrics: struct{exome_prop_bp_AN90, exome_mean_AS_MQ, exome_prop_segdup, exome_prop_LCR}`
  — see §10 for the individual fields.
- `gene_flags: set<str>` — transcript-level flags derived from the above:
  `low_exome_coverage` when `exome_prop_bp_AN90` < 0.1, and
  `low_exome_mapping_quality` when `exome_mean_AS_MQ` < 50.

---

## 12. `release/constraint_metrics.ht`

Public-release flattened constraint table. One row per
`(gene, gene_id, transcript, canonical, mane_select)`. Produced by
`--prepare-release` from §10 by renaming/selecting fields per the
`RELEASE_*` constants in [constants.py](constants.py).

- **Path:** `gs://gnomad/v{version}/constraint/release/gnomad.v{version}.constraint_metrics.ht`
- **Resource fn:** [`get_release_constraint_ht`](resource_utils.py)
- **Key:** `gene, gene_id, transcript, canonical, mane_select`
- A flat **TSV** (`constraint_metrics.tsv.bgz`), a **downsampling TSV**
  (`constraint_metrics.downsampling.tsv.bgz`), and a **LOEUF percentile
  thresholds TSV** (`loeuf_percentile_thresholds.tsv`) are exported alongside.

### Globals
- `version: str` — gnomAD release version (e.g. `4.1.1`).
- `calculate_mu_params: struct` — release-cleaned subset of
  `calculate_mu_globals` (drops `freq_meta`, `genetic_ancestry_groups`,
  `downsampling_idx`):
  - `ac_cutoff, min_cov, max_cov, gerp_lower_cutoff, gerp_upper_cutoff,
    downsampling_level, most_severe_consequence`.
- `build_models_params: struct{low_cov_cutoff, high_cov_cutoff, upper_cov_cutoff}`
  — release-cleaned `build_models_globals` (drops
  `synonymous_transcript_filter_field`, `skip_coverage_model`).
- `apply_models_params: struct{low_cov_cutoff, high_cov_cutoff, exome_coverage_metric, plateau_models, coverage_model, log10_coverage}`
  — release-cleaned `apply_models_globals` (drops `skip_coverage_model`,
  `groupings`).
- `downsamplings: struct{global, afr, amr, eas, nfe, sas}` — each is
  `array<int32>` of downsampling sizes present for that gen-anc group
  (parallel to the per-row `gen_anc_obs.<group>` / `gen_anc_exp.<group>`
  arrays).
- `max_af: float64` — full-dataset adj AF cap for observed and possible
  variants, applied to every freq entry.
- `sd_raw_z: struct{syn, mis, lof_hc_lc, lof}` — per-release-group `sd_raw_z`
  (re-keyed from positional array to named struct via `RELEASE_GROUP_RENAMES`,
  which maps internal `lof_hc → lof` for release).
- `loeuf_percentile_thresholds: struct{percentile, decile, sextile}` — LOEUF
  upper-bound thresholds at each granularity (copied from
  `percentile_thresholds.lof` in §10).
- `regional_rr_params: struct` — only when the expected counts were adjusted with
  `--apply-regional-rr`; `regional_rr_globals` (§7) without
  `per_variant_apply_models_globals` and `per_variant_row_count`.

### Rows
Key + GENCODE annotations + per-group structs:

- `gene, gene_id, transcript, canonical, mane_select` — key.
- `transcript_version: str` (renamed from `transcript_id_version`),
  `transcript_type: str`,
  `transcript_level: str` (renamed from `level`),
  `chromosome: str`, `start_position: int32`, `end_position: int32`,
  `cds_length: int64`, `num_coding_exons: int64`.
- `gene_quality_metrics: struct{exome_prop_bp_AN90, exome_mean_AS_MQ, exome_prop_segdup, exome_prop_LCR}`
  — see §10.
- `gene_flags: set<str>`, `constraint_flags: set<str>` — propagated from §10/§11.

Each constraint group is exposed as a named struct (group names from
`RELEASE_GROUP_NAMES`):

- `syn: struct` — synonymous constraint (fields below).
- `mis: struct` — missense constraint.
- `lof_hc_lc: struct` — pLoF (LOFTEE HC + LC).
- `lof: struct` — pLoF (LOFTEE HC only; renamed from internal `lof_hc`). This
  is the canonical LOEUF group.

**Common sub-fields** on every `{syn,mis,lof_hc_lc,lof}` struct
(`RELEASE_CG_SELECT` order):

- `mu: float64` — total mu mass for this group, without the coverage
  correction: the internal `mu_snp` sum, renamed per `RELEASE_CG_RENAME`. It
  replaces the internal `mu`, which includes the coverage correction.
- `possible: int64` — total possible SNVs (from `possible_variants`).
- `obs: int64` — observed SNV count at the global-adj index.
- `exp: float64` — expected SNV count at the global-adj index.
- `oe: float64` — `obs / exp`.
- `z_raw: float64` — raw z-statistic.
- `z_score: float64` — `z_raw / sd_raw_z[<group>]`.
- `oe_ci: struct{lower: float64, upper: float64}` — OE confidence interval.
  Every group uses the Gamma CI (`oe_ci_gamma` in §10; for `lof` this is the
  LOEUF). `lof` **additionally** carries rank fields on `oe_ci` (the only group
  in `RELEASE_GROUPS_WITH_RANK`):
    - `upper_rank: int64` — 0-based rank by `oe_ci.upper` ascending.
    - `upper_bin_percentile: int32` — percentile bin (0–99).
    - `upper_bin_decile: int32` — decile bin (0–9; LOEUF decile).
    - `upper_bin_sextile: int32` — sextile bin (0–5).
- `gen_anc_obs: struct{global, afr, amr, eas, nfe, sas}` — per-genetic-ancestry
  observed counts. Each field is `array<int64>` parallel to
  `downsamplings.<group>`.
- `gen_anc_exp: struct{global, afr, amr, eas, nfe, sas}` — per-genetic-ancestry
  expected counts. Each field is `array<float64>` parallel to
  `downsamplings.<group>`.

**Additional sub-fields on `lof_hc_lc` and `lof`** (`RELEASE_GROUPS_WITH_PLI`):
- `pLI: float64`, `pNull: float64`, `pRec: float64` — probability of being
  loss-of-function intolerant / null / recessive (Lek et al. 2016).

---

## 13. `release/mutation_rate.ht`

Public-release mutation rate. Produced by `--prepare-release-mutation-rate`
from §3 by selecting/renaming.

- **Path:** `gs://gnomad/v{version}/constraint/release/gnomad.v{version}.mutation_rate.ht`
- **Resource fn:** [`get_release_mutation_ht`](resource_utils.py)
- **Key:** `context, ref, alt, methylation_level`
- A TSV mirror is exported to `release/gnomad.v{version}.mutation_rate.tsv`.

### Globals
- `version: str`.
- `calculate_mu_params: struct{ac_cutoff, min_cov, max_cov, gerp_lower_cutoff,
  gerp_upper_cutoff, downsampling_level, most_severe_consequence}` —
  release-cleaned `calculate_mu_globals`.

### Rows
- `context, ref, alt, methylation_level` — key.
- `mu: float64` — scalar mu at the canonical downsampling index (renamed from
  `mu_snp`).
- `cpg: bool`, `transition: bool`, `mutation_type: str` — mutation-type tags.

---

# Regional mutation rate tables

Tables used to compute the regional mutation rate (rr): the outputs of
the `--import-dnms` and `--import-genomic-features` steps of
[prepare_data.py](../pipeline/prepare_data.py) (§14-15), the rr model steps of
[expected_models.py](../pipeline/expected_models.py) (§16-19, and the optional
feature screen, §21), and `--compute-rr` in
[expected_counts.py](../pipeline/expected_counts.py) (§20).

The genomic feature columns are named `{feature}_{scale}` for the 13 features in
`GENOMIC_FEATURES` (`dist2telo, dist2cent, GC_content, LCR, SINE, LINE,
recomb_male, recomb_female, met_sperm, Nucleosome, cDNM_maternal_05M,
cDNM_paternal_05M, CpG_island`) at the 4 flanking scales in
`GENOMIC_FEATURE_SCALES` (`1k, 10k, 100k, 1M`); see [constants.py](constants.py).

---

## 14. `imported_data/dnm.ht`

De novo mutation (DNM) sites from the cohorts in
[`get_dnm_sources`](resource_utils.py):

- Satterstrom 2026 ASD and DDD (GRCh38), without the ASD calls of MEDIUM
  `Confidence`, the SPARK and ASC B14 calls with an allele balance (`AB`) below 0.40
  (`SATTERSTROM_2026_MIN_AB` in [`constants.py`](constants.py)), which carry an excess
  of A>C sequencing errors, and the DDD calls in a low-complexity region (`LCR`).
- the deCODE and PsychENCODE DNMs Gnocchi used (GRCh38). Each DNM is listed in
  both allele orientations; the one that doesn't match the reference is
  removed with the other mismatches.
- the gnomAD v4.1 high-quality coding de novos (GRCh38), read from the gnomad_methods
  `de_novo` resource. The release keeps only coding variants outside low-complexity
  and segmental duplication regions that pass the `AS_VQSR` and `InbreedingCoeff`
  filters, with a gnomAD v4.1 exome AF below 0.001, called de novo in at most 15 trios.
- Orofacial cleft (2020), with GRCh38 positions.
- Congenital heart disease (2017), lifted over from GRCh37.
- Epileptic encephalopathy (2014), lifted over from GRCh37.
- Congenital diaphragmatic hernia (2021), lifted over from GRCh37.

Produced by `--import-dnms`. Each cohort's file is keyed by GRCh38 variant with its
own `format_*` function ([`DNM_COHORT_FORMATS`](../utils/import_data.py)), which
lifts a GRCh37 cohort over with `lift_grch37_dnms`, and the cohorts are combined
with [`combine_dnm_cohorts`](../utils/import_data.py). Each variant has one row, however
many cohorts or individuals report it. Indels and alleles that don't match the
reference are kept; they are removed when the DNMs are joined to
`annotated_context.ht`. The step stops with an error, before writing, if a cohort
has no variants ([`check_dnm_cohort_counts`](../utils/import_data.py)).

- **Path:** `gs://gnomad/v{version}/constraint/imported_data/gnomad.v{version}.dnm.ht`
- **Resource fn:** [`get_dnm_ht`](resource_utils.py)
- **Key:** `locus`, `alleles`

### Rows
- `locus: locus<GRCh38>`, `alleles: array<str>` — key.
- `cohorts: set<str>` — the cohorts that list the variant (names as in
  `get_dnm_sources`).

### Globals
- `dnm_cohorts: dict<str, str>` — each cohort's name and the path it was read
  from (its resource's path, for a resource), so the rr steps can record which
  DNMs they were built from. `--create-rr-site-features` stops with an error if
  these aren't the cohorts and paths in `get_dnm_sources`, so the DNMs have to be
  re-imported after a cohort is added or its source changes. A change to a cohort's
  `format_*` function, such as a new call filter, isn't recorded, so the DNMs have
  to be re-imported after one too.

---

## 15. `imported_data/genomic_features13_1kb.ht`

The published Gnocchi 1kb regional genomic feature matrix
([`get_published_genomic_features_path`](resource_utils.py)), produced by
`--import-genomic-features` /
[`format_genomic_features`](../utils/import_data.py). It covers chr1-22 only.

- **Path:** `gs://gnomad/v{version}/constraint/imported_data/gnomad.v{version}.genomic_features13_1kb.ht`
- **Resource fn:** [`get_genomic_features_ht`](resource_utils.py)
- **Key:** `interval`

### Globals
- `feature_summary: struct` — a summary of the windows and values, from
  [`annotate_genomic_feature_summary`](../utils/import_data.py), so the rr steps'
  record of this Table (§16) changes when it is re-imported with other values or
  windows, not only with another number of windows:
  - `window_start_sum: int64` — the sum of the windows' start positions
    (`global_position`).
  - `{feature}_{scale}: struct{sum: float64, n_defined: int64}` — for each feature,
    the sum and number of its defined values.

### Rows
- `interval: interval<locus<GRCh38>>` — the BED window in `element_id` in 1-based
  positions, `[start + 1, end]`. (The Gnocchi rr Tables used `[start, end)`, 1bp
  left of the BED window.)
- `element_id: str` — window ID from the matrix (`chr-start-end`, BED coordinates).
- `{feature}_{scale}: float64` — the 52 feature columns. Values written as one of
  `GENOMIC_FEATURE_MISSING` (`NA`, `nan`, `NaN`, or empty) in the matrix are
  missing.

---

## 16. `regional_rate/rr_site_features.ht`

rr site features: the training sites with their labels and window features,
produced by `--create-rr-site-features` /
[`create_rr_site_features_ht`](../utils/regional_rate.py). Only the synonymous
sites of `context.preprocessed.ht` in the plateau models' high coverage range are
used (`exomes_coverage` of at least `build_models_globals.high_cov_cutoff`, and at
most `upper_cov_cutoff` if set), since elsewhere a DNM can't be called and a site
can be absent from gnomAD only for lack of coverage. The DNM sites are those in
`dnm.ht`; the background is a
`RR_BACKGROUND_FRACTION` (5%) sample, with seed `RR_BACKGROUND_SEED`, of the
synonymous sites absent from gnomAD exomes (`filters.exomes` is missing) at the
other loci, one per locus, so no locus is both. Sites in the span of an Ensembl MANE
Select transcript with a `gene_flags` entry in the v4.1.2 constraint metrics Table
are removed ([`remove_qc_flagged_genes`](../utils/regional_rate.py)), unless
`--skip-qc-flagged-gene-filter` is passed. Each DNM
variant is one row, however many DNMs were reported there.

- **Path:** `gs://gnomad/v{version}/constraint/regional_rate/gnomad.v{version}.rr_site_features.ht`
- **Resource fn:** [`get_rr_site_features_ht`](resource_utils.py)
- **Key:** `locus`

### Globals
- `rr_training_sites: struct` — how the sites were chosen, carried to the training
  set (§17), the models (§19), the rr Table (§20, as `rr_globals.training_sites`),
  and the release (`regional_rr_params.training_sites`):
  - `background_fraction: float64`, `background_seed: int32` —
    `RR_BACKGROUND_FRACTION` and `RR_BACKGROUND_SEED`.
  - `qc_flagged_gene_filter: bool` — whether sites in QC-flagged genes were left
    out (False with `--skip-qc-flagged-gene-filter`).
  - `gene_flags_version: str` — version of the constraint metrics Table the gene
    flags came from (`RR_GENE_FLAGS_VERSION`); missing without the filter.
  - `exome_coverage_metric: str`, `high_cov_cutoff: int32`,
    `upper_cov_cutoff: int32` — the coverage range of the sites, from the
    preprocessed Table's globals.
  - `dnm_cohorts: dict<str, str>` — the DNM cohorts the sites came from, and each
    one's source file, from the DNM Table's `dnm_cohorts` global (§14).
- `rr_genomic_features_globals: struct`, `rr_genomic_features_row_count: int32` —
  the globals and row count of the genomic features (§15) the sites were
  annotated from. `--create-rr-training-set` and `--compute-rr` stop with an error
  if the genomic features differ, since they were then re-imported after the site
  features. The globals include the features' `feature_summary`, so other values
  or windows are caught even with as many windows.
- `rr_dnm_globals: struct`, `rr_dnm_row_count: int32` — the same for the DNM Table
  (§14) the DNM sites came from, so DNMs re-imported after the site features stop
  those steps too if they have another number of variants, or come from other
  cohorts or files (the DNM Table's `dnm_cohorts` global). DNMs
  re-imported from the same files with as many variants (for example after a fix
  to a cohort's formatting) aren't caught; rerun `--create-rr-site-features` after
  re-importing them.

### Rows
- `locus: locus<GRCh38>` — key.
- `alleles: array<str>`, `context: str` — the site's alleles and strand-collapsed
  context.
- `y: int32` — 1 for a DNM site, 0 for a background site.
- `{feature}_{scale}: float64` — the 52 feature columns of the site's 1kb window
  (missing outside a window).

---

---

## 17. `regional_rate/rr_training.ht`

rr training set: the site features (§16) prepared for the models by
`--create-rr-training-set` with `prepare_regional_mutation_rate_training_ht` from
`gnomad.utils.constraint.regional_mutation_rate`. `--tune-rr-penalty` and
`--train-rr-models` read it as is.

- **Path:** `gs://gnomad/v{version}/constraint/regional_rate/gnomad.v{version}.rr_training.ht`
- **Resource fn:** [`get_rr_training_ht`](resource_utils.py)
- **Key:** `locus`

### Globals
- `features: dict<str, array<str>>` — each context's feature columns, in the order
  of `x`: its `RR_CONTEXT_FEATURES`, or, with `--rr-feature-selection` other than
  `all`, those selected from the feature screen (§21) by
  [`select_rr_features`](../utils/regional_rate.py). A context with no selected
  feature isn't in it, and gets no model; if no context has one, the step raises an
  error.
- `rr_training_sites: struct` — copied from the site features (§16).
- `rr_feature_selection: str` — the `--rr-feature-selection` value: `all`,
  `bonferroni` (Gnocchi's cutoff, `RR_FEATURE_SELECTION_ALPHA / 4 / 13`, or `/ 8` in
  CpG contexts), or a p-value cutoff. Carried to the models (§19), the rr Table (§20,
  as `rr_globals.feature_selection`), and the release
  (`regional_rr_params.feature_selection`).
- `rr_site_features_globals: struct`, `rr_site_features_row_count: int32` — the
  globals and row count of the site features (§16) the training set was made from.
  `--tune-rr-penalty`, `--train-rr-models` and `--compute-rr` stop with an error if
  the site features differ, since they were then rebuilt after the training set.

### Rows
- `locus: locus<GRCh38>` — key.
- `label: float64` — 1 for a DNM site, 0 for a background site.
- `context: str` — the site's strand-collapsed context.
- `fold: str` — `odd` or `even`, the chromosome set the site is held out with in
  `--tune-rr-penalty` (`get_rr_fold_expr`).
- `x: array<float64>` — the values of the site's context's features, in the order of
  `features`. Elements are missing outside a window (e.g. on chrX and chrY), and
  the fits leave those sites out.

---

## 18. `regional_rate/rr_penalty_tuning.ht`

Held-out log loss of the rr models for each ridge penalty tried, produced by
`--tune-rr-penalty` with `tune_regional_mutation_rate_penalty` from
`gnomad.utils.constraint.regional_mutation_rate`. For each penalty, context, and
fold, the context's model is fit on the training sites of the other fold's
chromosomes (odd or even) and scored on the fold's sites.

- **Path:** `gs://gnomad/v{version}/constraint/regional_rate/gnomad.v{version}.rr_penalty_tuning.ht`
- **Resource fn:** [`get_rr_penalty_tuning_ht`](resource_utils.py)
- **Key:** `penalty`, `context`, `fold`

### Globals
- `ridge_penalty: float64` — the penalty with the lowest held-out log loss summed
  over contexts and folds. If no held-out sites could be scored (in a `--test` run
  only chr20 has features), it is the `--rr-penalties` value when there is one (0
  with `--gnocchi-rr`), or `RR_RIDGE_PENALTY` (2000). `--train-rr-models` uses it for every context. The
  penalty is on the summed log loss of each context's training sites, so the one
  chosen on the tuning fits applies as is to the fit on all of them.
- `rr_training_globals: struct` — the globals of the training Table the penalty
  was tuned on (all of §17's globals, including its record of the site features).
- `rr_training_row_count: int32` — its row count. `--train-rr-models` stops with
  an error if the training Table has other globals or another count, since it was
  then rewritten after the tuning (rebuilding it with another
  `--rr-feature-selection` changes only its globals).

### Rows
- `penalty: float64`, `context: str`, `fold: str` — key (`fold` is the held-out
  chromosome set, `odd` or `even`).
- `n_test: int32` — held-out training sites with no missing label or feature.
- `log_loss: float64` — log loss summed over those sites.
- `converged: bool` — whether the model scored on them converged. Fits that didn't
  are still scored, and counted in a warning, but a penalty with one isn't chosen
  (unless every penalty has one). At a penalty of 0 that includes fits whose
  features separate the labels.

---

## 19. `regional_rate/rr_models.ht`

Per-context logistic rr models, ridge-penalized unless the penalty is 0, produced by
`--train-rr-models` with
`fit_regional_mutation_rate_models` from
`gnomad.utils.constraint.regional_mutation_rate`. The models are fit on z-scored
features, so a window's linear predictor is `intercept + sum(coefs * (x - mean) / sd)`.

- **Path:** `gs://gnomad/v{version}/constraint/regional_rate/gnomad.v{version}.rr_models.ht`
- **Resource fn:** [`get_rr_models_ht`](resource_utils.py)
- **Key:** `context`

### Globals
- `ridge_penalty: float64` — ridge penalty the models were fit with, on the summed
  log loss of each context's training sites, from §18, recorded by
  `fit_regional_mutation_rate_models`.
- `rr_training_sites: struct` — copied from the training set (§16).
- `rr_feature_selection: str` — copied from the training set (§17).
- `rr_training_globals: struct`, `rr_training_row_count: int32` — the globals and
  row count of the training set (§17) the models were fit on. `--compute-rr` stops
  with an error if the training set differs, since it was then rebuilt after the
  models.

A context whose fit didn't converge has `converged` False; `--compute-rr` gives it
rr 1 and logs a warning naming it.

### Rows
- `context: str` — strand-collapsed trinucleotide context (one of `RR_CONTEXTS`).
  Contexts without DNM or background training sites, or where no feature varies,
  have no row.
- `features: array<str>` — model features in coefficient order: the context's
  features in the training set (§17), without any feature that has a single value in
  the context's training sites.
- `mean: array<float64>`, `sd: array<float64>` — training mean and standard
  deviation (ddof=0) of each feature.
- `coefs: array<float64>` — coefficient of each standardized feature.
- `intercept: float64` — intercept of the linear predictor.
- `ave: float64` — predicted probability for the average window (all features at
  their mean); rr divides by it. As in Gnocchi, rr is this ratio of probabilities
  rather than the odds ratio, which compresses the regional effect toward 1 by
  about `1 - ave` on the log scale and caps rr at `1 / ave`. `ave` is about the DNM
  share of the training sites, a few percent for non-CpG contexts but 20-50% for
  CpG contexts, so CpG rr is damped.
- `n_mutated: int32`, `n_background: int32` — DNM and background training sites
  with no missing label or feature.
- `converged: bool` — whether the logistic fit converged.

---

## 20. `regional_rate/syn_dnm_rr_1kb.ht`

rr per 1kb window and context, normalized unless `--skip-rr-normalization` or
`--gnocchi-rr` is passed, produced by `--compute-rr` with
`compute_rr_ht` (in `utils/regional_rate.py`), which uses
`regional_mutation_rate_expr` and `normalize_regional_mutation_rate_expr` from
`gnomad.utils.constraint.regional_mutation_rate`. Read by
`constraint_metrics.py --aggregate-per-variant-expected --apply-regional-rr`.
`--compute-rr` stops with an error if no context has a converged model, since rr
would then be missing in every window and applying it would change nothing.

- **Path:** `gs://gnomad/v{version}/constraint/regional_rate/gnomad.v{version}.syn_dnm_rr_1kb.ht`
- **Resource fn:** [`get_regional_rr_ht`](resource_utils.py)
- **Key:** `interval`

### Globals
- `rr_globals: struct`:
  - `ridge_penalty: float64` — ridge penalty the models were fit with (§18).
  - `feature_selection: str` — the models' `rr_feature_selection` (§17).
  - `normalized: bool` — whether rr was normalized (False with
    `--skip-rr-normalization` or `--gnocchi-rr`).
  - `normalization_factors: dict<str, float64>` — per-context expected-weighted
    mean of the unnormalized rr over the exome synonymous Ensembl MANE Select sites
    of `per_variant_expected.ht` that have one; rr is divided by it. Empty when rr
    wasn't normalized.
  - `training_sites: struct` — the models' `rr_training_sites` (§16).
  - `no_model_contexts: array<str>` — contexts with no model, which get rr 1: with
    feature selection, those with no feature selected, and any context whose fit
    had too few usable sites (one label, or no varying feature; see the
    `--train-rr-models` log).
  - `non_converged_contexts: array<str>` — contexts whose model didn't converge
    and so get rr 1, as if they had no model.
  - `per_variant_apply_models_globals: struct` — the `apply_models_globals` of the
    per-variant expected Table rr was normalized on (see §7).
  - `per_variant_row_count: int64` — that Table's row count (see §7).
- `rr_models_globals: struct`, `rr_models_row_count: int32` — the globals and row
  count of the rr models Table (§19) rr was computed from. `--apply-regional-rr`
  stops with an error if the models differ, since they were then retrained after rr.
  Not copied to the aggregated Table or the release.

### Rows
- `interval: interval<locus<GRCh38>>` — 1kb window, as in
  `genomic_features13_1kb.ht`. Windows where no modeled context has an rr are
  removed.
- `adj_r: dict<str, float64>` — rr for each of the 32 `RR_CONTEXTS`:
  `sigmoid(linear predictor) / ave`, divided by the normalization factor when rr
  is normalized. It is missing in
  windows missing one of the context's model features, so expected counts there
  aren't adjusted; contexts without a model are 1.0.

---

## 21. `regional_rate/rr_feature_screen.ht`

Univariate screen of each context's rr features, produced by the optional
`--screen-rr-features` with `screen_regional_mutation_rate_features` from
`gnomad.utils.constraint.regional_mutation_rate`, for Gnocchi's feature selection
(`--rr-feature-selection`, §17). For each context and each of its
`RR_CONTEXT_FEATURES`, an unpenalized logistic model of the label on that feature
alone, standardized, is fit on the context's site features (§16) where the feature
is defined.

- **Path:** `gs://gnomad/v{version}/constraint/regional_rate/gnomad.v{version}.rr_feature_screen.ht`
- **Resource fn:** [`get_rr_feature_screen_ht`](resource_utils.py)
- **Key:** `context`, `feature`

### Globals
- `features: dict<str, array<str>>` — each context's features screened,
  `RR_CONTEXT_FEATURES`; `--create-rr-training-set` raises an error if they
  differ, rather than leave the features not screened unselected.
- `check_separation: bool` — False: like Gnocchi's screen, it doesn't check for a
  feature that separates the labels. Its fit then usually stops with a large
  standard error and a p-value close to 1 at the default tolerance, but the p-value
  can be small enough to select the feature.
- `rr_site_features_globals: struct`, `rr_site_features_row_count: int32` — the
  globals (`rr_training_sites`) and row count of the site features (§16) screened;
  `--create-rr-training-set` raises an error if the site features differ, since
  they were then rebuilt after the screen.

### Rows
- `context: str`, `feature: str` — key. A feature with a single value in a
  context's sites has no row.
- `coef: float64` — coefficient per standard deviation of the feature; missing if
  the fit didn't converge.
- `se: float64`, `p_value: float64` — its Wald standard error and two-sided
  p-value; missing if the fit didn't converge, or if they can't be computed or
  aren't finite, so the feature is never selected.
- `n: int32`, `n_mutated: int32` — sites fit, and DNM sites among them.
- `converged: bool` — whether the fit converged.

---

# Constraint-specific input tables

These are constraint-pipeline-owned input tables (not part of `gnomad_methods`)
that are read by `prepare_context_ht` to annotate `annotated_context.ht`.

## `adj_r_per_context_methyl_genome_1kb_autosome.agg.ht`

Per-context regional-depletion correction. Aggregated to 1kb autosomal
intervals over the genome reference; values vary by trinucleotide context.

- **Path:** `gs://gnomad/v4.1/constraint/resources/annotations/ht/adj_r_per_context_methyl_genome_1kb_autosome.agg.ht`
- **Resource fn:** [`get_adj_r_ht`](resource_utils.py)
- **Key:** `interval`

### Globals
*(none)*

### Rows
- `interval: interval<locus<GRCh38>>` — 1kb autosomal interval.
- `adj_r: dict<str, float64>` — context-keyed correction. Look up with
  `adj_r_ht[ht.locus].adj_r[ht.context]`.

## `adj_r_syn_dnm_per_context_methyl_genome_1kb_autosome.agg.ht`

Identical schema to `adj_r`, but computed from a synonymous de-novo-mutation
constraint baseline rather than the general per-context baseline.

- **Path:** `gs://gnomad/v4.1/constraint/resources/annotations/ht/adj_r_syn_dnm_per_context_methyl_genome_1kb_autosome.agg.ht`
- **Resource fn:** [`get_syn_adj_r_ht`](resource_utils.py)
- **Key:** `interval`

### Globals
*(none)*

### Rows
- `interval: interval<locus<GRCh38>>`.
- `adj_r: dict<str, float64>` — context-keyed correction. Joined into
  `annotated_context.syn_adj_r` as `adj_r_ht[ht.locus].adj_r[ht.context]`.

---

## Updating this README

After a change to an output's schema, describe the output of a `--test` run and
update its section. In a Hail session with access to GCS:

```python
import hail as hl

from gnomad_constraint.resources.resource_utils import get_constraint_metrics_dataset

ht = get_constraint_metrics_dataset(version="4.1.3", test=True).ht()
ht.describe()
print(hl.eval(ht.globals))
```

The path conventions are sourced from [`get_constraint_data`](resource_utils.py)
and [`get_constraint_root`](resource_utils.py). When in doubt, instantiate a
resource via the corresponding `get_*` function and read its `.path`.
