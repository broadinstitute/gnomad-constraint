# gnomad-constraint

This repo contains the code that generates the gnomAD gene and transcript
constraint metrics: observed and expected variant counts, the observed/expected
(o/e) ratio and its confidence interval, pLI, and z-scores for synonymous,
missense, and predicted loss-of-function (pLoF) variants, plus the mutation rate
table they are built on. Expected counts are computed per variant and then
aggregated by transcript and constraint group.

The latest release is v4.1.2 (GRCh38), and the pipeline's default version is
4.1.3, the next one. Version 2.1.1 (GRCh37) is no longer supported; commit 39928d1
is the last version of the pipeline that supports it.

An interactive map of the pipeline is published at
<https://broadinstitute.github.io/gnomad-constraint/>: every step with its flags,
the Tables it reads and writes, the function calls behind it (in this repo and in
[gnomad_methods](https://github.com/broadinstitute/gnomad_methods)), and the
schema, row count, and first rows of each Table. The page is
[gnomad_constraint/flowchart/constraint_pipeline.html](./gnomad_constraint/flowchart/constraint_pipeline.html);
see [Updating the flowchart](#updating-the-flowchart).

## Repository layout

| Path | Contents |
|---|---|
| `gnomad_constraint/pipeline/` | The pipeline scripts, run in order: `prepare_data.py`, `expected_models.py`, `expected_counts.py`, and `constraint_metrics.py`; each step is a command-line flag |
| `gnomad_constraint/utils/constraint.py` | Functions used by the pipeline steps |
| `gnomad_constraint/utils/import_data.py` | Functions used by the import steps |
| `gnomad_constraint/utils/regional_rate.py` | Functions that build the rr site features, select model features from the feature screen, and compute rr per window; the models come from `gnomad.utils.constraint.regional_mutation_rate` |
| `gnomad_constraint/resources/resource_utils.py` | Input and output resources (GCS paths) |
| `gnomad_constraint/resources/constants.py` | Pipeline and release constants |
| `gnomad_constraint/resources/README.md` | Schema reference for every pipeline output |
| `gnomad_constraint/plots/` | R scripts for constraint figures; see its [README](gnomad_constraint/plots/README.md) for setup |
| `gnomad_constraint/flowchart/` | Interactive pipeline flowchart and the script that generates it |
| `tests/` | Unit tests; see its [README](tests/README.md) |
| `release_readme/` | Field descriptions for the released constraint and mutation rate Tables |
| `requirements.txt` | What the pipeline needs to run: gnomad_methods, gnomad_qc, and Hail |
| `requirements-dev.in`, `requirements-dev.txt` | Development tools; the `.txt` is generated from the `.in` |
| `.claude/` | Shared Claude Code configuration (`settings.json`): a hook that asks once a day, until you answer, whether to turn on the shared skills and, once you say yes, clones [gnomad-skills](https://github.com/broadinstitute/gnomad-skills) into `~/.claude/gnomad-skills` (or `$GNOMAD_SKILLS_DIR`), links its skills into `~/.claude/skills/`, and pulls it at most once a day (it downloads nothing unless you say yes; set `GNOMAD_SKIP_SKILLS_HOOK=1` to turn it off), and `attribution` settings that put `Assisted by Claude Code.` in PR descriptions and nothing on commits. |

## Pipeline steps

The pipeline is four scripts in `gnomad_constraint/pipeline/`, run in this order.
Each runs one or more of its steps per invocation, each enabled by a flag:

| Script | Flag | Step |
|---|---|---|
| `prepare_data.py` | `--import-dnms`, `--import-genomic-features` | Import the de novo mutations and genomic features the regional mutation rate is modeled from; see [Regional mutation rate (rr)](#regional-mutation-rate-rr) |
| | `--prepare-context-ht` | Annotate the VEP context Table with methylation, coverage, allele number, frequency, filters, GERP, and genomic region |
| | `--calculate-gerp-cutoffs` | Optional: compute GERP percentile cutoffs. Nothing is saved, so it must run in the same command as `--preprocess-data`, which uses them in place of `--calculate-mutation-rate-gerp-{lower,upper}-cutoff` |
| | `--preprocess-data` | Add per-site observed and possible counts, mutation rate inputs, and model groups |
| | `--compute-gene-quality-metrics` | Per-transcript coverage, mapping quality, segmental duplication, and low-complexity region metrics |
| `expected_models.py` | `--calculate-mutation-rate` | Compute the mutation rate for each substitution and context |
| | `--create-training-set` | Count observed and possible synonymous variants for model training |
| | `--build-models` | Build the plateau models, exponential by default or linear with `--plateau-model-form linear` (see [Plateau models](#plateau-models)), and the coverage model |
| | `--create-rr-site-features`, `--screen-rr-features`, `--create-rr-training-set`, `--tune-rr-penalty`, `--train-rr-models` | Train the regional mutation rate models; see [Regional mutation rate (rr)](#regional-mutation-rate-rr) |
| `expected_counts.py` | `--apply-models-per-variant` | Apply the models to compute expected counts per variant |
| | `--compute-rr` | Compute the regional mutation rate per 1kb window and context, normalized on the `--apply-models-per-variant` output; see [Regional mutation rate (rr)](#regional-mutation-rate-rr) |
| | `--apply-models-aggregated` | Alternative to `--apply-models-per-variant` and `--aggregate-per-variant-expected`: sum observed and possible counts first, then apply the models |
| `constraint_metrics.py` | `--aggregate-per-variant-expected` | Sum the per-variant counts by transcript and consequence. Add `--apply-regional-rr` to first multiply each variant's expected count by the regional mutation rate (rr) of its 1kb window and context (see [Regional mutation rate](#regional-mutation-rate-rr)) |
| | `--aggregate-by-constraint-groups` | Sum by constraint group (synonymous, missense, pLoF). Add `--use-aggregated-expected` to read the `--apply-models-aggregated` output |
| | `--compute-constraint-metrics` | Compute o/e, confidence intervals, z-scores, flags, pLI, ranks, and bins. `--skip-pre-rank-metrics` reruns only the ranking |
| | `--prepare-release` | Format the constraint metrics as the release Table |
| | `--prepare-release-mutation-rate` | Format the mutation rate Table for release |
| | `--export-release-tsv`, `--export-release-downsampling-tsv` | Export the release Table and its per-ancestry downsampling counts to TSV |

`--version` selects the gnomAD version. The default, 4.1.3, is the next release, so a
run that doesn't pass `--version` never writes to the paths of released tables
(v4.1.1 and v4.1.2). Autosomes, chrX, and chrY are all computed; each site is
labeled with a `genomic_region` of `autosome_or_par`, `chrx_nonpar`, or
`chry_nonpar`. Run a script with `--help` for its options.

The preprocessing flags (the coverage cutoffs, `--max-af`, the mutation-rate
cutoffs, `--genetic-ancestry-groups`, and `--include-downsamplings`) only take
effect at `--preprocess-data`, which records them in the preprocessed Table, so
only `prepare_data.py` takes them. The v4.1.x release's
per-ancestry downsampling columns need `--genetic-ancestry-groups afr amr eas nfe
sas --include-downsamplings` at `--preprocess-data`.

Outputs are written under `gs://gnomad/v{version}/constraint/`.
[gnomad_constraint/resources/README.md](gnomad_constraint/resources/README.md)
has the full layout and the schema of every output. With `--test` (chr20, chrX,
and chrY only) or `--test-gene-list` (six genes), every output, including the
release files, goes to `gs://gnomad-tmp/gnomad_v{version}_testing/constraint/`
instead, so a test run never touches production outputs. `--directory-post-fix`
and `--path-post-fix` keep separate runs of the same version apart. The directory
post-fix applies to every output except the rr imports; the path post-fix only to
the outputs from `--create-training-set` onward, except the rr model Tables and the
release mutation rate files. The last dot-separated part of a path post-fix can't
be `rr`, `rr_gnocchi` or `gnocchi`, and its first can't be `aggregated` or
`downsampling`: the pipeline uses those in its own file names, so the scripts stop
with an error before they read or write anything.

### Plateau models

The plateau models give the expected proportion of possible variants observed at a
site from its mutation rate `mu`, as observed at high coverage synonymous sites. By
default (`--plateau-model-form exponential`), each genomic region and frequency entry
gets `1 - c - c0 * exp(-k * mu)`, fit by binomial maximum likelihood to the observed
and possible counts of each context, substitution, and methylation level
(gnomad_methods `build_models`). It levels off at `1 - c` at the high mutation rates of
methylated CpG transitions, so CpG and non-CpG sites share a model. The lines of the
releases up to v4.1.2 (`--plateau-model-form linear`, one per CpG status and genomic region)
keep rising instead, so they overestimate the expected counts of the least mutable
sites. The coverage model, which corrects the expected counts of low coverage sites,
is the same for both forms, and rr multiplies the calibrated expected counts either
way.

The apply steps read the form from the saved models, so `--apply-models-per-variant`
and `--apply-models-aggregated` need no flag for it. Use `--path-post-fix` to keep runs
of the two forms side by side; the training Table takes the path post-fix too, so run
`--create-training-set` with the same `--path-post-fix` before `--build-models`. New
models change every expected count, so rerun both apply steps and everything after
them, including `--compute-rr`, since rr is normalized on them (`--apply-regional-rr`
stops with an error until then).

Any v4.1.3 outputs already built with the lines are at the same paths, since the form
isn't part of the model path: to rebuild them with the exponential, start from
`--build-models` with `--overwrite` and rerun every step after it. Only
`--apply-regional-rr` (`check_regional_rr_input`) notices a downstream Table built
from older models.

### Regional mutation rate (rr)

The regional mutation rate (rr) is a factor for each 1kb window and trinucleotide
context, modeled as in Gnocchi from synonymous de novo mutations (DNMs) and 13
regional genomic features of each site's window at four flanking scales.

`constraint_metrics.py --aggregate-per-variant-expected --apply-regional-rr` applies rr after model
calibration: it multiplies every entry of each variant's expected counts (the full
dataset and each downsampling) by the rr of its window and context, or by 1 where
there is none (chrX, chrY, windows without features, and contexts a window has no
rr for). The plateau and coverage models aren't refit or reapplied. rr goes after
calibration, as in Gnocchi, because its strength (the ridge penalty) was tuned and
scored that way; applying it to the mutation rate inside the plateau model instead
tested weaker and slightly noisier. When rr is normalized, it is normalized on the
full dataset's expected counts, so the downsamplings' synonymous totals can shift
slightly. It reads the rr Table with the same `--version`, `--test`,
`--directory-post-fix` and `--path-post-fix`, and stops with an error if that Table
was normalized on a per-variant expected Table with other models or another row
count, or was computed from rr models that have since been retrained, or doesn't
record which. The aggregated, constraint-group and metrics Tables
of an rr run get an `rr` path post-fix, so they sit beside the ones without rr. Its
release Table and TSVs keep their standard names, since they are what gets released,
so an rr run's release replaces one without rr. Since the metrics Tables with and
without rr are kept side by side, either release can be rebuilt by rerunning
`--prepare-release` and the TSV exports with `--overwrite`, with or without
`--apply-regional-rr`. Pass `--apply-regional-rr` to every `constraint_metrics.py`
step of an rr run; it can't be combined with `--use-aggregated-expected`. The release
Table records the rr settings in its `regional_rr_params` global.

`prepare_data.py` imports the DNMs and genomic features rr is modeled from, writing
under `imported_data/` in the constraint output directory (with `--test`, in the
testing bucket, and with neither post-fix):

| Flag | Step |
|---|---|
| `--import-dnms` | Import the published DNM cohorts (`get_dnm_sources`) as a Table of DNM sites, with the cohorts that list each |
| `--import-genomic-features` | Import the Gnocchi 1kb regional genomic feature matrix (chr1-22, so chrX and chrY get no rr) |

The rr steps then read those Tables, the preprocessed Table, and the
per-variant expected Table, and write under `regional_rate/`. Run them in this
order:

| Script | Flag | Step |
|---|---|---|
| `expected_models.py` | `--create-rr-site-features` | Take the synonymous DNM sites and a sampled background of synonymous sites absent from gnomAD exomes at the other loci, both within the plateau models' high coverage range, annotate them with their window's features, and leave out genes with a QC gene flag (unless `--skip-qc-flagged-gene-filter`) |
| | `--screen-rr-features` | Optional: test each context's features one at a time (an unpenalized univariate logistic fit, with its Wald p-value), for `--rr-feature-selection` |
| | `--create-rr-training-set` | Prepare the site features for the models: each site's label, context, chromosome fold, and its context's features: all of `RR_CONTEXT_FEATURES` by default, or those `--rr-feature-selection` picks from the screen, after checking the site features are of the current genomic features and DNMs, and the screen of the current site features |
| | `--tune-rr-penalty` | Choose the ridge penalty: fit the models on odd chromosomes and score them on even ones, and vice versa, for each penalty in `--rr-penalties`, and keep the one with the lowest held-out log loss summed over contexts, after checking the training set was made from the current site features |
| | `--train-rr-models` | Fit the per-context models with the chosen penalty, after checking it was tuned on the current training set and the training set was made from the current site features |
| `expected_counts.py` | `--compute-rr` | Compute rr per window and context, divided by its mean, weighted by the adj expected count, over the exome synonymous Ensembl MANE Select sites in each context, so rr moves those sites' expected counts between regions without changing their total per context (other consequences' totals can shift); `--skip-rr-normalization` leaves it unnormalized. It first checks the models were fit on the current training set, it was made from the current site features, and they from the current genomic features and DNMs, and stops if no context has a converged model |

`--compute-rr`, after `--apply-models-per-variant`, normalizes rr on the
per-variant expected Table that `--apply-regional-rr` applies it to, so run both
with the same `--version`, `--test`, `--directory-post-fix` and `--path-post-fix`.
The rr Table takes both post-fixes; the rr model Tables (site features, feature
screen, training set, penalty tuning and models) take only the directory post-fix,
like the Tables they are built from, so a `--path-post-fix` run reuses the models.
A `--gnocchi-rr` run (below) adds a `gnocchi` post-fix to its training set, penalty
tuning, models and rr Table, and its `--apply-regional-rr` outputs, its release Table
and TSVs included, get `rr_gnocchi` in place of `rr`, so it never replaces the
release.

By default every context's model uses all its features, with the ridge penalty
deciding how much each counts. In CpG contexts rr is far stronger than the regional
variation in gnomAD's synonymous counts: in the analysis behind rr, its calibration
slope against gnomAD was 0.15, where 1 is the right strength and above 1 too weak
(A/T contexts 2.09, other C contexts 0.86). Those slopes were measured with the
earlier per-site penalty of 0.3, about as strong as the current 2000. The likely reason is saturation: about half the possible CpG
synonymous variants are already seen in gnomAD, so their counts can't rise much in
more mutable windows. A strength per context class, set on gnomAD, or no rr in CpG
contexts, is left for a follow-up. Gnocchi instead picked features with
a univariate screen and fit them without a penalty. To fit rr that way, run
`--screen-rr-features`, then pass `--gnocchi-rr` to `--create-rr-training-set`,
`--tune-rr-penalty` and `--train-rr-models`, to `expected_counts.py --compute-rr`,
and to every `constraint_metrics.py --apply-regional-rr` step. It selects the
features at the screen's Bonferroni cutoff, fits them with no penalty, and leaves rr
unnormalized, as Gnocchi did, and its Tables sit beside the default run's (the site
features and screen are shared). Other mixes (a p-value cutoff such as `1e-2` with
`--rr-feature-selection`, a single `--rr-penalties` value, `--skip-rr-normalization`)
write to the default run's paths. Without a penalty, a context whose
features separate its DNM and background sites, even in part, has a fit with no
minimum: it's marked not converged and gets rr 1, where Gnocchi applied such fits
as they were, and if no context has a usable model `--compute-rr` stops with an
error. The rr Table and the release record the feature selection and whether rr
was normalized.

### Release constraint metrics Table

Keyed by `(gene, gene_id, transcript, canonical, mane_select)`, with one struct
per constraint group (`syn`, `mis`, `lof_hc_lc`, `lof`) holding the observed and
expected counts, o/e and its 90% gamma confidence interval (for `lof`, the LOEUF,
with rank and bin fields), raw and standardized z-scores, and, for `lof_hc_lc` and
`lof`, pLI, pNull, and pRec computed from that group's own counts.
[release_readme/gene_constraint_ht_README.md](release_readme/gene_constraint_ht_README.md)
describes every field.

## Setup

Python 3.10 or later and a Java runtime for Hail:

```bash
pip install -r requirements.txt -r requirements-dev.txt
pip install pre-commit && pre-commit install
python -m pytest
```

The pipeline needs gnomad_methods at or after the per-base constraint changes
(gnomad_methods #824) and the exponential plateau models (`build_models`'
`plateau_model_form`), neither on PyPI yet, installed from GitHub at the commit
pinned in `requirements.txt`, and Hail 0.2.137 or later for the gamma
confidence interval, except 0.2.139, which `requirements.txt` excludes for a
driver memory regression.

To change a development dependency, edit `requirements-dev.in` and regenerate
the `.txt` with Python 3.11 (the version CI runs):

```bash
pip-compile requirements-dev.in
```

## Running the pipeline

Steps run on a Dataproc cluster. Package `gnomad_constraint`, `gnomad_qc`, and
`gnomad_methods` (at the commit pinned in `requirements.txt`) into a single zip:
if you pass hailctl more than one file, it repackages them and nests the
packages incorrectly. From `gnomad_constraint`, zip only the three subpackages
the pipeline imports (`pipeline`, `resources`, and `utils`), so the plots, data,
and other local files in that directory stay off the cluster. Build the zip in a
private temporary directory (`mktemp -d`), not at a fixed path in `/tmp` that
another user of the machine could have written to, and chain the commands with
`&&` so that a failed step stops the submission.

The zip installs nothing, so the cluster must already have every package the code
imports. At the pinned gnomad_methods, importing `gnomad.utils.constraint` imports
scikit-learn, so every script needs scikit-learn 1.2 or later on the cluster (the
rr fits use its `newton-cholesky` solver), even in steps that fit no model. Start
the cluster with it, for example with
`hailctl dataproc start <cluster> --packages 'scikit-learn>=1.2'`.

```bash
# From the gnomad-constraint checkout:
pyfiles="$(mktemp -d)/pyfiles.zip" &&
(cd <gnomad-constraint checkout> && zip -r "$pyfiles" gnomad_constraint/__init__.py \
  gnomad_constraint/pipeline gnomad_constraint/resources gnomad_constraint/utils \
  -x '*.pyc' '*__pycache__*' '*.RData' '*/renv/*' '*.DS_Store' '*.png' '*.pdf') &&
(cd <gnomad_qc checkout> && zip -r "$pyfiles" gnomad_qc -x '*.pyc' '*__pycache__*') &&
(cd <gnomad_methods checkout at the pinned commit> && zip -r "$pyfiles" gnomad -x '*.pyc' '*__pycache__*') &&
hailctl dataproc submit <cluster> gnomad_constraint/pipeline/constraint_metrics.py \
  --pyfiles "$pyfiles" -- --compute-constraint-metrics --test
```

Run a step with `--test` and check its output before running it at full scale.

## Updating the flowchart

[generate_flowchart.py](gnomad_constraint/flowchart/generate_flowchart.py) fills
three generated blocks in the page:

- **Code**: steps, flags, input and output resources, and the function calls
  behind each step, read from the four pipeline scripts, `resource_utils.py`,
  and the utility modules of this repo and gnomad_methods. Prose the code cannot
  supply (what each step does to the data, pitfalls, Table summaries) lives in
  [notes.py](gnomad_constraint/flowchart/notes.py).
- **Notes**: `notes.py`, checked against the code so a renamed step, function,
  flag, or resource fails instead of going stale.
- **Tables**: the schema, row count, globals, and first rows of every pipeline
  input and output, read on Dataproc.

After changing the pipeline, commit, then run from the repository root with
gnomad_methods (at the commit pinned in `requirements.txt`) and gnomad_qc
importable:

```bash
python -m gnomad_constraint.flowchart.generate_flowchart --extract
```

`--extract` records the commit of both repositories so every source link is a
permalink, and refuses to read files with uncommitted changes (`--allow-dirty`
overrides this, and the page then shows a warning). CI runs `--check`, which
fails when the page no longer matches the code or `notes.py`.

After rerunning pipeline steps, refresh the Table panels (build the single zip
as in [Running the pipeline](#running-the-pipeline)):

```bash
hailctl dataproc submit <cluster> \
  <repo>/gnomad_constraint/flowchart/generate_flowchart.py \
  --pyfiles /tmp/pyfiles.zip \
  -- --collect --out gs://gnomad-tmp-4day/constraint_flowchart/tables.json
gsutil cp gs://gnomad-tmp-4day/constraint_flowchart/tables.json .
python -m gnomad_constraint.flowchart.generate_flowchart --inject-tables tables.json
```

[pages.yml](.github/workflows/pages.yml) publishes the page to GitHub Pages
whenever it changes on `main`.

## Continuous integration

CI (`.github/workflows/ci.yml`) runs on pull requests and pushes to `main`. It
checks formatting (black, isort, autopep8), docstrings (pydocstyle), and pylint
errors on the Python code, runs the unit tests, checks that the flowchart matches
the code, and runs styler and lintr on the R code. The same formatters run as
pre-commit hooks.
