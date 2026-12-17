"""
Apply the models to compute expected variant counts.

The steps, after expected_models.py:
    - --apply-models-per-variant: the expected count of each variant.
    - --compute-rr: the regional mutation rate (rr) of each 1kb window and context,
      from the expected_models.py rr models, normalized on the
      --apply-models-per-variant output that
      constraint_metrics.py --aggregate-per-variant-expected --apply-regional-rr
      applies it to (or not normalized, with --skip-rr-normalization).
    - --apply-models-aggregated: an alternative to --apply-models-per-variant and
      constraint_metrics.py --aggregate-per-variant-expected: sum the observed and
      possible counts first, then apply the models.

Then run constraint_metrics.py.
"""

import argparse
import logging
import math
from typing import Optional, Tuple

import hail as hl
from gnomad.utils.file_utils import file_exists, print_global_struct
from gnomad_qc.resource_utils import PipelineStepResourceCollection

import gnomad_constraint.resources.resource_utils as constraint_res
from gnomad_constraint.pipeline.expected_models import (
    check_rr_input_record,
    check_rr_site_features_ht,
    check_rr_training_ht,
    check_skip_coverage_model,
)
from gnomad_constraint.resources.constants import CURRENT_VERSION, VERSIONS
from gnomad_constraint.utils.constraint import (
    create_aggregated_expected_ht,
    create_per_variant_expected_ht,
)
from gnomad_constraint.utils.regional_rate import compute_rr_ht

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("expected_counts")
logger.setLevel(logging.INFO)


def check_apply_models_resources(
    res: PipelineStepResourceCollection, skip_coverage_model: bool
) -> None:
    """
    Check an apply-models step's ``--skip-coverage-model`` setting, then its resources.

    The setting is checked first, against the preprocessed Table if it exists. With
    a mismatch the coverage model is missing, and the resource check would report it
    as a missing ``--build-models`` output instead of as the mismatch.

    :param res: Resources of ``--apply-models-per-variant`` or
        ``--apply-models-aggregated``.
    :param skip_coverage_model: Whether ``--skip-coverage-model`` was passed.
    :return: None.
    """
    preprocessed_ht = res.temp_preprocess_data_ht
    if file_exists(preprocessed_ht.path):
        check_skip_coverage_model(
            preprocessed_ht.ht().apply_models_globals, skip_coverage_model
        )
    res.check_resource_existence()


def get_coverage_model(
    res: PipelineStepResourceCollection,
    skip_coverage_model: bool,
    log10_coverage: bool,
    high_cov_cutoff: int,
) -> Tuple[Optional[hl.expr.ArrayNumericExpression], bool]:
    """
    Read the coverage model and the coverage scale to apply it on.

    ``--build-models`` saves the coverage model as a struct of its ``coefficients``
    (``[intercept, slope]``) and the ``log10_coverage`` setting it was built with,
    and the model is applied on that scale. A model saved before the setting was
    stored has only the coefficients, so ``--use-logarithmic-coverage-model`` sets
    the scale for it, with a warning.

    For such a model, the coefficients are checked against the flag. The model is
    fit to o/e scaled so high coverage sites are at 1, so on the scale it was built
    on, its correction at the high coverage cutoff is close to 1, and on the other
    scale it is far from 1. If the flag's scale gives the correction further from 1,
    an error is raised.

    :param res: Resources of ``--apply-models-per-variant`` or
        ``--apply-models-aggregated``.
    :param skip_coverage_model: Whether ``--skip-coverage-model`` was passed.
    :param log10_coverage: Whether ``--use-logarithmic-coverage-model`` was passed.
    :param high_cov_cutoff: Coverage at and above which sites are high coverage
        when applying the models.
    :return: Tuple of the coverage model coefficients, or None when the coverage
        model is skipped, and whether to apply them to log10 coverage.
    """
    if skip_coverage_model:
        return None, log10_coverage

    coverage_model = res.model_coverage.he()
    if not isinstance(coverage_model, hl.expr.StructExpression):
        intercept, slope = hl.eval(coverage_model)
        correction = {
            log10: intercept
            + slope * (math.log10(high_cov_cutoff) if log10 else high_cov_cutoff)
            for log10 in (False, True)
        }
        if abs(correction[log10_coverage] - 1) > abs(
            correction[not log10_coverage] - 1
        ):
            scale = {False: "linear", True: "log10"}
            raise ValueError(
                "The coverage model was saved without the coverage scale it was built"
                " on, and its coefficients look like it was built on"
                f" {scale[not log10_coverage]} coverage: at the high coverage cutoff"
                f" ({high_cov_cutoff}), its correction is"
                f" {correction[log10_coverage]:.3g} on {scale[log10_coverage]}"
                f" coverage and {correction[not log10_coverage]:.3g} on"
                f" {scale[not log10_coverage]} coverage, where it should be close to"
                f" 1. {'Remove' if log10_coverage else 'Add'}"
                " --use-logarithmic-coverage-model, or rebuild the models."
            )
        logger.warning(
            "The coverage model was saved without the coverage scale it was built on,"
            " so it is applied to %s coverage, as set by"
            " --use-logarithmic-coverage-model. Rebuild the models to save the scale"
            " with them.",
            "log10" if log10_coverage else "linear",
        )
        return coverage_model, log10_coverage

    saved_log10_coverage = hl.eval(coverage_model.log10_coverage)
    if log10_coverage and not saved_log10_coverage:
        logger.warning(
            "--use-logarithmic-coverage-model is ignored: the coverage model was built"
            " on linear coverage."
        )
    logger.info(
        "Applying the coverage model to %s coverage, the scale it was built on.",
        "log10" if saved_log10_coverage else "linear",
    )
    return coverage_model.coefficients, saved_log10_coverage


def main(args: argparse.Namespace) -> None:
    """Execute the expected counts steps of the constraint pipeline."""
    hl.init(
        log="/expected_counts.log",
        tmp_dir="gs://gnomad-tmp-4day",
    )
    version = args.version
    test_gene_list = args.test_gene_list
    test = args.test or test_gene_list
    directory_post_fix = args.directory_post_fix
    path_post_fix = args.path_post_fix
    overwrite = args.overwrite
    skip_coverage_model = args.skip_coverage_model
    log10_coverage = args.use_logarithmic_coverage_model

    if version not in VERSIONS:
        raise ValueError("The requested version of resource Tables is not available.")

    # Generate both "plateau" and "coverage" models unless specified to skip the
    # coverage model.
    models = ["plateau", "coverage"] if not skip_coverage_model else ["plateau"]

    # Construct resources with paths for intermediate Tables generated in the pipeline.
    resources = constraint_res.get_constraint_resources(
        version,
        overwrite,
        test,
        models,
        directory_post_fix,
        path_post_fix,
        gnocchi_rr=args.gnocchi_rr,
    )

    try:
        if args.apply_models_per_variant:
            logger.info(
                "Applying plateau and coverage models (if specified) per variant to "
                "compute the per-variant expected variant count..."
            )
            res = resources.apply_models_per_variant
            check_apply_models_resources(res, skip_coverage_model)

            # Use new shuffle method to prevent shuffle errors.
            hl._set_flags(use_new_shuffle="1")

            ht = res.temp_preprocess_data_ht.ht()
            print_global_struct(ht.apply_models_globals)
            coverage_model, apply_log10_coverage = get_coverage_model(
                res,
                skip_coverage_model,
                log10_coverage,
                hl.eval(ht.apply_models_globals.high_cov_cutoff),
            )
            # The form of the plateau models, linear or exponential, is read from
            # their type.
            plateau_models = res.model_plateau.he()
            logger.info("Applying plateau models of type %s.", plateau_models.dtype)
            ht = create_per_variant_expected_ht(
                ht,
                res.mutation_ht.ht().select("mu_snp"),
                plateau_models,
                coverage_model=coverage_model,
                log10_coverage=apply_log10_coverage,
                use_mane_select=True,
            )
            ht.write(res.per_variant_apply_ht.path, overwrite=overwrite)
            hl._set_flags(use_new_shuffle=None)

            logger.info("Done computing per-variant expected variant count.")

        if args.compute_rr:
            logger.info("Computing rr per window and context...")
            res = resources.compute_rr
            res.check_resource_existence()

            # The models must be of the current training set, it of the current site
            # features, and they of the current genomic features and DNMs, or rr
            # would come from older sites, models, features, or DNMs.
            features_ht = res.genomic_features_ht.ht()
            site_ht = res.rr_site_features_ht.ht()
            models_ht = res.rr_models_ht.ht()
            training_ht = res.rr_training_ht.ht()
            check_rr_site_features_ht(site_ht, features_ht, res.dnm_ht.ht())
            check_rr_training_ht(training_ht, site_ht)
            check_rr_input_record(
                models_ht, training_ht, "rr_training", "--train-rr-models"
            )
            ht = compute_rr_ht(
                features_ht,
                models_ht,
                res.per_variant_apply_ht.ht(),
                # Gnocchi's rr wasn't normalized.
                normalize=not (args.skip_rr_normalization or args.gnocchi_rr),
            )
            # --apply-regional-rr checks rr is of the current models, so a
            # --train-rr-models rerun without --compute-rr can't apply the old rr.
            ht = ht.annotate_globals(
                rr_models_globals=models_ht.index_globals(),
                rr_models_row_count=models_ht.count(),
            )
            ht.write(res.regional_rr_ht.path, overwrite=overwrite)
            logger.info("Done computing rr.")

        if args.apply_models_aggregated:
            logger.info("Aggregating counts and applying models on aggregated data...")
            res = resources.apply_models_aggregated
            check_apply_models_resources(res, skip_coverage_model)

            hl._set_flags(use_new_shuffle="1")

            ht = res.temp_preprocess_data_ht.ht()
            print_global_struct(ht.apply_models_globals)
            coverage_model, apply_log10_coverage = get_coverage_model(
                res,
                skip_coverage_model,
                log10_coverage,
                hl.eval(ht.apply_models_globals.high_cov_cutoff),
            )
            plateau_models = res.model_plateau.he()
            logger.info("Applying plateau models of type %s.", plateau_models.dtype)
            ht = create_aggregated_expected_ht(
                ht,
                res.mutation_ht.ht().select("mu_snp"),
                plateau_models,
                coverage_model=coverage_model,
                log10_coverage=apply_log10_coverage,
                use_mane_select=True,
                partition_hint=args.apply_models_aggregated_partition_hint,
            )
            ht.write(res.aggregated_expected_ht.path, overwrite=overwrite)
            hl._set_flags(use_new_shuffle=None)

            logger.info("Done with aggregated model application.")

    finally:
        logger.info("Copying log to logging bucket...")
        hl.copy_log(
            constraint_res.get_logging_path(
                "expected_counts",
                version=version,
                directory_post_fix=directory_post_fix,
                path_post_fix=path_post_fix,
            )
        )


def get_script_argument_parser() -> argparse.ArgumentParser:
    """Get script argument parser."""
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--overwrite", help="Whether to overwrite output files.", action="store_true"
    )
    parser.add_argument(
        "--version",
        help=(
            "Which version of the resource Tables will be used. Default is"
            f" {CURRENT_VERSION}."
        ),
        type=str,
        default=CURRENT_VERSION,
    )
    parser.add_argument(
        "--directory-post-fix",
        help="Post-fix to append to the output directory path, for every output.",
        type=str,
        default=None,
    )
    parser.add_argument(
        "--path-post-fix",
        help=(
            "Post-fix to append to output file names. Applies to the outputs from"
            " --create-training-set onward (training set, models, rr Table, expected"
            " counts, constraint groups, constraint metrics, and the release"
            " constraint metrics Table and TSVs), but not to the annotated context,"
            " preprocessed, gene quality metrics, mutation rate, rr model, or release"
            " mutation rate outputs. Its last dot-separated part can't be rr,"
            " rr_gnocchi, or gnocchi, and its first can't be aggregated or"
            " downsampling: the pipeline uses those in its own file names, so the"
            " run would get another run's paths."
        ),
        type=str,
        default=None,
    )
    parser.add_argument(
        "--test",
        help=(
            "Whether to read and write the test Tables in the testing bucket, made"
            " from the subset of the data that prepare_data.py --test or"
            " --test-gene-list keeps."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--test-gene-list",
        help=(
            "Same as --test in this script; prepare_data.py --test-gene-list applies"
            " the six-gene filter."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--skip-coverage-model",
        help="Omit computing and applying the coverage model.",
        action="store_true",
    )

    parser.add_argument(
        "--use-logarithmic-coverage-model",
        help=(
            "Build the coverage model on log10 coverage instead of linear coverage."
            " The scale is saved with the model, and the model is applied on it. For"
            " a coverage model saved without the scale, pass this flag when applying"
            " to apply it on log10 coverage; an error is raised if its coefficients"
            " look like the other scale."
        ),
        action="store_true",
    )

    parser.add_argument(
        "--apply-models-per-variant",
        help=(
            "Apply plateau and coverage models to variants in exome sites Table and"
            " context Table to compute expected variant counts per variant."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--compute-rr",
        help=(
            "Compute the regional mutation rate (rr) per 1kb window and context from"
            " the expected_models.py rr models, normalized by its per-context"
            " expected-weighted mean over exome synonymous MANE Select sites in the"
            " --apply-models-per-variant output."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--skip-rr-normalization",
        help=(
            "With --compute-rr, leave rr as the models give it, as Gnocchi did,"
            " rather than normalizing it per context. The rr Table records which."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--gnocchi-rr",
        help=(
            "With --compute-rr, compute the rr of an expected_models.py --gnocchi-rr"
            " run: from its models, left unnormalized as Gnocchi's was, into an rr"
            " Table with a gnocchi path post-fix (RR_GNOCCHI_POST_FIX)."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--apply-models-aggregated",
        help=(
            "Sum the observed and possible counts by transcript, consequence,"
            " context, and coverage first, then apply the plateau and coverage"
            " models, without writing per-variant expected counts. This replaces"
            " --apply-models-per-variant and constraint_metrics.py"
            " --aggregate-per-variant-expected; run constraint_metrics.py"
            " --aggregate-by-constraint-groups --use-aggregated-expected afterward."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--apply-models-aggregated-partition-hint",
        help=(
            "Target number of partitions for the group_by that sums the observed and"
            " possible counts in --apply-models-aggregated. Default is 100."
        ),
        type=int,
        default=100,
    )

    return parser


if __name__ == "__main__":
    parser = get_script_argument_parser()
    args = parser.parse_args()
    main(args)
