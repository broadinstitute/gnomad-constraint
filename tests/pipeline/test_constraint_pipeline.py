"""Tests for the helpers of the constraint pipeline scripts."""

import argparse
import ast
import inspect
import logging
import os
import runpy
import sys
from collections import defaultdict
from types import SimpleNamespace
from typing import Any, Dict, List, Optional
from unittest import mock

import hail as hl
import pytest
from gnomad.resources.resource_utils import ExpressionResource, TableResource
from gnomad.utils.constraint import get_plateau_model_form

import gnomad_constraint.pipeline as pipeline
import gnomad_constraint.pipeline.constraint_metrics as constraint_metrics
import gnomad_constraint.pipeline.expected_counts as expected_counts
import gnomad_constraint.pipeline.expected_models as expected_models
import gnomad_constraint.resources.resource_utils as constraint_res
import gnomad_constraint.utils.constraint as constraint_utils
import gnomad_constraint.utils.import_data as import_data_utils
from gnomad_constraint.pipeline.constraint_metrics import (
    check_constraint_group_input,
    check_regional_rr_input,
    get_release_downsamplings,
)
from gnomad_constraint.pipeline.expected_counts import (
    check_apply_models_resources,
    get_coverage_model,
)
from gnomad_constraint.pipeline.expected_models import (
    check_dnm_cohorts,
    check_gnocchi_rr_args,
    check_rr_input_record,
    check_rr_site_features_ht,
    check_rr_training_ht,
    check_skip_coverage_model,
    get_rr_ridge_penalty,
)
from gnomad_constraint.pipeline.prepare_data import check_gerp_cutoffs_step
from gnomad_constraint.resources.constants import (
    CURRENT_VERSION,
    GENOMIC_FEATURE_COLUMNS,
    RR_BACKGROUND_FRACTION,
    RR_BACKGROUND_SEED,
    RR_CONTEXT_FEATURES,
    RR_FEATURE_SELECTION_ALL,
    RR_GENE_FLAGS_VERSION,
    RR_RIDGE_PENALTIES,
    RR_RIDGE_PENALTY,
    RR_TRAINING_N_PARTITIONS,
)
from gnomad_constraint.utils.import_data import (
    annotate_genomic_feature_summary,
    format_genomic_features,
)


class TestCheckRrInputRecord:
    """Test the check_rr_input_record function."""

    @staticmethod
    def _input_ht(n_rows: int = 5, selection: str = "all") -> hl.Table:
        """Return a stand-in training Table with ``n_rows`` rows."""
        return hl.utils.range_table(n_rows).annotate_globals(
            features={"AAA": ["a", "b"]}, rr_feature_selection=selection
        )

    @staticmethod
    def _output_ht(input_ht: Optional[hl.Table]) -> hl.Table:
        """Return an empty step output, recording ``input_ht`` if given."""
        ht = hl.utils.range_table(0).annotate_globals(ridge_penalty=0.3)
        if input_ht is not None:
            ht = ht.annotate_globals(
                rr_training_globals=input_ht.index_globals(),
                rr_training_row_count=input_ht.count(),
            )
        return ht

    def _check(self, output_ht: hl.Table, input_ht: hl.Table) -> None:
        """Check ``output_ht``'s record of ``input_ht``."""
        check_rr_input_record(output_ht, input_ht, "rr_training", "--tune-rr-penalty")

    def test_matching_input(self) -> None:
        """Test that an output made from the input as it is now passes."""
        self._check(self._output_ht(self._input_ht()), self._input_ht())

    def test_changed_rows(self) -> None:
        """
        Test that an input with another row count is rejected.

        Regression test: rerunning ``--create-rr-training-set`` without
        ``--tune-rr-penalty`` reused the old penalty without a warning.
        """
        with pytest.raises(ValueError, match="4 rows, but it has 5"):
            self._check(self._output_ht(self._input_ht(4)), self._input_ht())

    def test_changed_globals(self) -> None:
        """
        Test that an input with the same rows but other globals is rejected.

        Regression test: a training Table rebuilt with another
        ``--rr-feature-selection`` has the same rows, so the row count alone
        passed, and the penalty tuned for other features was used.
        """
        with pytest.raises(ValueError, match="other rr_feature_selection globals"):
            self._check(
                self._output_ht(self._input_ht()), self._input_ht(selection="1e-2")
            )
        # A global the input gained since is caught too.
        with pytest.raises(ValueError, match="other new_record globals"):
            self._check(
                self._output_ht(self._input_ht()),
                self._input_ht().annotate_globals(new_record=1),
            )

    def test_no_record(self) -> None:
        """Test that an output that doesn't record its input is rejected."""
        with pytest.raises(ValueError, match="doesn't record"):
            self._check(self._output_ht(None), self._input_ht())


class TestCheckGnocchiRrArgs:
    """Test the check_gnocchi_rr_args function."""

    @pytest.mark.parametrize(
        "gnocchi_rr, selection, penalties",
        [
            (False, "1e-2", [0.0, 5.0]),
            (True, RR_FEATURE_SELECTION_ALL, RR_RIDGE_PENALTIES),
        ],
    )
    def test_allowed(
        self, gnocchi_rr: bool, selection: str, penalties: List[float]
    ) -> None:
        """Test that the options are free without --gnocchi-rr, and their defaults with it."""
        check_gnocchi_rr_args(
            argparse.Namespace(
                gnocchi_rr=gnocchi_rr,
                rr_feature_selection=selection,
                rr_penalties=penalties,
            )
        )

    @pytest.mark.parametrize(
        "selection, penalties",
        [("1e-2", RR_RIDGE_PENALTIES), (RR_FEATURE_SELECTION_ALL, [0.0])],
    )
    def test_gnocchi_rr_conflicts(self, selection: str, penalties: List[float]) -> None:
        """Test that --gnocchi-rr can't be combined with --rr-feature-selection or --rr-penalties."""
        args = argparse.Namespace(
            gnocchi_rr=True, rr_feature_selection=selection, rr_penalties=penalties
        )
        with pytest.raises(ValueError, match="can't be combined"):
            check_gnocchi_rr_args(args)


class TestGetRrRidgePenalty:
    """Test the get_rr_ridge_penalty function."""

    def test_checked_penalty(self) -> None:
        """Test that the penalty is returned only for the training Table it was tuned on."""
        training_ht = TestCheckRrInputRecord._input_ht()
        tuning_ht = TestCheckRrInputRecord._output_ht(training_ht)
        assert get_rr_ridge_penalty(tuning_ht, training_ht) == 0.3
        with pytest.raises(ValueError, match="Rerun --tune-rr-penalty"):
            get_rr_ridge_penalty(
                tuning_ht, TestCheckRrInputRecord._input_ht(selection="bonferroni")
            )


class TestCheckRrSiteFeaturesHt:
    """Test the check_rr_site_features_ht function."""

    def test_site_features_of_other_genomic_features(self) -> None:
        """
        Test that site features made from genomic features re-imported since are rejected.

        Regression test: re-importing the genomic features (for example with chrX and
        chrY windows added) without rerunning the rr steps applied the old models to
        the new features with no error.
        """
        features_ht = hl.utils.range_table(5)
        dnm_ht = hl.utils.range_table(4).annotate_globals(dnm_cohorts={"a": "x"})
        site_ht = hl.utils.range_table(3).annotate_globals(
            rr_genomic_features_globals=features_ht.index_globals(),
            rr_genomic_features_row_count=features_ht.count(),
            rr_dnm_globals=dnm_ht.index_globals(),
            rr_dnm_row_count=dnm_ht.count(),
        )
        check_rr_site_features_ht(site_ht, features_ht, dnm_ht)
        with pytest.raises(ValueError, match="Rerun --create-rr-site-features"):
            check_rr_site_features_ht(site_ht, hl.utils.range_table(6), dnm_ht)
        with pytest.raises(ValueError, match="doesn't record"):
            check_rr_site_features_ht(hl.utils.range_table(3), features_ht, dnm_ht)

    def test_site_features_of_other_genomic_feature_values(self) -> None:
        """
        Test that site features made from other feature values in as many windows are rejected.

        Regression test: the genomic features import wrote no globals, so the site
        features' record of it was an empty struct and a row count, and a corrected
        matrix with the same windows passed. The import now records a summary of its
        windows and values (``annotate_genomic_feature_summary``).
        """

        def features_ht(value: float) -> hl.Table:
            ht = hl.Table.parallelize(
                [
                    {"element_id": e, **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, value)}
                    for e in ["chr1-0-1000", "chr1-1000-2000"]
                ],
                hl.tstruct(
                    element_id=hl.tstr,
                    **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, hl.tfloat64),
                ),
            )
            return annotate_genomic_feature_summary(format_genomic_features(ht))

        imported_ht = features_ht(1.0)
        dnm_ht = hl.utils.range_table(4)
        site_ht = hl.utils.range_table(3).annotate_globals(
            rr_genomic_features_globals=imported_ht.index_globals(),
            rr_genomic_features_row_count=imported_ht.count(),
            rr_dnm_globals=dnm_ht.index_globals(),
            rr_dnm_row_count=dnm_ht.count(),
        )
        check_rr_site_features_ht(site_ht, features_ht(1.0), dnm_ht)
        with pytest.raises(ValueError, match="other feature_summary globals"):
            check_rr_site_features_ht(site_ht, features_ht(2.0), dnm_ht)

    @pytest.mark.parametrize("change", ["rows", "cohorts"])
    def test_site_features_of_other_dnms(self, change: str) -> None:
        """
        Test that site features made from DNMs re-imported since are rejected.

        DNMs re-imported from other cohorts, with more rows or the same number of
        rows from other sources, without rerunning the rr steps, would leave rr
        trained on the old DNMs with no error.
        """
        features_ht = hl.utils.range_table(5)
        dnm_ht = hl.utils.range_table(4).annotate_globals(dnm_cohorts={"a": "x"})
        site_ht = hl.utils.range_table(3).annotate_globals(
            rr_genomic_features_globals=features_ht.index_globals(),
            rr_genomic_features_row_count=features_ht.count(),
            rr_dnm_globals=dnm_ht.index_globals(),
            rr_dnm_row_count=dnm_ht.count(),
        )
        new_dnm_ht = (
            hl.utils.range_table(8).annotate_globals(dnm_cohorts={"a": "x"})
            if change == "rows"
            else dnm_ht.annotate_globals(dnm_cohorts={"a": "x", "b": "y"})
        )
        with pytest.raises(ValueError, match="Rerun --create-rr-site-features"):
            check_rr_site_features_ht(site_ht, features_ht, new_dnm_ht)


class TestCheckDnmCohorts:
    """Test the check_dnm_cohorts function."""

    PATHS = {"asd": "gs://bucket/asd.txt", "ddd": "gs://bucket/ddd.txt"}

    def test_cohorts_as_listed(self) -> None:
        """Test that a DNM Table of the listed cohorts and files passes."""
        ht = hl.utils.range_table(1).annotate_globals(dnm_cohorts=self.PATHS)
        check_dnm_cohorts(ht, self.PATHS)

    @pytest.mark.parametrize(
        "recorded, match",
        [
            (None, "doesn't record"),
            ({"asd": "gs://bucket/asd.txt"}, r"\(ddd\)"),
            ({**PATHS, "chd": "gs://bucket/chd.txt"}, r"\(chd\)"),
            ({**PATHS, "asd": "gs://bucket/asd_v2.txt"}, r"\(asd\)"),
        ],
    )
    def test_other_cohorts(self, recorded: Optional[dict], match: str) -> None:
        """
        Test that DNMs imported from other cohorts or files than listed now are rejected.

        Regression test: ``--create-rr-site-features`` used whatever DNM Table was on
        disk, so a run after a cohort was added (ddd), removed (chd) or given a new
        file (asd), but before the DNMs were re-imported, trained rr on the old
        cohorts with no error.
        """
        ht = hl.utils.range_table(1)
        if recorded is not None:
            ht = ht.annotate_globals(dnm_cohorts=recorded)
        with pytest.raises(ValueError, match=match):
            check_dnm_cohorts(ht, self.PATHS)

    def test_resource_compared_by_path(self) -> None:
        """
        Test that a cohort read from a resource is compared by the resource's path.

        The import records a resource's path (the gnomAD de novos), so the DNM Table
        of the listed resource passes and one of another path is rejected.
        """
        sources = {**self.PATHS, "gnomad": TableResource(path="gs://bucket/dn.ht")}
        ht = hl.utils.range_table(1)
        check_dnm_cohorts(
            ht.annotate_globals(
                dnm_cohorts={**self.PATHS, "gnomad": "gs://bucket/dn.ht"}
            ),
            sources,
        )
        with pytest.raises(ValueError, match=r"\(gnomad\)"):
            check_dnm_cohorts(
                ht.annotate_globals(
                    dnm_cohorts={**self.PATHS, "gnomad": "gs://bucket/old.ht"}
                ),
                sources,
            )


class TestCheckRrTrainingHt:
    """Test the check_rr_training_ht function."""

    @staticmethod
    def _site_ht(n_rows: int = 5) -> hl.Table:
        """Return a stand-in site features Table with ``n_rows`` rows."""
        return hl.utils.range_table(n_rows).annotate_globals(
            rr_training_sites=hl.struct(background_seed=0)
        )

    def test_training_set_of_other_site_features(self) -> None:
        """
        Test that a training set made from site features rebuilt since is rejected.

        Regression test: after ``--create-rr-site-features --overwrite``, skipping
        ``--create-rr-training-set`` fit and applied models of the old sites with no
        error.
        """
        site_ht = self._site_ht()
        training_ht = hl.utils.range_table(3).annotate_globals(
            rr_site_features_globals=site_ht.index_globals(),
            rr_site_features_row_count=site_ht.count(),
        )
        check_rr_training_ht(training_ht, site_ht)
        with pytest.raises(ValueError, match="Rerun --create-rr-training-set"):
            check_rr_training_ht(training_ht, self._site_ht(6))
        with pytest.raises(ValueError, match="doesn't record"):
            check_rr_training_ht(hl.utils.range_table(3), site_ht)


class TestCheckSkipCoverageModel:
    """Test the check_skip_coverage_model function."""

    @pytest.mark.parametrize("skip_coverage_model", [False, True])
    def test_matching_setting(self, skip_coverage_model: bool) -> None:
        """Test that a setting matching preprocessing passes."""
        params_expr = hl.struct(skip_coverage_model=skip_coverage_model)
        check_skip_coverage_model(params_expr, skip_coverage_model)

    @pytest.mark.parametrize("skip_coverage_model", [False, True])
    def test_mismatched_setting(self, skip_coverage_model: bool) -> None:
        """Test that a setting different from preprocessing raises an error."""
        params_expr = hl.struct(skip_coverage_model=not skip_coverage_model)
        with pytest.raises(ValueError, match="Use the same setting"):
            check_skip_coverage_model(params_expr, skip_coverage_model)


class TestLogPlateauModels:
    """Test the log_plateau_models function."""

    @staticmethod
    def _training_ht() -> hl.Table:
        """
        Return a training Table of two regions, with the adj entry second.

        Only high coverage rows count, and a point at two coverages counts once, while
        two methylation levels of one substitution are two points.
        """
        rows = [
            # Methylation level, coverage band, CpG, region, observed per entry,
            # possible.
            (0, "high", False, "autosome_or_par", [9, 2], 10),
            (0, "high", False, "autosome_or_par", [9, 3], 10),
            (1, "high", True, "autosome_or_par", [9, 4], 10),
            (0, "low", None, "autosome_or_par", [9, 9], 10),
            (0, "high", False, "chrx_nonpar", [9, 1], 5),
        ]
        ht = hl.Table.parallelize(
            [
                dict(
                    context="ACG",
                    ref="C",
                    alt="T",
                    methylation_level=level,
                    build_model=hl.Struct(
                        high_or_low_coverage=band,
                        model_group=hl.Struct(cpg=cpg, genomic_region=region),
                    ),
                    observed_variants=observed,
                    possible_variants=possible,
                )
                for level, band, cpg, region, observed, possible in rows
            ],
            hl.tstruct(
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                build_model=hl.tstruct(
                    high_or_low_coverage=hl.tstr,
                    model_group=hl.tstruct(cpg=hl.tbool, genomic_region=hl.tstr),
                ),
                observed_variants=hl.tarray(hl.tint64),
                possible_variants=hl.tint64,
            ),
        )
        return ht.annotate_globals(
            exomes_freq_meta=[
                {"group": "adj", "gen_anc": "afr", "downsampling": "10"},
                {"group": "adj"},
            ]
        )

    def test_logs_full_dataset_models_and_counts(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that each region's full-dataset model is logged with its counts.

        The adj entry is second in the frequency metadata, so reading the first
        fails.
        """
        ht = self._training_ht()
        plateau_models = hl.literal(
            {
                hl.Struct(genomic_region="autosome_or_par"): [
                    hl.Struct(c=0.5, c0=0.4, k=1.0),
                    hl.Struct(c=0.1, c0=0.8, k=2.0),
                ],
                hl.Struct(genomic_region="chrx_nonpar"): [
                    hl.Struct(c=0.6, c0=0.3, k=1.0),
                    hl.Struct(c=0.2, c0=0.7, k=3.0),
                ],
            }
        )

        with caplog.at_level(logging.INFO, logger="expected_models"):
            expected_models.log_plateau_models(ht, plateau_models)

        messages = {
            region: message
            for message in caplog.messages
            for region in ["autosome_or_par", "chrx_nonpar"]
            if region in message
        }
        assert "{'points': 2, 'possible': 30, 'observed': 9}" in (
            messages["autosome_or_par"]
        )
        assert "c=0.1, c0=0.8, k=2.0" in messages["autosome_or_par"]
        assert "{'points': 1, 'possible': 5, 'observed': 1}" in messages["chrx_nonpar"]
        assert "c=0.2, c0=0.7, k=3.0" in messages["chrx_nonpar"]

    def test_logs_linear_models_and_counts(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that linear models, keyed by CpG status and region, are logged.

        Each CpG status of a region gets its own counts, so a log that grouped the
        counts by region alone fails.
        """
        ht = self._training_ht()
        plateau_models = hl.literal(
            {
                hl.Struct(cpg=False, genomic_region="autosome_or_par"): [
                    [0.5, 1.0],
                    [0.1, 2.0],
                ],
                hl.Struct(cpg=True, genomic_region="autosome_or_par"): [
                    [0.6, 1.0],
                    [0.3, 4.0],
                ],
                hl.Struct(cpg=False, genomic_region="chrx_nonpar"): [
                    [0.7, 1.0],
                    [0.2, 3.0],
                ],
            }
        )

        with caplog.at_level(logging.INFO, logger="expected_models"):
            expected_models.log_plateau_models(ht, plateau_models)

        def _logged(cpg: bool, region: str, counts: str, model: str) -> bool:
            """Return whether a message logs the group's counts and model."""
            return any(
                f"'cpg': {cpg}, 'genomic_region': '{region}'" in message
                and counts in message
                and model in message
                for message in caplog.messages
            )

        assert _logged(
            False,
            "autosome_or_par",
            "{'points': 1, 'possible': 20, 'observed': 5}",
            "[0.1, 2.0]",
        )
        assert _logged(
            True,
            "autosome_or_par",
            "{'points': 1, 'possible': 10, 'observed': 4}",
            "[0.3, 4.0]",
        )
        assert _logged(
            False,
            "chrx_nonpar",
            "{'points': 1, 'possible': 5, 'observed': 1}",
            "[0.2, 3.0]",
        )


class TestCheckApplyModelsResources:
    """Test the check_apply_models_resources function."""

    @pytest.fixture(scope="class")
    @classmethod
    def preprocessed_path(cls, tmp_path_factory: pytest.TempPathFactory) -> str:
        """Return the path of a preprocessed Table made with --skip-coverage-model."""
        path = os.path.join(tmp_path_factory.mktemp("preprocessed"), "pre.ht")
        ht = hl.utils.range_table(1).annotate_globals(
            apply_models_globals=hl.struct(skip_coverage_model=True)
        )
        ht.write(path)
        return path

    @staticmethod
    def _res(path: str) -> SimpleNamespace:
        """Return an apply step's resources with a mock resource check."""
        return SimpleNamespace(
            temp_preprocess_data_ht=TableResource(path),
            check_resource_existence=mock.Mock(),
        )

    def test_mismatch_reported_before_resource_check(
        self, preprocessed_path: str
    ) -> None:
        """
        Test that a --skip-coverage-model mismatch is reported before the resource check.

        Regression test: the resource check ran first, so a mismatch was reported
        as the coverage model missing ("Please add --build-models to the command
        line") instead of as the mismatch.
        """
        res = self._res(preprocessed_path)
        with pytest.raises(ValueError, match="Use the same setting"):
            check_apply_models_resources(res, skip_coverage_model=False)
        res.check_resource_existence.assert_not_called()

    def test_matching_setting_checks_resources(self, preprocessed_path: str) -> None:
        """Test that a matching setting goes on to the resource check."""
        res = self._res(preprocessed_path)
        check_apply_models_resources(res, skip_coverage_model=True)
        res.check_resource_existence.assert_called_once()

    def test_missing_preprocessed_table_checks_resources(self, tmp_path: str) -> None:
        """Test that a missing preprocessed Table is left to the resource check."""
        res = self._res(os.path.join(tmp_path, "missing.ht"))
        check_apply_models_resources(res, skip_coverage_model=False)
        res.check_resource_existence.assert_called_once()


class TestCheckGerpCutoffsStep:
    """Test the check_gerp_cutoffs_step function."""

    @pytest.mark.parametrize(
        "calculate_gerp_cutoffs, preprocess_data",
        [(True, True), (False, True), (False, False)],
    )
    def test_allowed(self, calculate_gerp_cutoffs: bool, preprocess_data: bool) -> None:
        """Test that the cutoffs can be calculated with preprocessing, or not at all."""
        check_gerp_cutoffs_step(calculate_gerp_cutoffs, preprocess_data)

    def test_without_preprocess_data(self) -> None:
        """
        Test that calculating the cutoffs without preprocessing raises an error.

        Regression test: the cutoffs are not saved and only ``--preprocess-data`` in
        the same command uses them, so on their own they were calculated and
        discarded, and a later ``--preprocess-data`` used the default cutoffs.
        """
        with pytest.raises(ValueError, match="--preprocess-data"):
            check_gerp_cutoffs_step(calculate_gerp_cutoffs=True, preprocess_data=False)


class TestCheckConstraintGroupInput:
    """Test the check_constraint_group_input function."""

    @pytest.mark.parametrize(
        "aggregate_per_variant_expected, apply_models_aggregated,"
        " use_aggregated_expected, warned",
        [
            # The route that is read wasn't run, and the other one was: the step
            # reads a Table from an earlier run.
            (False, True, False, True),
            (True, False, True, True),
            # The route that is read was run in this command, or neither was.
            (True, False, False, False),
            (False, True, True, False),
            (True, True, False, False),
            (True, True, True, False),
            (False, False, False, False),
            (False, False, True, False),
        ],
    )
    def test_warning(
        self,
        caplog: pytest.LogCaptureFixture,
        aggregate_per_variant_expected: bool,
        apply_models_aggregated: bool,
        use_aggregated_expected: bool,
        warned: bool,
    ) -> None:
        """
        Test the warning when the grouping step reads the other route's output.

        For example, ``--apply-models-aggregated --aggregate-by-constraint-groups``
        without ``--use-aggregated-expected`` groups the
        ``--aggregate-per-variant-expected`` output, maybe from an older run,
        rather than the Table just written.
        """
        with caplog.at_level(logging.WARNING, logger="constraint_metrics"):
            check_constraint_group_input(
                aggregate_per_variant_expected=aggregate_per_variant_expected,
                apply_models_aggregated=apply_models_aggregated,
                use_aggregated_expected=use_aggregated_expected,
            )
        assert bool(caplog.records) == warned


class TestCheckRegionalRrInput:
    """Test the check_regional_rr_input function."""

    MODELS = hl.Struct(coverage_model=[1.0, 0.5], log10_coverage=False)

    @classmethod
    def _per_variant_ht(cls, coverage_model: List[float]) -> hl.Table:
        """Return a three-row per-variant Table with the given apply_models_globals."""
        ht = hl.utils.range_table(3)
        return ht.annotate_globals(
            apply_models_globals=cls.MODELS.annotate(coverage_model=coverage_model)
        )

    @classmethod
    def _rr_ht(cls, record: bool, row_count: int = 3) -> hl.Table:
        """
        Return an empty rr Table, recording the per-variant Table it was normalized on.

        :param record: Whether ``rr_globals`` records the per-variant Table's models
            and row count.
        :param row_count: Row count to record for the per-variant Table. Default
            matches ``_per_variant_ht``.
        :return: rr Table.
        """
        rr_globals = hl.struct(ridge_penalty=0.3)
        if record:
            rr_globals = rr_globals.annotate(
                per_variant_apply_models_globals=hl.literal(cls.MODELS),
                per_variant_row_count=hl.int64(row_count),
            )
        return hl.utils.range_table(0).annotate_globals(rr_globals=rr_globals)

    @staticmethod
    def _no_rr_globals_ht() -> hl.Table:
        """Return an empty rr Table with no ``rr_globals``."""
        return hl.utils.range_table(0)

    def test_matching_models(self) -> None:
        """Test that an rr Table normalized on the same models passes."""
        check_regional_rr_input(
            self._per_variant_ht(self.MODELS.coverage_model), self._rr_ht(True)
        )

    def test_changed_models(self) -> None:
        """
        Test that rr normalized on a per-variant Table with other models is rejected.

        This happens when ``--apply-models-per-variant --overwrite`` is rerun after
        ``--compute-rr``, which leaves the rr normalization factors stale.
        """
        with pytest.raises(ValueError, match="different models"):
            check_regional_rr_input(self._per_variant_ht([1.0, 0.6]), self._rr_ht(True))

    def test_changed_row_count(self) -> None:
        """
        Test that rr normalized on a per-variant Table with other rows is rejected.

        The models only change when the data they are fit on changes, so a
        per-variant Table rebuilt from other data with the same models passed the
        model check, although the rr normalization factors no longer matched it.
        """
        with pytest.raises(ValueError, match="2 rows"):
            check_regional_rr_input(
                self._per_variant_ht(self.MODELS.coverage_model),
                self._rr_ht(True, row_count=2),
            )

    def test_no_rr_globals(self) -> None:
        """
        Test that an rr Table with no ``rr_globals`` is rejected.

        Regression test: such a Table was applied with only a warning, and then the
        release had no ``regional_rr_params``, as if rr hadn't been applied.
        """
        with pytest.raises(ValueError, match="doesn't record"):
            check_regional_rr_input(
                self._per_variant_ht(self.MODELS.coverage_model),
                self._no_rr_globals_ht(),
            )

    def test_rr_globals_without_the_record(self) -> None:
        """
        Test that ``rr_globals`` without the recorded models is rejected.

        Regression test: such a Table, from rr code older than the record, passed
        with a warning, and then ``--prepare-release`` raised a KeyError when it
        dropped ``per_variant_apply_models_globals`` from the release globals.
        """
        with pytest.raises(ValueError, match="doesn't record"):
            check_regional_rr_input(
                self._per_variant_ht(self.MODELS.coverage_model), self._rr_ht(False)
            )


class TestGetReleaseDownsamplings:
    """Test the get_release_downsamplings function."""

    def test_downsamplings(self) -> None:
        """Test that the downsampling levels are returned."""
        ht = hl.utils.range_table(1).annotate_globals(
            downsamplings=hl.struct(nfe=[10, 100])
        )
        assert get_release_downsamplings(ht) == hl.Struct(nfe=[10, 100])

    def test_no_downsamplings(self) -> None:
        """
        Test that a release Table without downsamplings raises a clear error.

        Regression test: without ``--include-downsamplings`` at preprocessing, the
        release Table has no ``downsamplings`` global, and the downsampling export
        failed with an AttributeError.
        """
        with pytest.raises(ValueError, match="--include-downsamplings"):
            get_release_downsamplings(hl.utils.range_table(1))


class TestGetCoverageModel:
    """Test the get_coverage_model function."""

    COEFFICIENTS = [0.1, 0.02]

    # Production coverage models saved as only their coefficients, with the high
    # coverage cutoff and scale they were built with: v4.1.1 on linear AN percent,
    # and the v2.1.1 autosome/PAR model on log10 median depth.
    OLD_MODELS = [
        ([-0.14479061495071816, 0.014710539963350573], 90, False),
        ([0.2200905508803188, 0.48448910713160426], 40, True),
    ]

    @staticmethod
    def _res(tmp_path: str, coverage_model: hl.expr.Expression) -> SimpleNamespace:
        """Return an apply step's resources with the coverage model written to disk."""
        path = os.path.join(tmp_path, "coverage.he")
        hl.experimental.write_expression(coverage_model, path)
        return SimpleNamespace(model_coverage=ExpressionResource(path))

    def test_skip_coverage_model(self) -> None:
        """Test that no coverage model is read when it is skipped."""
        res = SimpleNamespace(model_coverage=None)
        assert get_coverage_model(res, True, False, 90) == (None, False)

    @pytest.mark.parametrize(
        "saved_log10_coverage, log10_coverage, warned",
        [(True, False, False), (True, True, False), (False, False, False)]
        + [(False, True, True)],
    )
    def test_saved_setting(
        self,
        tmp_path: str,
        caplog: pytest.LogCaptureFixture,
        saved_log10_coverage: bool,
        log10_coverage: bool,
        warned: bool,
    ) -> None:
        """
        Test that the coverage scale saved with the model is used.

        Regression test: only the coefficients were saved, and building and applying
        each read ``--use-logarithmic-coverage-model``, so leaving the flag off one of
        the two commands applied the model on the wrong coverage scale with no error.
        The flag can only ask for log10, so passing it for a linear model warns.
        """
        res = self._res(
            tmp_path,
            hl.struct(
                coefficients=self.COEFFICIENTS, log10_coverage=saved_log10_coverage
            ),
        )
        with caplog.at_level(logging.WARNING, logger="expected_counts"):
            coefficients, log10 = get_coverage_model(res, False, log10_coverage, 90)
        assert hl.eval(coefficients) == self.COEFFICIENTS
        assert log10 == saved_log10_coverage
        assert bool(caplog.records) == warned

    @pytest.mark.parametrize(
        "coefficients, high_cov_cutoff, log10_coverage", OLD_MODELS
    )
    def test_model_without_setting(
        self,
        tmp_path: str,
        caplog: pytest.LogCaptureFixture,
        coefficients: List[float],
        high_cov_cutoff: int,
        log10_coverage: bool,
    ) -> None:
        """Test that a model saved as only its coefficients uses the flag, and warns."""
        res = self._res(tmp_path, hl.literal(coefficients))
        with caplog.at_level(logging.WARNING, logger="expected_counts"):
            result, log10 = get_coverage_model(
                res, False, log10_coverage, high_cov_cutoff
            )
        assert hl.eval(result) == coefficients
        assert log10 == log10_coverage
        assert "saved without" in caplog.text

    @pytest.mark.parametrize(
        "coefficients, high_cov_cutoff, log10_coverage", OLD_MODELS
    )
    def test_model_without_setting_wrong_flag(
        self,
        tmp_path: str,
        coefficients: List[float],
        high_cov_cutoff: int,
        log10_coverage: bool,
    ) -> None:
        """
        Test that a flag contradicting an old model's coefficients raises an error.

        The coverage model is fit to o/e scaled so high coverage sites are at 1, so
        on the scale it was built on it gives a correction close to 1 at the high
        coverage cutoff. On the other scale it's far from 1: -0.12 for the v4.1.1
        model on log10 coverage, and 19.6 for the v2.1.1 model on linear coverage.
        """
        res = self._res(tmp_path, hl.literal(coefficients))
        with pytest.raises(ValueError, match="look like it was built on"):
            get_coverage_model(res, False, not log10_coverage, high_cov_cutoff)


SCRIPTS = ["prepare_data", "expected_models", "expected_counts", "constraint_metrics"]
"""The pipeline scripts, in the order they run."""

GET_CONSTRAINT_RESOURCES = constraint_res.get_constraint_resources
"""The real ``get_constraint_resources``, for its signature once a test replaces it."""

COMMON_FLAGS = [
    "--version",
    "4.1.1",
    "--overwrite",
    "--test",
    "--directory-post-fix",
    "dir",
    "--path-post-fix",
    "path",
]
"""Flags every script takes, set to values other than their defaults."""

COMMON_ARGS = {
    "version": "4.1.1",
    "overwrite": True,
    "test": True,
    "directory_post_fix": "dir",
    "path_post_fix": "path",
}
"""The ``get_constraint_resources`` arguments ``COMMON_FLAGS`` should give."""


class _StopRun(Exception):
    """Raised by a stand-in for a function a script calls, to end the script run."""


def _script_path(script: str) -> str:
    """
    Return the path of a pipeline script.

    :param script: Script name, without ``.py``.
    :return: Path of the script.
    """
    return os.path.join(os.path.dirname(pipeline.__file__), f"{script}.py")


def _run_script(
    monkeypatch: pytest.MonkeyPatch, script: str, flags: List[str], stop: bool = True
) -> None:
    """
    Run a pipeline script as ``__main__``, until a stand-in raises ``_StopRun``.

    :param monkeypatch: pytest monkeypatch fixture.
    :param script: Script name, without ``.py``.
    :param flags: Command line flags.
    :param stop: Whether a stand-in ends the run by raising ``_StopRun``. If False,
        the script runs to its end. Default is True.
    :return: None.
    """
    monkeypatch.setattr(hl, "init", lambda *args, **kwargs: None)
    monkeypatch.setattr(hl, "copy_log", lambda *args, **kwargs: None)
    monkeypatch.setattr(sys, "argv", [f"{script}.py"] + flags)
    if stop:
        with pytest.raises(_StopRun):
            runpy.run_path(_script_path(script), run_name="__main__")
    else:
        runpy.run_path(_script_path(script), run_name="__main__")


class TestScriptResources:
    """Test the resources each script asks for and the options it reads."""

    @pytest.mark.parametrize(
        "script, flags, expected",
        [
            *[(script, [], {}) for script in SCRIPTS],
            *[(script, COMMON_FLAGS, COMMON_ARGS) for script in SCRIPTS],
            *[(script, ["--test-gene-list"], {"test": True}) for script in SCRIPTS],
            # No prepare_data.py step reads the models, so it doesn't pass them.
            ("prepare_data", ["--skip-coverage-model"], {}),
            ("expected_models", ["--skip-coverage-model"], {"models": ["plateau"]}),
            ("expected_counts", ["--skip-coverage-model"], {"models": ["plateau"]}),
            (
                "constraint_metrics",
                ["--skip-pre-rank-metrics"],
                {"skip_pre_rank_metrics": True},
            ),
            (
                "constraint_metrics",
                ["--use-aggregated-expected"],
                {"use_aggregated_expected": True},
            ),
            (
                "constraint_metrics",
                ["--apply-regional-rr"],
                {"apply_regional_rr": True},
            ),
            # Only a selection from the screen makes it an input of the training set.
            ("expected_models", ["--rr-feature-selection", "all"], {}),
            (
                "expected_models",
                ["--rr-feature-selection", "bonferroni"],
                {"rr_feature_screen": True},
            ),
            (
                "expected_models",
                ["--rr-feature-selection", "1e-2"],
                {"rr_feature_screen": True},
            ),
            # A Gnocchi-style rr run selects from the screen and has its own Tables.
            (
                "expected_models",
                ["--gnocchi-rr"],
                {"rr_feature_screen": True, "gnocchi_rr": True},
            ),
            ("expected_counts", ["--gnocchi-rr"], {"gnocchi_rr": True}),
            (
                "constraint_metrics",
                ["--apply-regional-rr", "--gnocchi-rr"],
                {"apply_regional_rr": True, "gnocchi_rr": True},
            ),
        ],
    )
    def test_get_constraint_resources_call(
        self,
        monkeypatch: pytest.MonkeyPatch,
        script: str,
        flags: List[str],
        expected: Dict[str, Any],
    ) -> None:
        """
        Test the whole ``get_constraint_resources`` call each script makes.

        The resources decide which Tables each step reads and checks, so a flag
        that doesn't reach the call makes a step check or read the wrong Tables.
        Regression test: ``constraint_metrics.py`` had no ``--skip-coverage-model``,
        and an earlier version of this test only checked ``models`` in three
        scripts, so it passed with ``use_aggregated_expected`` dropped from the
        ``constraint_metrics.py`` call.
        """
        calls = []

        def get_resources(*args: Any, **kwargs: Any) -> None:
            calls.append(
                inspect.signature(GET_CONSTRAINT_RESOURCES).bind(*args, **kwargs)
            )
            raise _StopRun

        monkeypatch.setattr(constraint_res, "get_constraint_resources", get_resources)
        _run_script(monkeypatch, script, flags)

        call = calls[0]
        call.apply_defaults()
        call.arguments["models"] = list(call.arguments["models"])
        assert call.arguments == {
            "version": CURRENT_VERSION,
            "overwrite": False,
            "test": False,
            "models": ["plateau", "coverage"],
            "directory_post_fix": None,
            "path_post_fix": None,
            "skip_pre_rank_metrics": False,
            "use_aggregated_expected": False,
            "apply_regional_rr": False,
            "rr_feature_screen": False,
            "gnocchi_rr": False,
            **expected,
        }

    def test_import_genomic_features_records_summary(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """
        Test that ``prepare_data.py --import-genomic-features`` writes the feature summary.

        Regression test: the import wrote no globals, so the rr steps' record of the
        genomic features was an empty struct and a row count, and re-imported
        features with other values in as many windows passed their checks.
        """
        imported = hl.Table.parallelize(
            [
                {
                    "element_id": "chr1-0-1000",
                    **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, 2.0),
                },
            ],
            hl.tstruct(
                element_id=hl.tstr,
                **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, hl.tfloat64),
            ),
        )
        resources = mock.MagicMock()
        res = resources.import_genomic_features
        res.genomic_features_ht.path = "gs://bucket/features.ht"
        monkeypatch.setattr(
            constraint_res, "get_constraint_resources", lambda *a, **k: resources
        )
        monkeypatch.setattr(hl, "import_table", lambda *a, **k: imported)
        monkeypatch.setattr(hl.Table, "checkpoint", lambda ht, *a, **k: ht)
        written = []

        def write(ht: hl.Table, path: str, overwrite: bool = False) -> None:
            written.append((path, hl.eval(ht.globals)))
            raise _StopRun

        monkeypatch.setattr(hl.Table, "write", write)
        _run_script(monkeypatch, "prepare_data", ["--import-genomic-features"])

        expected = hl.eval(
            annotate_genomic_feature_summary(
                format_genomic_features(imported)
            ).feature_summary
        )
        assert written == [
            ("gs://bucket/features.ht", hl.Struct(feature_summary=expected))
        ]

    @pytest.mark.parametrize("skip_coverage_model", [False, True])
    def test_preprocess_data_skip_coverage_model(
        self, monkeypatch: pytest.MonkeyPatch, skip_coverage_model: bool
    ) -> None:
        """
        Test that ``prepare_data.py --preprocess-data`` passes ``--skip-coverage-model`` on.

        ``prepare_data.py`` doesn't pass ``models`` to ``get_constraint_resources``,
        so the flag reaches the rest of the pipeline only through the preprocessed
        Table, which the later scripts check their own flag against.
        """
        calls = []

        def prepare(*args: Any, **kwargs: Any) -> None:
            calls.append(kwargs)
            raise _StopRun

        monkeypatch.setattr(
            constraint_res,
            "get_constraint_resources",
            lambda *args, **kwargs: mock.MagicMock(),
        )
        monkeypatch.setattr(
            constraint_utils, "prepare_ht_for_constraint_calculations", prepare
        )
        flags = ["--preprocess-data"]
        if skip_coverage_model:
            flags.append("--skip-coverage-model")
        _run_script(monkeypatch, "prepare_data", flags)

        assert calls[0]["skip_coverage_model"] == skip_coverage_model

    @pytest.mark.parametrize("overwrite", [False, True])
    @pytest.mark.parametrize("empty", [False, True])
    def test_import_dnms(
        self,
        monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture,
        overwrite: bool,
        empty: bool,
    ) -> None:
        """
        Test what ``prepare_data.py --import-dnms`` checks, reads, combines and writes.

        The step's inputs are checked before any cohort is read. A cohort with a file
        is read from its own input path with its own import arguments, a cohort with a
        resource (the gnomAD de novos) is read from that resource, and each is
        formatted with its own function. The cohorts are combined with the paths they
        were read from as their sources. The result is checkpointed to a temporary
        file and its variants counted per cohort; only if every cohort has variants is
        it written to the step's output path, with ``--overwrite`` passed on.
        """
        events = []
        resource_reads = []

        class StandInResource(TableResource):
            """A cohort's resource that records each read instead of reading."""

            def ht(self, *args: Any, **kwargs: Any) -> str:
                events.append("read")
                resource_reads.append(self.path)
                return f"read {self.path}"

        sources = {
            c: (
                StandInResource(path=f"gs://bucket/{c}.ht")
                if isinstance(source, TableResource)
                else f"gs://bucket/{c}.txt"
            )
            for c, source in constraint_res.get_dnm_sources().items()
        }
        files = {c for c, source in sources.items() if isinstance(source, str)}
        paths = {c: s if c in files else s.path for c, s in sources.items()}
        resources = mock.MagicMock()
        res = resources.import_dnms
        res.check_resource_existence.side_effect = lambda: events.append("check")
        res.dnm_ht.path = "gs://bucket/dnm.ht"
        for cohort, source in sources.items():
            setattr(res, cohort, source)
        monkeypatch.setattr(
            constraint_res, "get_constraint_resources", lambda *a, **k: resources
        )
        reads = {}

        def import_table(path: str, **kwargs: Any) -> str:
            events.append("read")
            reads[path] = kwargs
            return f"read {path}"

        monkeypatch.setattr(hl, "import_table", import_table)
        formats = {
            cohort: import_data_utils.DnmCohortFormat(
                lambda ht, cohort=cohort: (cohort, ht), {"args of": cohort}
            )
            for cohort in sources
        }
        monkeypatch.setattr(import_data_utils, "DNM_COHORT_FORMATS", formats)
        combined = []
        # Every cohort lists one variant, and the first cohort another, unless one is
        # empty: then only the first cohort lists any.
        first = next(iter(paths))
        dnm_ht = hl.Table.parallelize(
            [{"cohorts": {first}}, {"cohorts": set() if empty else set(paths)}],
            hl.tstruct(cohorts=hl.tset(hl.tstr)),
        ).annotate_globals(dnm_cohorts=paths)

        def checkpoint(path: str) -> hl.Table:
            events.append("checkpoint")
            return dnm_ht

        monkeypatch.setattr(
            hl.Table,
            "write",
            lambda ht, path, overwrite=False: events.append(("write", path, overwrite)),
        )

        def combine(
            cohort_hts: Dict[str, Any], cohort_sources: Dict[str, str]
        ) -> mock.MagicMock:
            combined.append((cohort_hts, cohort_sources))
            return mock.MagicMock(checkpoint=checkpoint)

        monkeypatch.setattr(import_data_utils, "combine_dnm_cohorts", combine)
        flags = ["--import-dnms"] + (["--overwrite"] if overwrite else [])
        with caplog.at_level(logging.INFO, logger="prepare_data"):
            if empty:
                with pytest.raises(ValueError, match="have no variants"):
                    _run_script(monkeypatch, "prepare_data", flags, stop=False)
            else:
                _run_script(monkeypatch, "prepare_data", flags, stop=False)

        written = [] if empty else [("write", "gs://bucket/dnm.ht", overwrite)]
        assert events == ["check", *["read"] * len(paths), "checkpoint", *written]
        assert reads == {paths[c]: {"args of": c} for c in files}
        assert resource_reads == [paths[c] for c in sources if c not in files]
        assert files and resource_reads
        assert combined == [
            ({c: (c, f"read {path}") for c, path in paths.items()}, paths)
        ]
        # logging keeps a lone dict argument as the record's args.
        counts = [r.args for r in caplog.records if "per cohort" in r.msg]
        assert counts == ([] if empty else [{c: 2 if c == first else 1 for c in paths}])

    @pytest.mark.parametrize(
        "script, step, function",
        [
            ("prepare_data", "--compute-gene-quality-metrics", "get_gencode_cds_ht"),
            ("constraint_metrics", "--compute-constraint-metrics", "get_gencode_ht"),
        ],
    )
    @pytest.mark.parametrize(
        "flags, expected",
        [
            ([], {}),
            (
                COMMON_FLAGS,
                {
                    "version": "4.1.1",
                    "overwrite": True,
                    "test": True,
                    "directory_post_fix": "dir",
                },
            ),
            (["--test-gene-list"], {"test": True}),
            (["--directory-post-fix", "dir"], {"directory_post_fix": "dir"}),
        ],
    )
    def test_gencode_checkpoints_follow_the_run(
        self,
        monkeypatch: pytest.MonkeyPatch,
        script: str,
        step: str,
        function: str,
        flags: List[str],
        expected: Dict[str, Any],
    ) -> None:
        """
        Test that the steps that read GENCODE keep its checkpoints under the run's root.

        Guards against a step no longer passing ``--test``, ``--test-gene-list``,
        ``--directory-post-fix`` or ``--overwrite`` on: without ``test``, a test run
        would write its GENCODE checkpoints under the production root, where a
        production run reads them. The resource tests call the functions directly, so
        they pass whatever the scripts pass.
        """
        signature = inspect.signature(getattr(constraint_res, function))
        calls = []

        def get_gencode(*args: Any, **kwargs: Any) -> None:
            calls.append(signature.bind(*args, **kwargs))
            raise _StopRun

        monkeypatch.setattr(
            constraint_res,
            "get_constraint_resources",
            lambda *args, **kwargs: mock.MagicMock(),
        )
        monkeypatch.setattr(constraint_res, function, get_gencode)
        _run_script(monkeypatch, script, [step, *flags])

        call = calls[0]
        call.apply_defaults()
        assert call.arguments == {
            "version": CURRENT_VERSION,
            "overwrite": False,
            "test": False,
            "directory_post_fix": None,
            **expected,
        }

    @pytest.mark.parametrize(
        "rr_flags",
        [[], ["--apply-regional-rr"], ["--apply-regional-rr", "--gnocchi-rr"]],
    )
    def test_aggregate_per_variant_expected_rr(
        self, monkeypatch: pytest.MonkeyPatch, rr_flags: List[str]
    ) -> None:
        """
        Test that ``--aggregate-per-variant-expected`` checks and applies rr with the flag.

        Regression test: no test ran this part of ``main``, so the suite still passed
        with the check removed and the rr Table no longer passed to
        ``aggregate_per_variant_expected_ht``, which would write unscaled counts.
        Also guards against applying rr computed from models that ``--train-rr-models``
        has since replaced: the rr Table's record of its models is checked too, and
        with ``--gnocchi-rr`` the error names the command that writes the Gnocchi rr.
        """
        apply_regional_rr = bool(rr_flags)
        parse_args = argparse.ArgumentParser.parse_args
        parsers = []

        def get_parser(parser: argparse.ArgumentParser, *args: Any) -> None:
            parsers.append(parser)
            raise _StopRun

        monkeypatch.setattr(argparse.ArgumentParser, "parse_args", get_parser)
        _run_script(monkeypatch, "constraint_metrics", [])
        args = parse_args(parsers[0], ["--aggregate-per-variant-expected", *rr_flags])

        resources = mock.MagicMock()
        checks = []
        record_checks = []
        aggregates = []

        def aggregate(ht: Any, **kwargs: Any) -> mock.MagicMock:
            aggregates.append((ht, kwargs))
            return mock.MagicMock()

        monkeypatch.setattr(
            constraint_res, "get_constraint_resources", lambda *a, **k: resources
        )
        monkeypatch.setattr(
            constraint_metrics, "check_regional_rr_input", lambda *a: checks.append(a)
        )
        monkeypatch.setattr(
            constraint_metrics,
            "check_rr_input_record",
            lambda *a: record_checks.append(a),
        )
        monkeypatch.setattr(
            constraint_metrics, "aggregate_per_variant_expected_ht", aggregate
        )
        monkeypatch.setattr(hl, "_set_flags", lambda **kwargs: None)
        constraint_metrics.main(args)

        res = resources.aggregate_per_variant_expected
        per_variant_ht = res.per_variant_apply_ht.ht.return_value
        rr_ht = res.regional_rr_ht.ht.return_value if apply_regional_rr else None
        assert checks == ([(per_variant_ht, rr_ht)] if apply_regional_rr else [])
        assert record_checks == (
            [
                (
                    rr_ht,
                    res.rr_models_ht.ht.return_value,
                    "rr_models",
                    " ".join(["expected_counts.py --compute-rr", *rr_flags[1:]]),
                )
            ]
            if apply_regional_rr
            else []
        )
        assert aggregates == [(per_variant_ht, {"regional_rr_ht": rr_ht})]

    def test_gnocchi_rr_needs_apply_regional_rr(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Test that ``constraint_metrics.py --gnocchi-rr`` needs ``--apply-regional-rr``."""
        with pytest.raises(ValueError, match="needs --apply-regional-rr"):
            self._run_main(
                monkeypatch,
                constraint_metrics,
                ["--aggregate-per-variant-expected", "--gnocchi-rr"],
                {},
            )

    @staticmethod
    def _run_main(
        monkeypatch: pytest.MonkeyPatch,
        module: Any,
        flags: List[str],
        stubs: Dict[str, Any],
    ) -> mock.MagicMock:
        """
        Run a script's ``main`` with ``flags``, stand-in resources and stubbed functions.

        :param monkeypatch: pytest monkeypatch fixture.
        :param module: Imported pipeline script module.
        :param flags: Command line flags.
        :param stubs: Functions to replace in the module, by name.
        :return: The stand-in resources ``main`` got.
        """
        parse_args = argparse.ArgumentParser.parse_args
        parsers = []

        def get_parser(parser: argparse.ArgumentParser, *args: Any) -> None:
            parsers.append(parser)
            raise _StopRun

        monkeypatch.setattr(argparse.ArgumentParser, "parse_args", get_parser)
        _run_script(monkeypatch, module.__name__.split(".")[-1], [])
        args = parse_args(parsers[0], flags)

        resources = mock.MagicMock()
        monkeypatch.setattr(
            constraint_res, "get_constraint_resources", lambda *a, **k: resources
        )
        for name, stub in stubs.items():
            monkeypatch.setattr(module, name, stub)
        module.main(args)
        return resources

    @staticmethod
    def _recorder(
        calls: list,
        out: Any = None,
        order: Optional[List[str]] = None,
        name: str = "",
    ) -> Any:
        """
        Return a stand-in that records its arguments and returns ``out``.

        :param calls: List to append each call's ``(args, kwargs)`` to.
        :param out: Value to return. Default is a new MagicMock per call.
        :param order: List to append ``name`` to on each call, shared between
            stand-ins to check the order of their calls. Default is None.
        :param name: Name appended to ``order``. Default is "".
        :return: The stand-in function.
        """

        def record(*args: Any, **kwargs: Any) -> Any:
            calls.append((args, kwargs))
            if order is not None:
                order.append(name)
            return mock.MagicMock() if out is None else out

        return record

    @pytest.mark.parametrize(
        "flags, form, weighted",
        [
            ([], "exponential", True),
            (["--no-use-weights"], "exponential", False),
            (["--plateau-model-form", "linear"], "linear", False),
            (["--plateau-model-form", "linear", "--use-weights"], "linear", True),
        ],
    )
    def test_build_models(
        self,
        monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture,
        flags: List[str],
        form: str,
        weighted: bool,
    ) -> None:
        """
        Test that ``--build-models`` builds and saves plateau models of the chosen form.

        The exponential form is the default, fit per region alone
        (``EXPONENTIAL_PLATEAU_GROUPING``), and the lines per full build model group;
        the saved models are logged. ``--use-weights`` and ``--no-use-weights`` set
        the form's weighting; without either, the form keeps its own from
        gnomad_methods (the exponential models weighted, and the lines not). The
        weighting is logged, so a run records it.
        """
        builds = []
        writes = []
        logs = []
        plateau_models = mock.MagicMock()
        monkeypatch.setattr(hl.experimental, "write_expression", self._recorder(writes))
        caplog.set_level(logging.INFO)
        resources = self._run_main(
            monkeypatch,
            expected_models,
            ["--build-models"] + flags,
            {
                "print_global_struct": lambda *args: None,
                "check_skip_coverage_model": lambda *args: None,
                "build_models": self._recorder(builds, ([0.5, 0.01], plateau_models)),
                "log_plateau_models": self._recorder(logs),
            },
        )
        res = resources.build_models
        ht = res.train_ht.ht.return_value
        assert builds == [
            (
                (ht, ht.exomes_coverage),
                {
                    "model_group_expr": ht.build_model,
                    "skip_coverage_model": False,
                    "log10_coverage": False,
                    "plateau_model_form": get_plateau_model_form(
                        form,
                        weighted=weighted,
                        model_group_fields=(
                            ("genomic_region",) if form == "exponential" else None
                        ),
                    ),
                },
            )
        ]
        assert writes[0] == (
            (plateau_models, res.model_plateau.path),
            {"overwrite": False},
        )
        assert writes[1][0][1] == res.model_coverage.path
        assert logs == [((ht, res.model_plateau.he.return_value), {})]
        label = "weighted" if weighted else "unweighted"
        assert f"Building {form} plateau models ({label})" in caplog.text

    @pytest.mark.parametrize("skip_filter", [False, True])
    def test_create_rr_site_features(
        self, monkeypatch: pytest.MonkeyPatch, skip_filter: bool
    ) -> None:
        """
        Test what ``--create-rr-site-features`` passes and writes.

        Regression test: no test ran the rr steps in ``main``, so the suite still
        passed with the background fraction and seed swapped or
        ``--skip-qc-flagged-gene-filter`` ignored. The DNM Table is checked against
        ``get_dnm_sources`` before the sites are made, and the site features record the
        genomic features they were annotated from.
        """
        calls = []
        checks = []
        order = []
        site_ht = mock.MagicMock()
        flags = ["--create-rr-site-features"]
        if skip_filter:
            flags.append("--skip-qc-flagged-gene-filter")
        resources = self._run_main(
            monkeypatch,
            expected_models,
            flags,
            {
                "check_dnm_cohorts": self._recorder(checks, order=order, name="check"),
                "create_rr_site_features_ht": self._recorder(
                    calls, site_ht, order=order, name="create"
                ),
            },
        )
        res = resources.create_rr_site_features
        assert order == ["check", "create"]
        assert len(checks) == 1
        (dnm_ht, sources), kwargs = checks[0]
        assert dnm_ht is res.dnm_ht.ht.return_value and not kwargs
        # A resource is a new object on each call, so compare the paths.
        assert {c: getattr(s, "path", s) for c, s in sources.items()} == {
            c: getattr(s, "path", s)
            for c, s in constraint_res.get_dnm_sources().items()
        }
        assert calls == [
            (
                (
                    res.temp_preprocess_data_ht.ht.return_value,
                    res.dnm_ht.ht.return_value,
                    res.genomic_features_ht.ht.return_value,
                    RR_BACKGROUND_FRACTION,
                    RR_BACKGROUND_SEED,
                ),
                {
                    "gene_flags_ht": (
                        None if skip_filter else res.gene_flags_ht.ht.return_value
                    ),
                    "gene_flags_version": RR_GENE_FLAGS_VERSION,
                },
            )
        ]
        features_ht = res.genomic_features_ht.ht.return_value
        dnm_ht = res.dnm_ht.ht.return_value
        site_ht.annotate_globals.assert_called_once_with(
            rr_genomic_features_globals=features_ht.index_globals.return_value,
            rr_genomic_features_row_count=features_ht.count.return_value,
            rr_dnm_globals=dnm_ht.index_globals.return_value,
            rr_dnm_row_count=dnm_ht.count.return_value,
        )
        recorded = site_ht.annotate_globals.return_value
        coalesced = recorded.checkpoint.return_value.naive_coalesce
        coalesced.assert_called_once_with(RR_TRAINING_N_PARTITIONS)
        coalesced.return_value.write.assert_called_once_with(
            res.rr_site_features_ht.path, overwrite=False
        )

    @pytest.mark.parametrize(
        "flags, selection",
        [
            ([], "all"),
            (["--rr-feature-selection", "all"], "all"),
            (["--rr-feature-selection", "bonferroni"], "bonferroni"),
            (["--rr-feature-selection", "1e-2"], "1e-2"),
            (["--gnocchi-rr"], "bonferroni"),
        ],
    )
    def test_create_rr_training_set(
        self, monkeypatch: pytest.MonkeyPatch, flags: List[str], selection: str
    ) -> None:
        """
        Test that ``--create-rr-training-set`` passes the features and folds and keeps the record.

        gnomad_methods' prepare keeps only the ``features`` global, so the step has
        to carry the site features' ``rr_training_sites`` and the feature selection.
        With a cutoff, the features are those selected from the screen, after checking
        the screen is of these site features; by default, every feature in
        ``RR_CONTEXT_FEATURES``. ``--gnocchi-rr`` selects at the Bonferroni cutoff.
        The site features are first checked against the genomic features, before any
        other work.
        """
        calls = []
        folds = []
        checks = []
        site_checks = []
        selects = []
        order = []
        selected = {"AAA": ["GC_content_1k"]}
        training_ht = mock.MagicMock()
        resources = self._run_main(
            monkeypatch,
            expected_models,
            ["--create-rr-training-set"] + flags,
            {
                "prepare_regional_mutation_rate_training_ht": self._recorder(
                    calls, training_ht, order, "prepare"
                ),
                "get_rr_fold_expr": self._recorder(folds, "fold"),
                "check_rr_input_record": self._recorder(checks, None, order, "screen"),
                "check_rr_site_features_ht": self._recorder(
                    site_checks, None, order, "site"
                ),
                "select_rr_features": self._recorder(
                    selects, selected, order, "select"
                ),
            },
        )
        res = resources.create_rr_training_set
        site_ht = res.rr_site_features_ht.ht.return_value
        selected_all = selection == "all"
        assert site_checks == [
            (
                (
                    site_ht,
                    res.genomic_features_ht.ht.return_value,
                    res.dnm_ht.ht.return_value,
                ),
                {},
            )
        ]
        assert order == (
            ["site", "prepare"]
            if selected_all
            else ["site", "screen", "select", "prepare"]
        )
        screen_ht = res.rr_feature_screen_ht.ht.return_value
        assert folds == [((site_ht.locus,), {})]
        assert checks == (
            []
            if selected_all
            else [
                (
                    (screen_ht, site_ht, "rr_site_features", "--screen-rr-features"),
                    {},
                )
            ]
        )
        assert selects == ([] if selected_all else [((screen_ht, selection), {})])
        features = RR_CONTEXT_FEATURES if selected_all else selected
        assert calls == [((site_ht, features), {"fold_expr": "fold"})]
        training_ht.annotate_globals.assert_called_once_with(
            rr_training_sites=site_ht.index_globals.return_value.rr_training_sites,
            rr_feature_selection=selection,
            rr_site_features_globals=site_ht.index_globals.return_value,
            rr_site_features_row_count=site_ht.count.return_value,
        )
        training_ht.annotate_globals.return_value.write.assert_called_once_with(
            res.rr_training_ht.path, overwrite=False
        )

    def test_screen_rr_features(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """
        Test that ``--screen-rr-features`` screens every feature of the site features.

        The screen runs on the site features prepared with ``RR_CONTEXT_FEATURES``,
        so every feature a model could use is tested, and records the site features'
        globals and row count for ``--create-rr-training-set`` to check.
        """
        prepares = []
        screens = []
        screen_ht = mock.MagicMock()
        resources = self._run_main(
            monkeypatch,
            expected_models,
            ["--screen-rr-features"],
            {
                "prepare_regional_mutation_rate_training_ht": self._recorder(
                    prepares, "prepared"
                ),
                "screen_regional_mutation_rate_features": self._recorder(
                    screens, screen_ht
                ),
            },
        )
        res = resources.screen_rr_features
        assert prepares == [
            ((res.rr_site_features_ht.ht.return_value, RR_CONTEXT_FEATURES), {})
        ]
        assert screens == [(("prepared",), {})]
        site_ht = res.rr_site_features_ht.ht.return_value
        screen_ht.annotate_globals.assert_called_once_with(
            rr_site_features_globals=site_ht.index_globals.return_value,
            rr_site_features_row_count=site_ht.count.return_value,
        )
        screen_ht.annotate_globals.return_value.write.assert_called_once_with(
            res.rr_feature_screen_ht.path, overwrite=False
        )

    @pytest.mark.parametrize("value", ["none", "0", "1.5", "-1e-3"])
    def test_rr_feature_selection_must_be_valid(self, value: str) -> None:
        """Test that --rr-feature-selection takes only "all", "bonferroni", or a cutoff in (0, 1]."""
        for ok in ["all", "bonferroni", "1e-2", "1"]:
            assert expected_models.rr_feature_selection_arg(ok) == ok
        with pytest.raises(argparse.ArgumentTypeError, match="p-value cutoff"):
            expected_models.rr_feature_selection_arg(value)

    @pytest.mark.parametrize(
        "flags, penalties, fallback",
        [
            ([], RR_RIDGE_PENALTIES, RR_RIDGE_PENALTY),
            (["--rr-penalties", "0.1", "0.2"], [0.1, 0.2], RR_RIDGE_PENALTY),
            (["--rr-penalties", "0"], [0.0], 0.0),
            (["--rr-penalties", "300"], [300.0], 300.0),
            (["--gnocchi-rr"], [0.0], 0.0),
        ],
    )
    def test_tune_rr_penalty(
        self,
        monkeypatch: pytest.MonkeyPatch,
        flags: List[str],
        penalties: List[float],
        fallback: float,
    ) -> None:
        """
        Test that ``--tune-rr-penalty`` tunes the given penalties and records its choice.

        The fallback penalty, used when no held-out sites can be scored, is
        ``RR_RIDGE_PENALTY``, or the only penalty given (0 with ``--gnocchi-rr``).
        The training set is checked against the site features, and its globals and
        row count are recorded for ``--train-rr-models`` to check.

        Regression test: with ``--rr-penalties 0``, a ``--test`` run, which has no
        held-out sites, fit Gnocchi's recipe with ``RR_RIDGE_PENALTY``.
        """
        tunes = []
        chooses = []
        checks = []
        order = []
        tuning_ht = mock.MagicMock()
        resources = self._run_main(
            monkeypatch,
            expected_models,
            ["--tune-rr-penalty"] + flags,
            {
                "tune_regional_mutation_rate_penalty": self._recorder(
                    tunes, tuning_ht, order, "tune"
                ),
                "choose_regional_mutation_rate_penalty": self._recorder(
                    chooses, 0.2, order, "choose"
                ),
                "check_rr_training_ht": self._recorder(checks, None, order, "check"),
            },
        )
        res = resources.tune_rr_penalty
        training_ht = res.rr_training_ht.ht.return_value
        assert checks == [((training_ht, res.rr_site_features_ht.ht.return_value), {})]
        assert order == ["check", "tune", "choose"]
        assert tunes == [((training_ht, penalties), {})]
        assert chooses == [((tuning_ht, fallback), {})]
        tuning_ht.annotate_globals.assert_called_once_with(
            ridge_penalty=0.2,
            rr_training_globals=training_ht.index_globals.return_value,
            rr_training_row_count=training_ht.count.return_value,
        )

    def test_train_rr_models(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """
        Test that ``--train-rr-models`` fits with the checked, tuned penalty.

        The training set is checked against the site features, and the models record
        it for ``--compute-rr`` to check.

        Regression test: the suite still passed with the penalty hard-coded instead
        of read from the tuning Table.
        """
        penalties = []
        fits = []
        checks = []
        order = []
        models_ht = mock.MagicMock()
        resources = self._run_main(
            monkeypatch,
            expected_models,
            ["--train-rr-models"],
            {
                "get_rr_ridge_penalty": self._recorder(
                    penalties, 0.2, order, "penalty"
                ),
                "fit_regional_mutation_rate_models": self._recorder(
                    fits, models_ht, order, "fit"
                ),
                "check_rr_training_ht": self._recorder(checks, None, order, "check"),
            },
        )
        res = resources.train_rr_models
        training_ht = res.rr_training_ht.ht.return_value
        assert checks == [((training_ht, res.rr_site_features_ht.ht.return_value), {})]
        assert order == ["check", "penalty", "fit"]
        assert penalties == [
            ((res.rr_penalty_tuning_ht.ht.return_value, training_ht), {})
        ]
        assert fits == [((training_ht, 0.2), {})]
        training_globals = training_ht.index_globals.return_value
        models_ht.annotate_globals.assert_called_once_with(
            rr_training_sites=training_globals.rr_training_sites,
            rr_feature_selection=training_globals.rr_feature_selection,
            rr_training_globals=training_globals,
            rr_training_row_count=training_ht.count.return_value,
        )
        models_ht.annotate_globals.return_value.write.assert_called_once_with(
            res.rr_models_ht.path, overwrite=False
        )

    @pytest.mark.parametrize(
        "flags, normalize",
        [([], True), (["--skip-rr-normalization"], False), (["--gnocchi-rr"], False)],
    )
    def test_compute_rr(
        self, monkeypatch: pytest.MonkeyPatch, flags: List[str], normalize: bool
    ) -> None:
        """
        Test that ``--compute-rr`` passes the features, models and per-variant Table in order.

        Regression test: the suite still passed with the first two swapped. rr is
        normalized unless ``--skip-rr-normalization`` or ``--gnocchi-rr`` is given.
        Before that, the site features are checked against the genomic features, the
        training set against the site features, and the models against the training
        set. The rr Table records the models' globals and row count, which
        ``--apply-regional-rr`` checks.
        """
        calls = []
        site_checks = []
        training_checks = []
        model_checks = []
        order = []
        rr_ht = mock.MagicMock()
        resources = self._run_main(
            monkeypatch,
            expected_counts,
            ["--compute-rr"] + flags,
            {
                "compute_rr_ht": self._recorder(calls, rr_ht, order, "compute"),
                "check_rr_site_features_ht": self._recorder(
                    site_checks, None, order, "site"
                ),
                "check_rr_training_ht": self._recorder(
                    training_checks, None, order, "training"
                ),
                "check_rr_input_record": self._recorder(
                    model_checks, None, order, "models"
                ),
            },
        )
        res = resources.compute_rr
        site_ht = res.rr_site_features_ht.ht.return_value
        training_ht = res.rr_training_ht.ht.return_value
        assert order == ["site", "training", "models", "compute"]
        assert site_checks == [
            (
                (
                    site_ht,
                    res.genomic_features_ht.ht.return_value,
                    res.dnm_ht.ht.return_value,
                ),
                {},
            )
        ]
        assert training_checks == [((training_ht, site_ht), {})]
        assert model_checks == [
            (
                (
                    res.rr_models_ht.ht.return_value,
                    training_ht,
                    "rr_training",
                    "--train-rr-models",
                ),
                {},
            )
        ]
        assert calls == [
            (
                (
                    res.genomic_features_ht.ht.return_value,
                    res.rr_models_ht.ht.return_value,
                    res.per_variant_apply_ht.ht.return_value,
                ),
                {"normalize": normalize},
            )
        ]
        models_ht = res.rr_models_ht.ht.return_value
        rr_ht.annotate_globals.assert_called_once_with(
            rr_models_globals=models_ht.index_globals.return_value,
            rr_models_row_count=models_ht.count.return_value,
        )
        rr_ht.annotate_globals.return_value.write.assert_called_once_with(
            res.regional_rr_ht.path, overwrite=False
        )

    @pytest.mark.parametrize("script", SCRIPTS)
    def test_reads_only_its_own_options(
        self, monkeypatch: pytest.MonkeyPatch, script: str
    ) -> None:
        """
        Test that every ``args.<name>`` a script reads is one of its own options.

        After the split, a step block left reading an option that went to another
        script would only fail, with an AttributeError, when that step ran.
        """
        parsers = []

        def parse_args(parser: argparse.ArgumentParser, *args: Any) -> None:
            parsers.append(parser)
            raise _StopRun

        monkeypatch.setattr(argparse.ArgumentParser, "parse_args", parse_args)
        _run_script(monkeypatch, script, [])
        options = set(vars(parsers[0].parse_known_args([])[0]))

        with open(_script_path(script)) as f:
            tree = ast.parse(f.read())
        read = {
            node.attr
            for node in ast.walk(tree)
            if isinstance(node, ast.Attribute)
            and isinstance(node.value, ast.Name)
            and node.value.id == "args"
        }
        assert len(read) > 5
        assert sorted(read - options) == []


def _help_text(node: ast.expr) -> str:
    """
    Return the text of a help argument, with each f-string field replaced by "x".

    :param node: AST node of the ``help`` argument.
    :return: Help text.
    """
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.JoinedStr):
        return "".join(
            v.value if isinstance(v, ast.Constant) else "x" for v in node.values
        )
    raise ValueError(f"Unexpected help argument: {ast.dump(node)}")


class TestArgumentHelp:
    """Test the help text of the pipeline's arguments."""

    def test_help_formats(self) -> None:
        """
        Test that every flag's help, in every script, formats the way argparse does.

        argparse fills in each help string with ``%``, so a lone ``%`` must be
        written ``%%``. Regression test: "AN% of 20" in the
        ``--pipeline-low-coverage-filter`` help read as a ``%o`` conversion, so
        ``--help`` raised a TypeError.
        """
        helps = []
        for script in SCRIPTS:
            path = os.path.join(os.path.dirname(pipeline.__file__), f"{script}.py")
            with open(path) as f:
                tree = ast.parse(f.read())
            helps += [
                _help_text(kw.value)
                for node in ast.walk(tree)
                if isinstance(node, ast.Call)
                and getattr(node.func, "attr", None) == "add_argument"
                for kw in node.keywords
                if kw.arg == "help"
            ]
        assert len(helps) > 40
        for text in helps:
            text % defaultdict(str)
