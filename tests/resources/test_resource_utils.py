"""Tests for the resource utility module."""

import os
from typing import Any, Callable, Dict, List, Optional, Set, Tuple, Union

import gnomad.resources.grch38.gnomad as gnomad_grch38
import gnomad.resources.grch38.reference_data as ref_grch38
import hail as hl
import pytest
from gnomad.resources.resource_utils import ExpressionResource, TableResource
from gnomad_qc.resource_utils import PipelineResourceCollection

import gnomad_constraint.pipeline as pipeline
import gnomad_constraint.resources.resource_utils as resource_utils
from gnomad_constraint.resources.constants import (
    GENCODE_VERSION_MAP,
    VEP_VERSION_MAP,
    VERSIONS,
)
from gnomad_constraint.resources.resource_utils import (
    check_param_scope,
    filter_for_test,
    get_adj_r_ht,
    get_aggregated_expected,
    get_aggregated_per_variant_expected,
    get_annotated_context_ht,
    get_constraint_data,
    get_constraint_group_ht,
    get_constraint_metrics_dataset,
    get_constraint_resources,
    get_constraint_root,
    get_coverage_ht,
    get_dnm_ht,
    get_dnm_sources,
    get_gencode_cds_ht,
    get_gencode_checkpoint_root,
    get_gene_quality_metrics_ht,
    get_genomic_features_ht,
    get_lof_threshold_tsv_path,
    get_logging_path,
    get_models,
    get_mutation_ht,
    get_per_variant_expected_dataset,
    get_pre_rank_constraint_metrics_dataset,
    get_preprocessed_ht,
    get_regional_rr_ht,
    get_release_constraint_ht,
    get_release_constraint_tsv_path,
    get_release_downsampling_tsv_path,
    get_release_mutation_ht,
    get_release_mutation_tsv_path,
    get_rr_feature_screen_ht,
    get_rr_gene_flags_ht,
    get_rr_models_ht,
    get_rr_penalty_tuning_ht,
    get_rr_site_features_ht,
    get_rr_training_ht,
    get_sites_resource,
    get_syn_adj_r_ht,
    get_training_dataset,
    get_training_tsv_path,
    get_vep_context_ht,
)

PROD_ROOT = "gs://gnomad/v4.1.1/constraint"
TEST_ROOT = "gs://gnomad-tmp/gnomad_v4.1.1_testing/constraint"


def _path(resource: Union[str, TableResource]) -> str:
    """Return the path of a resource or of a path string."""
    return resource if isinstance(resource, str) else resource.path


class TestGetConstraintRoot:
    """Test the get_constraint_root function."""

    @pytest.mark.parametrize(
        "kwargs, expected",
        [
            ({}, "gs://gnomad/v4.1.1/constraint"),
            ({"test": True}, "gs://gnomad-tmp/gnomad_v4.1.1_testing/constraint"),
            ({"post_fix": "ukb"}, "gs://gnomad/v4.1.1/constraint_ukb"),
            ({"sub_dir": "metrics"}, "gs://gnomad/v4.1.1/constraint/metrics"),
            (
                {"test": True, "post_fix": "x", "sub_dir": "release"},
                "gs://gnomad-tmp/gnomad_v4.1.1_testing/constraint_x/release",
            ),
        ],
    )
    def test_root(self, kwargs: dict, expected: str) -> None:
        """Test the root for each combination of test, post-fix, and sub_dir."""
        assert get_constraint_root(version="4.1.1", **kwargs) == expected

    def test_default_version(self) -> None:
        """
        Test that the default version is the unreleased 4.1.3.

        Regression test: the default was the released 4.1.1, so a run without
        ``--version`` or ``--test`` wrote to the paths of the published tables, and
        with ``--overwrite`` would replace them.
        """
        assert get_constraint_root() == "gs://gnomad/v4.1.3/constraint"


class TestGetConstraintData:
    """Test the get_constraint_data function."""

    @pytest.mark.parametrize(
        "extension, expected_type",
        [
            ("ht", TableResource),
            ("he", ExpressionResource),
            ("tsv", str),
            ("tsv.bgz", str),
            ("log", str),
        ],
    )
    def test_return_type(self, extension: str, expected_type: type) -> None:
        """Test that the return type depends on the extension."""
        assert isinstance(
            get_constraint_data("x", version="4.1.1", extension=extension),
            expected_type,
        )

    def test_invalid_extension(self) -> None:
        """Test that an unsupported extension raises an error."""
        with pytest.raises(ValueError, match="extension must be one of"):
            get_constraint_data("x", version="4.1.1", extension="csv")

    def test_invalid_version(self) -> None:
        """Test that an unsupported version raises an error."""
        with pytest.raises(ValueError):
            get_constraint_data("x", version="3.1")


class TestReleaseAndGeneQualityPaths:
    """Test the release and gene quality metrics path functions.

    Regression test: these paths used to ignore ``test`` and the post-fixes, so a
    ``--test --overwrite`` run wrote over the production outputs.
    """

    PATHS = [
        (get_release_mutation_ht, "release/gnomad.v4.1.1.mutation_rate{}.ht"),
        (get_release_mutation_tsv_path, "release/gnomad.v4.1.1.mutation_rate{}.tsv"),
        (
            get_release_constraint_ht,
            "release/gnomad.v4.1.1.constraint_metrics{}.ht",
        ),
        (
            get_release_constraint_tsv_path,
            "release/gnomad.v4.1.1.constraint_metrics{}.tsv.bgz",
        ),
        (
            get_release_downsampling_tsv_path,
            "release/gnomad.v4.1.1.constraint_metrics.downsampling{}.tsv.bgz",
        ),
        (
            get_lof_threshold_tsv_path,
            "release/gnomad.v4.1.1.loeuf_percentile_thresholds{}.tsv",
        ),
        (
            get_gene_quality_metrics_ht,
            "metrics/gnomad.v4.1.1.gene_quality_metrics{}.ht",
        ),
    ]

    @pytest.mark.parametrize("func, path", PATHS)
    def test_production_path(self, func: Callable, path: str) -> None:
        """Test the production path."""
        assert _path(func(version="4.1.1")) == (
            "gs://gnomad/v4.1.1/constraint/" + path.format("")
        )

    @pytest.mark.parametrize("func, path", PATHS)
    def test_test_path(self, func: Callable, path: str) -> None:
        """Test that test runs write under the test root."""
        assert _path(func(version="4.1.1", test=True)) == (
            "gs://gnomad-tmp/gnomad_v4.1.1_testing/constraint/" + path.format("")
        )

    @pytest.mark.parametrize("func, path", PATHS)
    def test_post_fixes(self, func: Callable, path: str) -> None:
        """Test that the directory and path post-fixes are applied."""
        out = func(version="4.1.1", directory_post_fix="ukb", path_post_fix="v2")
        assert _path(out) == "gs://gnomad/v4.1.1/constraint_ukb/" + path.format(".v2")


class TestCheckParamScope:
    """Test the check_param_scope function."""

    @pytest.mark.parametrize(
        "kwargs, message",
        [
            ({"data_type": "transcripts"}, "data_type must be one of"),
            ({"model_type": "linear"}, "model_type must be one of"),
            ({"extension": "csv"}, "extension must be one of"),
            ({"version": "3.1"}, "The requested version doesn't exist"),
            ({"version": "2.1.1"}, "The requested version doesn't exist"),
        ],
    )
    def test_invalid_argument(self, kwargs: Dict[str, str], message: str) -> None:
        """Test that each out-of-scope argument raises an error naming it."""
        with pytest.raises(ValueError, match=message):
            check_param_scope(**kwargs)

    def test_valid_arguments(self) -> None:
        """Test that valid arguments return None."""
        assert (
            check_param_scope(
                version="4.1.1",
                model_type="plateau",
                extension="ht",
                data_type="exomes",
            )
            is None
        )


class TestGetVepContextHt:
    """Test the get_vep_context_ht function."""

    @pytest.mark.parametrize("version", ["4.0", "4.1.1"])
    def test_version_mapping(self, version: str) -> None:
        """Test that v4 versions use the VEP 105 context."""
        expected = ref_grch38.vep_context.versions["105"]
        assert get_vep_context_ht(version).path == expected.path

    @pytest.mark.parametrize("version", ["2.1.1", "3.1"])
    def test_invalid_version(self, version: str) -> None:
        """Test that a version outside v4 raises an error."""
        with pytest.raises(ValueError, match="The requested version doesn't exist"):
            get_vep_context_ht(version)


class TestGencodeVersion:
    """Test the GENCODE version used for each pipeline version."""

    @pytest.mark.parametrize("version", VERSIONS)
    def test_vep_version_has_gencode_resource(self, version: str) -> None:
        """
        Test that each version's VEP version maps to a GENCODE resource.

        ``get_gencode_ht`` takes the GENCODE version from the context Table's VEP
        version, not from gnomad_methods' default GENCODE version, which can change
        independently of the VEP annotations.
        """
        vep_version = VEP_VERSION_MAP[version]
        assert (
            get_vep_context_ht(version).path
            == ref_grch38.vep_context.versions[vep_version].path
        )
        assert GENCODE_VERSION_MAP[vep_version] in ref_grch38.gencode.versions


class TestGetGencodeCdsHt:
    """Test the get_gencode_cds_ht function."""

    @staticmethod
    def _gencode_ht(transcript: str) -> hl.Table:
        """Return a GENCODE Table with one single-base CDS for ``transcript``."""
        locus = hl.Locus("chr1", 100, "GRCh38")
        return hl.Table.parallelize(
            [
                dict(
                    interval=hl.Interval(locus, locus, includes_end=True),
                    feature="CDS",
                    transcript_id=transcript,
                    transcript_id_version=f"{transcript}.1",
                )
            ],
            hl.tstruct(
                interval=hl.tinterval(hl.tlocus("GRCh38")),
                feature=hl.tstr,
                transcript_id=hl.tstr,
                transcript_id_version=hl.tstr,
            ),
            key="interval",
        )

    def _record_checkpoints(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> List[Tuple[str, Dict[str, Any]]]:
        """
        Replace the GENCODE import and ``Table.checkpoint`` with stand-ins.

        :param monkeypatch: pytest monkeypatch fixture.
        :return: List that each checkpoint call adds its path and keyword arguments
            to.
        """
        calls = []

        def _checkpoint(ht: hl.Table, path: str, **checkpoint_kwargs: Any) -> hl.Table:
            calls.append((path, checkpoint_kwargs))
            return ht

        monkeypatch.setattr(hl.Table, "checkpoint", _checkpoint)
        monkeypatch.setattr(
            resource_utils, "import_gencode", lambda **kwargs: self._gencode_ht("T1")
        )
        return calls

    def test_overwrite_rebuilds_the_cache(
        self, tmp_path: Any, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """
        Test that the cached CDS Table is reused, unless overwrite is set.

        Regression test: the cache was always read if it existed, and the pipeline's
        ``--overwrite`` didn't reach it, so a change to the code that builds it was
        ignored without a warning.
        """
        gencode = {"ht": self._gencode_ht("T1")}
        monkeypatch.setattr(
            resource_utils, "get_constraint_root", lambda **kwargs: str(tmp_path)
        )
        monkeypatch.setattr(
            resource_utils, "get_gencode_ht", lambda *args, **kwargs: gencode["ht"]
        )

        def _transcripts(**kwargs: Any) -> List[str]:
            # ``test=True`` so that a write that got past the stand-ins above
            # would go to the testing bucket, not to the production root.
            ht = get_gencode_cds_ht("4.1.3", test=True, **kwargs).ht()
            return ht.aggregate(hl.agg.explode(hl.agg.collect, ht.transcript_id))

        assert _transcripts() == ["T1"]
        gencode["ht"] = self._gencode_ht("T2")
        assert _transcripts() == ["T1"]
        assert _transcripts(overwrite=True) == ["T2"]

    @pytest.mark.parametrize(
        "kwargs,root",
        [
            ({}, "gs://gnomad/v4.1.3/constraint/gencode"),
            (
                {"test": True},
                "gs://gnomad-tmp/gnomad_v4.1.3_testing/constraint/gencode",
            ),
            ({"directory_post_fix": "x"}, "gs://gnomad/v4.1.3/constraint_x/gencode"),
            (
                {"test": True, "directory_post_fix": "x"},
                "gs://gnomad-tmp/gnomad_v4.1.3_testing/constraint_x/gencode",
            ),
        ],
    )
    def test_checkpoints_follow_the_run(
        self, kwargs: Dict[str, Any], root: str, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """
        Test that both GENCODE checkpoints are kept under the run's own root.

        Regression test: both were at fixed paths in the scratch bucket, whatever
        ``--test`` and ``--directory-post-fix`` said. A test run then wrote the
        checkpoints that a production run read, and a production run used whatever
        Table was in the scratch bucket.
        """
        calls = self._record_checkpoints(monkeypatch)

        assert get_gencode_checkpoint_root("4.1.3", **kwargs) == root
        cds_path = get_gencode_cds_ht("4.1.3", **kwargs).path
        gencode_version = GENCODE_VERSION_MAP[VEP_VERSION_MAP["4.1.3"]]
        paths = [path for path, _ in calls]
        assert paths == [
            f"{root}/gencode_{gencode_version}_with_versions.ht",
            f"{root}/gencode_cds_positions.no_y_par.ht",
        ]
        assert cds_path == paths[1]

    @pytest.mark.parametrize("overwrite", [False, True])
    def test_overwrite_reaches_both_checkpoints(
        self, overwrite: bool, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """
        Test that ``overwrite`` decides whether each GENCODE checkpoint is rebuilt.

        Guards against ``overwrite`` no longer being passed on to ``get_gencode_ht``:
        ``--overwrite`` would then rebuild the CDS Table from a stale GENCODE
        checkpoint. ``test_overwrite_rebuilds_the_cache`` replaces ``get_gencode_ht``,
        so it passed with ``False`` passed on in place of ``overwrite``.
        """
        calls = self._record_checkpoints(monkeypatch)

        # ``test=True`` for the same reason as in
        # ``test_overwrite_rebuilds_the_cache``.
        get_gencode_cds_ht("4.1.3", overwrite=overwrite, test=True)
        assert [checkpoint_kwargs for _, checkpoint_kwargs in calls] == [
            {"overwrite": overwrite, "_read_if_exists": not overwrite}
        ] * 2


class TestGetSitesResource:
    """Test the get_sites_resource function."""

    @pytest.mark.parametrize(
        "data_type, version, expected",
        [
            ("exomes", "4.0", gnomad_grch38.public_release("exomes").versions["4.0"]),
            ("exomes", "4.1", gnomad_grch38.public_release("exomes").versions["4.1"]),
            (
                "exomes",
                "4.1.1",
                gnomad_grch38.public_release("exomes").versions["4.1"],
            ),
            (
                "exomes",
                "4.1.2",
                gnomad_grch38.public_release("exomes").versions["4.1"],
            ),
            (
                "exomes",
                "4.1.3",
                gnomad_grch38.public_release("exomes").versions["4.1"],
            ),
            (
                "genomes",
                "4.1.3",
                gnomad_grch38.public_release("genomes").versions["3.1.2"],
            ),
            (
                "genomes",
                "4.1.1",
                gnomad_grch38.public_release("genomes").versions["3.1.2"],
            ),
            (
                "genomes",
                "4.0",
                gnomad_grch38.public_release("genomes").versions["3.1.2"],
            ),
        ],
    )
    def test_version_mapping(
        self, data_type: str, version: str, expected: TableResource
    ) -> None:
        """Test the sites release used for each pipeline version.

        v4.1.1, v4.1.2, and the default 4.1.3 use the v4.1 exomes, and every v4
        version uses the v3.1.2 genomes because the v4 genomes have no downsamplings.
        """
        assert get_sites_resource(data_type, version).path == expected.path

    def test_invalid_data_type(self) -> None:
        """Test that an unknown data type raises an error."""
        with pytest.raises(ValueError, match="data_type must be one of"):
            get_sites_resource("transcripts", "4.1.1")


class TestGetCoverageHt:
    """Test the get_coverage_ht function."""

    @pytest.mark.parametrize(
        "data_type, version, expected",
        [
            ("exomes", "4.1.1", gnomad_grch38.coverage("exomes")),
            ("genomes", "4.1.1", gnomad_grch38.coverage("genomes")),
            ("exomes", "4.1.3", gnomad_grch38.coverage("exomes")),
            ("genomes", "4.1.3", gnomad_grch38.coverage("genomes")),
        ],
    )
    def test_build_mapping(self, data_type: str, version: str, expected: Any) -> None:
        """Test that the coverage resource is gnomAD's GRCh38 coverage."""
        resource = get_coverage_ht(data_type, version)
        assert resource.path == expected.path
        assert list(resource.versions) == list(expected.versions)


class TestGetModels:
    """Test the get_models function."""

    @pytest.mark.parametrize("model_type", ["plateau", "coverage"])
    def test_path(self, model_type: str) -> None:
        """Test that models are ExpressionResources under the models directory."""
        resource = get_models(model_type, version="4.1.1", path_post_fix="v2")
        assert isinstance(resource, ExpressionResource)
        assert resource.path == (f"{PROD_ROOT}/models/gnomad.v4.1.1.{model_type}.v2.he")

    def test_invalid_model_type(self) -> None:
        """Test that an unknown model type raises an error."""
        with pytest.raises(ValueError, match="model_type must be one of"):
            get_models("linear", version="4.1.1")


class TestPipelineStepPaths:
    """Test the path helpers for the intermediate pipeline outputs."""

    VEP_FUNCS = [
        (get_per_variant_expected_dataset, "apply_models", "per_variant_expected"),
        (
            get_aggregated_per_variant_expected,
            "apply_models",
            "per_variant_expected.aggregated",
        ),
        (get_aggregated_expected, "apply_models", "aggregated_expected"),
        (get_constraint_group_ht, "apply_models", "constraint_group"),
        (get_constraint_metrics_dataset, "metrics", "constraint_metrics"),
        (
            get_pre_rank_constraint_metrics_dataset,
            "metrics",
            "constraint_metrics_pre_rank",
        ),
    ]

    @pytest.mark.parametrize(
        "func, path",
        [
            (
                get_annotated_context_ht,
                "preprocessed_data/gnomad.v4.1.1.annotated_context.ht",
            ),
            (
                get_preprocessed_ht,
                "preprocessed_data/gnomad.v4.1.1.context.preprocessed.ht",
            ),
            (get_mutation_ht, "mutation_rate/gnomad.v4.1.1.mutation_rate.ht"),
            (
                get_training_dataset,
                "training_data/gnomad.v4.1.1.constraint_training.ht",
            ),
            (
                get_training_tsv_path,
                "training_data/gnomad.v4.1.1.constraint_training.tsv.bgz",
            ),
            (get_dnm_ht, "imported_data/gnomad.v4.1.1.dnm.ht"),
            (
                get_genomic_features_ht,
                "imported_data/gnomad.v4.1.1.genomic_features13_1kb.ht",
            ),
            (get_regional_rr_ht, "regional_rate/gnomad.v4.1.1.syn_dnm_rr_1kb.ht"),
            (
                get_rr_site_features_ht,
                "regional_rate/gnomad.v4.1.1.rr_site_features.ht",
            ),
            (
                get_rr_feature_screen_ht,
                "regional_rate/gnomad.v4.1.1.rr_feature_screen.ht",
            ),
            (get_rr_training_ht, "regional_rate/gnomad.v4.1.1.rr_training.ht"),
            (
                get_rr_penalty_tuning_ht,
                "regional_rate/gnomad.v4.1.1.rr_penalty_tuning.ht",
            ),
            (get_rr_models_ht, "regional_rate/gnomad.v4.1.1.rr_models.ht"),
        ],
    )
    def test_path(self, func: Callable, path: str) -> None:
        """Test the production and test paths of each output."""
        assert _path(func(version="4.1.1")) == f"{PROD_ROOT}/{path}"
        assert _path(func(version="4.1.1", test=True)) == f"{TEST_ROOT}/{path}"

    @pytest.mark.parametrize("func, sub_dir, name", VEP_FUNCS)
    def test_transcript_consequences_subdir(
        self, func: Callable, sub_dir: str, name: str
    ) -> None:
        """Test that the outputs are under ``transcript_consequences`` and post-fixes apply.

        The subdirectory is left from when the VEP annotation was an option, and is
        kept so the paths of existing outputs don't change.
        """
        out = func(version="4.1.1", directory_post_fix="ukb", path_post_fix="v2")
        assert out.path == (
            f"gs://gnomad/v4.1.1/constraint_ukb/{sub_dir}/transcript_consequences/"
            f"gnomad.v4.1.1.{name}.v2.ht"
        )

    @pytest.mark.parametrize("func, sub_dir, name", VEP_FUNCS)
    def test_vep_annotation_is_not_an_option(
        self, func: Callable, sub_dir: str, name: str
    ) -> None:
        """Test that a VEP annotation can no longer be chosen.

        ``worst_csq_by_gene`` never ran end to end on v4: the metrics, ranking, and
        release steps need transcripts. See issue #62.
        """
        with pytest.raises(TypeError):
            func(custom_vep_annotation="worst_csq_by_gene", version="4.1.1")


class TestGetLoggingPath:
    """Test the get_logging_path function."""

    def test_always_under_test_root(self) -> None:
        """Test that log files always go under the test root."""
        assert get_logging_path("constraint", version="4.1.1") == (
            f"{TEST_ROOT}/logging/gnomad.v4.1.1.constraint.log"
        )

    def test_post_fixes(self) -> None:
        """Test that the post-fixes keep the logs of separate runs apart."""
        path = get_logging_path(
            "constraint", version="4.1.1", directory_post_fix="x", path_post_fix="v2"
        )
        assert path == (
            "gs://gnomad-tmp/gnomad_v4.1.1_testing/constraint_x/logging/"
            "gnomad.v4.1.1.constraint.v2.log"
        )


class TestFilterForTest:
    """Test the filter_for_test function."""

    @staticmethod
    def _ht(loci: List[str], build: str) -> hl.Table:
        """Return a Table keyed by locus with one row per locus string."""
        return hl.Table.parallelize(
            [{"locus": hl.parse_locus(l, reference_genome=build)} for l in loci],
            hl.tstruct(locus=hl.tlocus(build)),
            key="locus",
        )

    def test_default_keeps_chr20_x_y(self) -> None:
        """Test that the default test subset is chr20, chrX, and chrY."""
        keep = ["chr20:100", "chrX:100", "chrY:2800000"]
        drop = ["chr1:100", "chr19:100", "chr21:100"]
        ht = filter_for_test(self._ht(keep + drop, "GRCh38"))
        assert sorted(str(r.locus) for r in ht.collect()) == sorted(keep)

    def test_gene_list(self) -> None:
        """Test that the gene list keeps only loci inside the test genes.

        The gene intervals are half-open, so the listed end position is excluded.
        """
        keep = ["chr1:55039447", "chr20:50931436", "chrX:13740000", "chrY:2950000"]
        drop = ["chr1:55039446", "chr20:50931437", "chr20:100", "chrX:100"]
        ht = filter_for_test(self._ht(keep + drop, "GRCh38"), use_gene_list=True)
        assert sorted(str(r.locus) for r in ht.collect()) == sorted(keep)

    def test_keeps_non_locus_fields(self) -> None:
        """Test that filtering keeps the Table's other fields and key."""
        ht = self._ht(["chr20:100", "chr1:100"], "GRCh38")
        ht = filter_for_test(ht.annotate(value=hl.int32(1)))
        assert list(ht.key) == ["locus"]
        assert [r.value for r in ht.collect()] == [1]


class TestGetConstraintResources:
    """Test the pipeline steps built by the get_constraint_resources function."""

    @staticmethod
    def _get_resources(
        skip_pre_rank_metrics: bool = False, **kwargs: Any
    ) -> PipelineResourceCollection:
        """Return the constraint pipeline resources for a test run of v4.1.1."""
        return get_constraint_resources(
            version="4.1.1",
            overwrite=False,
            test=True,
            skip_pre_rank_metrics=skip_pre_rank_metrics,
            **kwargs,
        )

    @pytest.fixture
    def resources(self) -> PipelineResourceCollection:
        """Return the constraint pipeline resources for a test run of v4.1.1."""
        return self._get_resources()

    def test_export_steps_check_only_their_own_outputs(
        self, resources: PipelineResourceCollection
    ) -> None:
        """
        Test that each release export flag checks only the files it writes.

        Regression test: both export flags used to share one step, so once either
        had run, the other refused to run without ``--overwrite`` because the first
        one's files already existed.
        """
        assert resources.export_release_tsv.output_resources == {
            "constraint_metrics.py --export-release-tsv": [
                get_release_constraint_tsv_path(version="4.1.1", test=True),
                get_lof_threshold_tsv_path(version="4.1.1", test=True),
            ]
        }
        assert resources.export_release_downsampling_tsv.output_resources == {
            "constraint_metrics.py --export-release-downsampling-tsv": [
                get_release_downsampling_tsv_path(version="4.1.1", test=True)
            ]
        }

    @pytest.mark.parametrize("skip_pre_rank_metrics", [False, True])
    @pytest.mark.parametrize(
        "rr_kwargs",
        [
            {},
            {"apply_regional_rr": True},
            {"apply_regional_rr": True, "gnocchi_rr": True},
        ],
    )
    def test_steps_are_named_by_script_and_flag(
        self, skip_pre_rank_metrics: bool, rr_kwargs: Dict[str, bool]
    ) -> None:
        """
        Test that every step is named by a script and flags that script takes.

        gnomad_qc's errors tell the user to add a missing input's step to the command
        line, or to rerun an existing output's step with ``--overwrite``, so each name
        has to be a command that works. Regression tests: the preprocessing step was
        named "preprocess data for downstream steps"; with ``--skip-pre-rank-metrics``
        the pre-rank Table was keyed by "pre-rank constraint metrics"; and after the
        pipeline was split into four scripts, the names had only the flag, so
        ``expected_models.py --calculate-mutation-rate`` without a preprocessed Table
        said to add ``--preprocess-data``, which ``expected_models.py`` doesn't take.
        With ``--gnocchi-rr``, the steps that write its own rr Tables were named as in
        the default run, so a missing Gnocchi rr Table said to run the command that
        writes the default one.
        The gnomAD inputs, the published files the rr imports read, and the
        constraint metrics Table the rr site features take gene flags from aren't
        created by the pipeline, so they are exempt.
        """
        resources = self._get_resources(skip_pre_rank_metrics, **rr_kwargs)
        names = {
            name
            for step in resources.pipeline_steps.values()
            for step_resources in (step.input_resources, step.output_resources)
            for name in step_resources
        } - {
            "gnomAD resources",
            "published DNMs",
            "published genomic features",
            "constraint metrics with gene flags",
        }
        assert "prepare_data.py --preprocess-data" in names
        for name in names:
            script, *flags = name.split(" ")
            path = os.path.join(os.path.dirname(pipeline.__file__), script)
            assert os.path.isfile(path), name
            with open(path) as f:
                source = f.read()
            assert flags and all(f'"{flag}"' in source for flag in flags), name
        if skip_pre_rank_metrics:
            assert list(resources.compute_constraint_metrics.input_resources) == [
                "constraint_metrics.py --compute-constraint-metrics"
            ]
        gnocchi_steps = {
            "expected_models.py --create-rr-training-set --gnocchi-rr",
            "expected_models.py --tune-rr-penalty --gnocchi-rr",
            "expected_models.py --train-rr-models --gnocchi-rr",
            "expected_counts.py --compute-rr --gnocchi-rr",
        }
        if rr_kwargs.get("gnocchi_rr"):
            assert gnocchi_steps <= names
            assert {
                "expected_models.py --train-rr-models --gnocchi-rr",
                "expected_counts.py --compute-rr --gnocchi-rr",
            } <= set(resources.aggregate_per_variant_expected.input_resources)
        else:
            assert gnocchi_steps.isdisjoint(names)

    def test_test_run_writes_only_under_the_test_root(
        self, resources: PipelineResourceCollection
    ) -> None:
        """
        Test that every step's outputs in a test run are under the test root.

        Regression test for 3a5c64b: the release and gene quality outputs ignored
        ``test``, so a ``--test --overwrite`` run wrote over the production files.
        Checking the resources built by ``get_constraint_resources`` also catches
        it no longer passing ``test`` to one of the path functions.
        """
        paths = [
            _path(resource)
            for step in resources.pipeline_steps.values()
            for outputs in step.output_resources.values()
            for resource in outputs
        ]
        assert paths
        assert [p for p in paths if not p.startswith(f"{TEST_ROOT}/")] == []

    def test_production_run_writes_under_the_version_root(self) -> None:
        """Test that every step's outputs in a production run are under its version."""
        resources = get_constraint_resources(
            version="4.1.3", overwrite=False, test=False
        )
        paths = [
            _path(resource)
            for step in resources.pipeline_steps.values()
            for outputs in step.output_resources.values()
            for resource in outputs
        ]
        assert paths
        assert [
            p for p in paths if not p.startswith("gs://gnomad/v4.1.3/constraint/")
        ] == []

    @pytest.mark.parametrize("use_aggregated_expected", [False, True])
    def test_constraint_group_input(self, use_aggregated_expected: bool) -> None:
        """
        Test that --aggregate-by-constraint-groups declares the input it reads.

        Regression test: with ``--use-aggregated-expected``, the step read the
        ``--apply-models-aggregated`` output without declaring it, so its resources
        weren't checked.
        """
        resources = get_constraint_resources(
            version="4.1.1",
            overwrite=False,
            test=True,
            use_aggregated_expected=use_aggregated_expected,
        )
        if use_aggregated_expected:
            step = "expected_counts.py --apply-models-aggregated"
            path = get_aggregated_expected(version="4.1.1", test=True).path
        else:
            step = "constraint_metrics.py --aggregate-per-variant-expected"
            path = get_aggregated_per_variant_expected(version="4.1.1", test=True).path
        inputs = resources.aggregate_by_constraint_groups.input_resources
        assert list(inputs) == [step]
        assert [_path(r) for r in inputs[step]] == [path]

    def test_aggregate_per_variant_expected_input(
        self, resources: PipelineResourceCollection
    ) -> None:
        """
        Test that --aggregate-per-variant-expected requires only the Table it reads.

        Regression test: it also listed the mutation rate and model outputs as
        inputs, so after a ``--skip-coverage-model`` run it asked for a coverage
        model it never reads unless ``constraint_metrics.py`` also took the flag.
        """
        step = "expected_counts.py --apply-models-per-variant"
        inputs = resources.aggregate_per_variant_expected.input_resources
        assert list(inputs) == [step]
        assert [_path(r) for r in inputs[step]] == [
            get_per_variant_expected_dataset(version="4.1.1", test=True).path
        ]

    @pytest.mark.parametrize("apply_regional_rr", [False, True])
    def test_apply_regional_rr_input(self, apply_regional_rr: bool) -> None:
        """Test that the rr Table and models are inputs only with --apply-regional-rr."""
        step = get_constraint_resources(
            version="4.1.1",
            overwrite=False,
            test=True,
            apply_regional_rr=apply_regional_rr,
        ).aggregate_per_variant_expected
        for key in [
            "expected_counts.py --compute-rr",
            "expected_models.py --train-rr-models",
        ]:
            assert (key in step.input_resources) == apply_regional_rr, key

    @pytest.mark.parametrize("test", [False, True])
    @pytest.mark.parametrize("directory_post_fix", [None, "d"])
    @pytest.mark.parametrize("path_post_fix", [None, "p"])
    @pytest.mark.parametrize("gnocchi_rr", [False, True])
    def test_regional_rr_input_path(
        self,
        test: bool,
        directory_post_fix: str,
        path_post_fix: str,
        gnocchi_rr: bool,
    ) -> None:
        """
        Test that --apply-regional-rr reads the rr Table and models of the run.

        ``expected_counts.py --compute-rr`` writes the rr Table with the same
        version, test flag, and post-fixes as the per-variant Table it normalizes rr
        on, so both scripts must use the same ones. The aggregate step also reads the
        models ``--train-rr-models`` writes, to check rr was computed from them, with
        ``--gnocchi-rr``'s post-fix too.
        """
        kwargs = {
            "test": test,
            "directory_post_fix": directory_post_fix,
            "path_post_fix": path_post_fix,
        }
        resources = get_constraint_resources(
            version="4.1.1",
            overwrite=False,
            apply_regional_rr=True,
            gnocchi_rr=gnocchi_rr,
            **kwargs,
        )
        step = resources.aggregate_per_variant_expected
        assert step.regional_rr_ht.path == resources.compute_rr.regional_rr_ht.path
        assert step.rr_models_ht.path == resources.train_rr_models.rr_models_ht.path
        if not gnocchi_rr:
            assert (
                step.regional_rr_ht.path == get_regional_rr_ht(
                    version="4.1.1", **kwargs
                ).path
            )

    RR_STEPS = [
        "aggregate_per_variant_expected",
        "aggregate_by_constraint_groups",
        "compute_constraint_metrics",
    ]
    """Steps whose outputs get the ``rr`` path post-fix with --apply-regional-rr."""
    RELEASE_STEPS = [
        "prepare_release",
        "export_release_tsv",
        "export_release_downsampling_tsv",
    ]
    """Steps that read an rr run's metrics but keep their standard output names."""

    @pytest.mark.parametrize("path_post_fix", [None, "p"])
    @pytest.mark.parametrize("skip_pre_rank_metrics", [False, True])
    def test_regional_rr_outputs_have_their_own_paths(
        self, path_post_fix: str, skip_pre_rank_metrics: bool
    ) -> None:
        """
        Test which outputs get the rr post-fix with --apply-regional-rr.

        Regression test: the outputs from the aggregate step on kept the paths of the
        Tables without rr, so keeping both meant rerunning the per-variant expected
        Table, which rr doesn't change, under a new post-fix. Now the outputs from the
        aggregate step through the metrics are new, the release Table and TSVs keep
        their standard names, as does every other output and the per-variant
        expected Table the aggregate step reads, and the later steps read the rr
        Tables, including the pre-rank metrics --skip-pre-rank-metrics wires in.
        """
        kwargs = {
            "version": "4.1.1",
            "overwrite": False,
            "test": True,
            "path_post_fix": path_post_fix,
            "skip_pre_rank_metrics": skip_pre_rank_metrics,
        }
        without_rr = get_constraint_resources(**kwargs).pipeline_steps
        with_rr = get_constraint_resources(**kwargs, apply_regional_rr=True)
        with_rr = with_rr.pipeline_steps

        def paths(step: Any, resources: str) -> List[str]:
            return [_path(r) for rs in getattr(step, resources).values() for r in rs]

        assert set(without_rr) == set(with_rr)
        for name in without_rr:
            outputs = paths(with_rr[name], "output_resources")
            if name in self.RR_STEPS:
                assert outputs, name
                assert all(".rr." in p for p in outputs), name
                assert set(outputs).isdisjoint(
                    paths(without_rr[name], "output_resources")
                ), name
            else:
                assert outputs == paths(without_rr[name], "output_resources"), name
        # Every Table a later step of an rr run reads from a constraint_metrics.py step
        # before the release has the rr post-fix, including the pre-rank metrics that
        # --skip-pre-rank-metrics wires in by hand; other inputs, such as the release
        # Table the TSV exports read, are shared.
        for name in self.RR_STEPS[1:] + self.RELEASE_STEPS:
            inputs = with_rr[name].input_resources
            assert set(inputs) == set(without_rr[name].input_resources), name
            for source, resources in inputs.items():
                rr_paths = [_path(r) for r in resources]
                plain = [_path(r) for r in without_rr[name].input_resources[source]]
                if source.startswith("constraint_metrics.py") and (
                    "--prepare-release" not in source
                ):
                    assert all(".rr." in p for p in rr_paths), (name, source)
                    assert set(rr_paths).isdisjoint(plain), (name, source)
                else:
                    assert rr_paths == plain, (name, source)
        step = "expected_counts.py --apply-models-per-variant"
        assert [
            _path(r)
            for r in with_rr["aggregate_per_variant_expected"].input_resources[step]
        ] == [
            _path(r)
            for r in without_rr["aggregate_per_variant_expected"].input_resources[step]
        ]

    @pytest.mark.parametrize("path_post_fix", [None, "p"])
    def test_rr_post_fix_outputs(self, path_post_fix: Optional[str]) -> None:
        """
        Test that an rr run's own post-fix (--gnocchi-rr) gives it its own outputs.

        With ``--apply-regional-rr``, the outputs from the aggregate step on get
        ``rr_gnocchi`` in place of ``rr``, so they sit beside the default rr
        run's. Unlike the default rr run, its release Table and TSVs get it too, so
        it never replaces the release.
        """
        kwargs = {
            "version": "4.1.1",
            "overwrite": False,
            "test": True,
            "path_post_fix": path_post_fix,
            "apply_regional_rr": True,
        }
        default = get_constraint_resources(**kwargs).pipeline_steps
        gnocchi = get_constraint_resources(**kwargs, gnocchi_rr=True)
        gnocchi = gnocchi.pipeline_steps

        def paths(step: Any) -> List[str]:
            return [_path(r) for rs in step.output_resources.values() for r in rs]

        for name in self.RR_STEPS:
            assert paths(gnocchi[name]) == [
                p.replace(".rr.", ".rr_gnocchi.") for p in paths(default[name])
            ], name
        for name in self.RELEASE_STEPS:
            assert all(".rr_gnocchi." in p for p in paths(gnocchi[name])), name
            assert set(paths(gnocchi[name])).isdisjoint(paths(default[name])), name

    @pytest.mark.parametrize(
        "kwargs, tag",
        [
            ({}, ""),
            ({"path_post_fix": "p"}, ".p"),
            ({"apply_regional_rr": True}, ""),
            ({"apply_regional_rr": True, "path_post_fix": "p"}, ".p"),
            ({"apply_regional_rr": True, "gnocchi_rr": True}, ".rr_gnocchi"),
            (
                {
                    "apply_regional_rr": True,
                    "gnocchi_rr": True,
                    "path_post_fix": "p",
                },
                ".p.rr_gnocchi",
            ),
        ],
    )
    def test_release_paths(self, kwargs: Dict[str, Any], tag: str) -> None:
        """
        Test the release Table and TSV paths of each kind of run.

        Guards against a ``--path-post-fix`` run losing its post-fix on the release
        files, with or without ``--gnocchi-rr``, and so writing over another run's
        release. The tests above compare one run's paths with another's, so they
        still passed with either slip.
        """
        steps = get_constraint_resources(
            version="4.1.1", overwrite=False, test=True, **kwargs
        ).pipeline_steps
        prefix = f"{TEST_ROOT}/release/gnomad.v4.1.1"
        assert sorted(
            _path(r)
            for name in self.RELEASE_STEPS
            for rs in steps[name].output_resources.values()
            for r in rs
        ) == sorted(
            [
                f"{prefix}.constraint_metrics{tag}.ht",
                f"{prefix}.constraint_metrics{tag}.tsv.bgz",
                f"{prefix}.loeuf_percentile_thresholds{tag}.tsv",
                f"{prefix}.constraint_metrics.downsampling{tag}.tsv.bgz",
            ]
        )

    def test_regional_rr_with_aggregated_expected(self) -> None:
        """Test that rr can't be used with the --apply-models-aggregated output."""
        with pytest.raises(ValueError, match="no rr"):
            get_constraint_resources(
                version="4.1.1",
                overwrite=False,
                test=True,
                use_aggregated_expected=True,
                apply_regional_rr=True,
            )

    @pytest.mark.parametrize(
        "path_post_fix",
        ["rr", "p.rr", "rr_gnocchi", "p.rr_gnocchi", "gnocchi", "p.gnocchi"],
    )
    def test_reserved_path_post_fix(self, path_post_fix: str) -> None:
        """
        Test that a path post-fix can't end in a tag the rr runs add themselves.

        With one, a run would share Tables with another kind of run: ``rr`` without
        ``--apply-regional-rr`` names the Tables of an rr run with no path post-fix.
        """
        with pytest.raises(ValueError, match="can't end in"):
            get_constraint_resources(
                version="4.1.1",
                overwrite=False,
                test=True,
                path_post_fix=path_post_fix,
            )

    @pytest.mark.parametrize(
        "path_post_fix",
        ["aggregated", "aggregated.p", "downsampling", "downsampling.p"],
    )
    def test_path_post_fix_matching_output_name(self, path_post_fix: str) -> None:
        """
        Test that a path post-fix can't start with a part of an output's name.

        With ``aggregated``, the per-variant expected Table would get the path of the
        aggregated per-variant expected Table of a run with no path post-fix, and
        with ``downsampling`` the release TSV would get that of the downsampling TSV.
        """
        with pytest.raises(ValueError, match="can't start with"):
            get_constraint_resources(
                version="4.1.1",
                overwrite=False,
                test=True,
                path_post_fix=path_post_fix,
            )

    @staticmethod
    def _output_paths(**kwargs: Any) -> Set[str]:
        """
        Return the path of every output of a test run of v4.1.1.

        :param kwargs: Arguments for ``get_constraint_resources``.
        :return: Paths of the outputs of every step.
        """
        resources = get_constraint_resources(
            version="4.1.1", overwrite=False, test=True, **kwargs
        )
        return {
            _path(resource)
            for step in resources.pipeline_steps.values()
            for outputs in step.output_resources.values()
            for resource in outputs
        }

    @pytest.mark.parametrize(
        "path_post_fix",
        [
            "p",
            "p.aggregated",
            "p.downsampling",
            "rr.p",
            "x.rr.y",
            "my_rr",
            "gnocchi_v2",
            "aggregated_v2",
            "downsampling_v2",
        ],
    )
    def test_other_path_post_fixes_are_accepted(self, path_post_fix: str) -> None:
        """
        Test that the reserved-value checks refuse nothing else.

        Only a reserved tag as the last dot-separated part, or a reserved name as the
        first, gives a run the paths of another: the same words elsewhere, or as part
        of a longer word, don't. Guards against comparing the start or the end of the
        post-fix instead of a whole part, which would refuse ``my_rr`` and
        ``aggregated_v2``. An accepted post-fix shares only the outputs that take no
        path post-fix with a run that has none, whatever rr that run applies.
        """
        outputs = self._output_paths(path_post_fix=path_post_fix)
        take_no_path_post_fix = self._output_paths(
            path_post_fix="a"
        ) & self._output_paths(path_post_fix="b")
        for rr_kwargs in [
            {},
            {"apply_regional_rr": True},
            {"gnocchi_rr": True},
            {"apply_regional_rr": True, "gnocchi_rr": True},
        ]:
            assert outputs & self._output_paths(**rr_kwargs) <= take_no_path_post_fix

    def test_inputs_read_by_steps_are_declared(
        self, resources: PipelineResourceCollection
    ) -> None:
        """
        Test that the Tables steps read are declared inputs, so they're checked.

        Regression test: ``--prepare-context-ht`` read the adj_r and syn_adj_r Tables,
        and ``--compute-gene-quality-metrics`` the segdup and LCR intervals, without
        declaring them, so a missing one failed on read instead of in the resource
        check.
        """

        def _input_paths(step: Any) -> set:
            return {_path(r) for rs in step.input_resources.values() for r in rs}

        assert {get_adj_r_ht().path, get_syn_adj_r_ht().path} <= _input_paths(
            resources.prepare_context
        )
        assert {
            ref_grch38.seg_dup_intervals.path,
            ref_grch38.lcr_intervals.path,
        } <= _input_paths(resources.compute_gene_quality_metrics)


class TestGetConstraintResourcesImportSteps:
    """Test the rr import steps built by the get_constraint_resources function."""

    @pytest.mark.parametrize("test", [False, True])
    def test_outputs(self, test: bool) -> None:
        """
        Test that each step writes its Table, under the test root in a test run.

        The import outputs take neither post-fix.
        """
        resources = get_constraint_resources(
            "4.1.1",
            overwrite=False,
            test=test,
            directory_post_fix="d",
            path_post_fix="p",
        )
        assert (
            resources.import_dnms.dnm_ht.path == get_dnm_ht(
                version="4.1.1", test=test
            ).path
        )
        assert resources.import_genomic_features.genomic_features_ht.path == (
            get_genomic_features_ht(version="4.1.1", test=test).path
        )

    def test_inputs(self) -> None:
        """
        Test that the inputs the import steps read are the published files.

        Every DNM cohort is an input of the step, under its name, so the step checks
        they all exist and reads each by name. The gnomAD de novos are the
        gnomad_methods resource, so they are read from it rather than from a path.
        """
        resources = get_constraint_resources("4.1.1", overwrite=False, test=True)
        dnm_dir = "gs://regional_missense_constraint/resources/GRCh38/reference_data"
        assert resources.import_dnms.satterstrom_2026_asd == (
            f"{dnm_dir}/Satterstrom_2026_ASD_dnv_SNV_indel.txt.gz"
        )
        assert resources.import_dnms.satterstrom_2026_ddd == (
            f"{dnm_dir}/Satterstrom_2026_DDD_dnv_SNV_indel.txt.gz"
        )
        cohorts = get_dnm_sources()
        assert sorted(cohorts) == [
            "cdh_2021",
            "chd_2017",
            "decode_psychencode",
            "ee_2014",
            "gnomad_v4_1",
            "ofc_2020",
            "satterstrom_2026_asd",
            "satterstrom_2026_ddd",
        ]
        for cohort, source in cohorts.items():
            assert _path(getattr(resources.import_dnms, cohort)) == _path(source)
        de_novo = resources.import_dnms.gnomad_v4_1
        assert isinstance(de_novo, TableResource)
        assert de_novo.path == gnomad_grch38.de_novo().versions["4.1"].path
        assert resources.import_genomic_features.published_features_path == (
            "gs://gnomad-nc-constraint-v31-paper/misc/genomic_features13_genome_1kb.txt"
        )


class TestGetConstraintResourcesRrSteps:
    """Test the rr steps built by the get_constraint_resources function."""

    def test_inputs(self) -> None:
        """
        Test that the rr steps read the imports, each other's outputs, and the flags.

        The gene flags come from the v4.1.2 constraint metrics Table whatever the
        version. The training set is made from the site features, and the tuning and
        the fit read it; they and ``--compute-rr`` also read the training set and the
        site features to check the Tables they were made from.
        """
        resources = get_constraint_resources("4.1.1", overwrite=False, test=True)
        sites = resources.create_rr_site_features
        # The training set and --compute-rr read the DNMs only to check the site
        # features are of them.
        for step in [sites, resources.create_rr_training_set, resources.compute_rr]:
            assert step.dnm_ht.path == resources.import_dnms.dnm_ht.path
        # The training set reads the genomic features only to check the site
        # features are of them.
        for step in [sites, resources.create_rr_training_set, resources.compute_rr]:
            assert (
                step.genomic_features_ht.path
                == resources.import_genomic_features.genomic_features_ht.path
            )
        assert sites.gene_flags_ht.path == get_rr_gene_flags_ht().path
        assert "/v4.1.2/" in get_rr_gene_flags_ht().path
        training = resources.create_rr_training_set
        assert training.rr_site_features_ht.path == sites.rr_site_features_ht.path
        assert (
            resources.screen_rr_features.rr_site_features_ht.path
            == sites.rr_site_features_ht.path
        )
        # The tuning, the fit and --compute-rr also read the site features, and
        # --compute-rr the training set, to check the Table they were made from.
        checked = [
            resources.tune_rr_penalty,
            resources.train_rr_models,
            resources.compute_rr,
        ]
        for step in checked:
            assert step.rr_training_ht.path == training.rr_training_ht.path
            assert step.rr_site_features_ht.path == sites.rr_site_features_ht.path
        train = resources.train_rr_models
        assert (
            train.rr_penalty_tuning_ht.path
            == resources.tune_rr_penalty.rr_penalty_tuning_ht.path
        )
        assert (
            resources.compute_rr.rr_models_ht.path
            == resources.train_rr_models.rr_models_ht.path
        )

    @pytest.mark.parametrize("rr_feature_screen", [False, True])
    def test_training_set_reads_the_screen_only_to_select(
        self, rr_feature_screen: bool
    ) -> None:
        """
        Test that the screen is an input of the training set only with a selection.

        With every feature, ``--create-rr-training-set`` doesn't need
        ``--screen-rr-features`` to have run; with a selection from the screen, it
        checks the screen exists.
        """
        resources = get_constraint_resources(
            "4.1.1", overwrite=False, test=True, rr_feature_screen=rr_feature_screen
        )
        screen_inputs = resources.create_rr_training_set.input_resources.get(
            "expected_models.py --screen-rr-features", []
        )
        screen = resources.screen_rr_features.rr_feature_screen_ht
        assert [r.path for r in screen_inputs] == (
            [screen.path] if rr_feature_screen else []
        )

    @pytest.mark.parametrize("test", [False, True])
    @pytest.mark.parametrize("directory_post_fix", [None, "d"])
    @pytest.mark.parametrize("path_post_fix", [None, "p"])
    def test_inputs_match_the_constraint_steps(
        self, test: bool, directory_post_fix: str, path_post_fix: str
    ) -> None:
        """
        Test that the rr steps read the Tables of the same constraint pipeline run.

        For the same version, test flag, and post-fixes, the site features come from
        the preprocessed Table that ``--preprocess-data`` writes, and rr is
        normalized on the per-variant expected Table that
        ``--aggregate-per-variant-expected`` aggregates. ``--compute-rr`` writes the
        rr Table to its getter's path with the same settings, which
        ``--apply-regional-rr`` reads.
        """
        kwargs = {
            "test": test,
            "directory_post_fix": directory_post_fix,
            "path_post_fix": path_post_fix,
        }
        resources = get_constraint_resources("4.1.1", overwrite=False, **kwargs)
        assert (
            resources.create_rr_site_features.temp_preprocess_data_ht.path
            == resources.preprocess_data.temp_preprocess_data_ht.path
        )
        assert (
            resources.compute_rr.per_variant_apply_ht.path
            == resources.aggregate_per_variant_expected.per_variant_apply_ht.path
        )
        assert (
            resources.compute_rr.regional_rr_ht.path == get_regional_rr_ht(
                version="4.1.1", **kwargs
            ).path
        )

    @pytest.mark.parametrize("test", [False, True])
    @pytest.mark.parametrize("directory_post_fix", [None, "d"])
    @pytest.mark.parametrize("path_post_fix", [None, "p"])
    def test_rr_models_take_only_the_directory_post_fix(
        self, test: bool, directory_post_fix: str, path_post_fix: str
    ) -> None:
        """
        Test that the rr model Tables ignore ``--path-post-fix``, unlike the rr Table.

        Nothing they're built from takes the path post-fix, so a post-fixed run
        reuses the models of the run without it. The rr Table is normalized on the
        post-fixed per-variant expected Table, so it takes both. Regression test: the
        rr model Tables took the path post-fix, so every post-fixed run had to rebuild
        identical models, context scan included, before ``--compute-rr`` would run.
        """
        kwargs = {"version": "4.1.1", "test": test}
        resources = get_constraint_resources(
            overwrite=False,
            directory_post_fix=directory_post_fix,
            path_post_fix=path_post_fix,
            **kwargs,
        )
        kwargs["directory_post_fix"] = directory_post_fix
        assert [
            resources.create_rr_site_features.rr_site_features_ht.path,
            resources.screen_rr_features.rr_feature_screen_ht.path,
            resources.create_rr_training_set.rr_training_ht.path,
            resources.tune_rr_penalty.rr_penalty_tuning_ht.path,
            resources.train_rr_models.rr_models_ht.path,
            resources.compute_rr.rr_models_ht.path,
        ] == [
            get_rr_site_features_ht(**kwargs).path,
            get_rr_feature_screen_ht(**kwargs).path,
            get_rr_training_ht(**kwargs).path,
            get_rr_penalty_tuning_ht(**kwargs).path,
            get_rr_models_ht(**kwargs).path,
            get_rr_models_ht(**kwargs).path,
        ]
        assert (
            resources.compute_rr.regional_rr_ht.path == get_regional_rr_ht(
                path_post_fix=path_post_fix, **kwargs
            ).path
        )

    @pytest.mark.parametrize("test", [False, True])
    @pytest.mark.parametrize("directory_post_fix", [None, "d"])
    @pytest.mark.parametrize("path_post_fix", [None, "p"])
    def test_rr_post_fix(
        self,
        test: bool,
        directory_post_fix: Optional[str],
        path_post_fix: Optional[str],
    ) -> None:
        """
        Test that an rr post-fix (--gnocchi-rr) gives that run's rr Tables their own paths.

        The training set, penalty tuning and models get it, and the rr Table gets it
        after the path post-fix; the steps read the post-fixed Tables, and
        ``--apply-regional-rr`` reads the rr Table ``--compute-rr`` writes. The site
        features and feature screen are shared with the default run.
        """
        kwargs = {
            "version": "4.1.1",
            "test": test,
            "directory_post_fix": directory_post_fix,
        }
        params = {
            "overwrite": False,
            "path_post_fix": path_post_fix,
            "apply_regional_rr": True,
            **kwargs,
        }
        default = get_constraint_resources(**params)
        resources = get_constraint_resources(**params, gnocchi_rr=True)
        training = get_rr_training_ht(path_post_fix="gnocchi", **kwargs).path
        tuning = get_rr_penalty_tuning_ht(path_post_fix="gnocchi", **kwargs).path
        models = get_rr_models_ht(path_post_fix="gnocchi", **kwargs).path
        rr = get_regional_rr_ht(
            path_post_fix=f"{path_post_fix}.gnocchi" if path_post_fix else "gnocchi",
            **kwargs,
        ).path
        assert resources.create_rr_training_set.rr_training_ht.path == training
        assert resources.tune_rr_penalty.rr_penalty_tuning_ht.path == tuning
        assert resources.train_rr_models.rr_models_ht.path == models
        assert resources.compute_rr.regional_rr_ht.path == rr
        for step in [
            resources.tune_rr_penalty,
            resources.train_rr_models,
            resources.compute_rr,
        ]:
            assert step.rr_training_ht.path == training
        assert resources.train_rr_models.rr_penalty_tuning_ht.path == tuning
        assert resources.compute_rr.rr_models_ht.path == models
        assert resources.aggregate_per_variant_expected.regional_rr_ht.path == rr
        assert len({training, tuning, models, rr}) == 4
        assert rr != default.compute_rr.regional_rr_ht.path
        assert (
            resources.create_rr_site_features.rr_site_features_ht.path
            == default.create_rr_site_features.rr_site_features_ht.path
        )
        assert (
            resources.screen_rr_features.rr_feature_screen_ht.path
            == default.screen_rr_features.rr_feature_screen_ht.path
        )
