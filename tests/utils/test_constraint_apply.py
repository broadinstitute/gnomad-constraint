"""Tests for the apply-models and aggregation functions in ``gnomad_constraint.utils.constraint``."""

import functools
import math
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

import hail as hl
import pytest
from gnomad.utils.constraint import build_models, get_plateau_model_form

from gnomad_constraint.resources.constants import (
    AGGREGATE_SUM_FIELDS,
    EXPONENTIAL_PLATEAU_GROUPING,
    MU_GROUPING,
)
from gnomad_constraint.utils.constraint import (
    _annotate_apply_models_globals,
    _apply_constraint_models,
    _prepare_ht_for_apply_models,
    aggregate_by_constraint_groups,
    aggregate_per_variant_expected_ht,
    create_aggregated_expected_ht,
    create_per_variant_expected_ht,
)

CSQ_TYPE = hl.tstruct(
    most_severe_consequence=hl.tstr,
    lof=hl.tstr,
    polyphen_prediction=hl.tstr,
    gene_symbol=hl.tstr,
    gene_id=hl.tstr,
    transcript_id=hl.tstr,
    canonical=hl.tint32,
    mane_select=hl.tstr,
)

APPLY_MODEL_TYPE = hl.tstruct(
    high_or_low_coverage=hl.tstr,
    model_group=hl.tstruct(cpg=hl.tbool, genomic_region=hl.tstr),
)

PREPROCESSED_TYPE = hl.tstruct(
    locus=hl.tlocus("GRCh38"),
    alleles=hl.tarray(hl.tstr),
    context=hl.tstr,
    ref=hl.tstr,
    alt=hl.tstr,
    methylation_level=hl.tint32,
    cpg=hl.tbool,
    transition=hl.tbool,
    mutation_type=hl.tstr,
    mutation_type_model=hl.tstr,
    exomes_coverage=hl.tint32,
    vep=hl.tstruct(transcript_consequences=hl.tarray(CSQ_TYPE)),
    calibrate_mu=hl.tstruct(
        observed_variants=hl.tarray(hl.tint32),
        possible_variants=hl.tint32,
        apply_model=APPLY_MODEL_TYPE,
    ),
)

NON_CPG = {
    "context": "ATG",
    "ref": "T",
    "alt": "C",
    "methylation_level": 0,
    "cpg": False,
    "transition": True,
    "mutation_type": "non-CpG transition",
    "mutation_type_model": "non-CpG transition",
}
CPG = {
    "context": "ACG",
    "ref": "C",
    "alt": "T",
    "methylation_level": 2,
    "cpg": True,
    "transition": True,
    "mutation_type": "CpG",
    "mutation_type_model": "CpG",
}
CPG_METHYLATION_1 = {**CPG, "methylation_level": 1}
MU_SNP = {False: 1e-8, True: 1e-7}
"""Mutation rate of the non-CpG and CpG (methylation level 2) substitutions."""
MU_SNP_CPG_METHYLATION_1 = 5e-8
"""Mutation rate of the CpG substitution at methylation level 1."""

PLATEAU_MODELS = {
    hl.Struct(cpg=False, genomic_region="autosome_or_par"): [[0.1, 2e7], [0.05, 1e7]],
    hl.Struct(cpg=True, genomic_region="autosome_or_par"): [[0.2, 2e6], [0.1, 1e6]],
    hl.Struct(cpg=False, genomic_region="chrx_nonpar"): [[0.05, 1.5e7], [0.025, 7.5e6]],
}
"""
One [intercept, slope] model per frequency group.

With the fixture's mutation rates, the autosome non-CpG model gives ppo [0.3, 0.15],
the CpG model [0.4, 0.2], and the chrX non-PAR model [0.2, 0.1], so a site's
expected counts show which model it got.
"""

EXPONENTIAL_PLATEAU_MODELS = {
    hl.Struct(genomic_region="autosome_or_par"): [
        hl.Struct(c=0.1, c0=0.8, k=2e7),
        hl.Struct(c=0.2, c0=0.7, k=1e7),
    ],
    hl.Struct(genomic_region="chrx_nonpar"): [
        hl.Struct(c=0.3, c0=0.6, k=1e7),
        hl.Struct(c=0.4, c0=0.5, k=5e6),
    ],
}
"""
One exponential model per frequency group, keyed by genomic region alone.

As the pipeline builds them, CpG and non-CpG sites in a region share a model.
"""


def _exponential_ppo(genomic_region: str, mu: float) -> List[float]:
    """Return the exponential models' predicted proportion observed of a region."""
    models = EXPONENTIAL_PLATEAU_MODELS[hl.Struct(genomic_region=genomic_region)]
    return [1 - m.c - m.c0 * math.exp(-m.k * mu) for m in models]


def _plateau_models(form: str) -> hl.expr.DictExpression:
    """Return the linear or the exponential plateau models as a Hail expression."""
    return hl.literal(
        {"linear": PLATEAU_MODELS, "exponential": EXPONENTIAL_PLATEAU_MODELS}[form]
    )


COVERAGE_MODEL = (0.1, 0.02)
"""[intercept, slope] of the coverage model on linear coverage."""

HIGH_COV = 60
LOW_COV = 20
LOW_COV_CORRECTION = COVERAGE_MODEL[0] + COVERAGE_MODEL[1] * LOW_COV

GROUPINGS = [
    "annotation",
    "modifier",
    "gene",
    "gene_id",
    "transcript",
    "canonical",
    "mane_select",
]


def _csq(
    consequence: str,
    transcript: str = "T1",
    lof: Optional[str] = None,
    canonical: Optional[int] = 1,
    mane_select: Optional[str] = "NM_1",
    gene: str = "G1",
    polyphen: Optional[str] = None,
) -> hl.Struct:
    """Return a VEP transcript consequence, for gene G1 by default."""
    return hl.Struct(
        most_severe_consequence=consequence,
        lof=lof,
        polyphen_prediction=polyphen,
        gene_symbol=gene,
        gene_id=f"ENS{gene}",
        transcript_id=transcript,
        canonical=canonical,
        mane_select=mane_select,
    )


def _variant(
    pos: int,
    sub: Dict,
    coverage: Optional[int],
    observed: Optional[List[int]],
    possible: Optional[int],
    csqs: List[hl.Struct],
    has_apply_model: bool = True,
    skip_coverage_model: bool = False,
    contig: str = "chr1",
    genomic_region: str = "autosome_or_par",
) -> Dict:
    """Return a preprocessed context row.

    With ``skip_coverage_model``, low coverage sites get no apply model, as in
    preprocessing with ``--skip-coverage-model``.
    """
    if skip_coverage_model and coverage is not None and coverage < 40:
        has_apply_model = False
    apply_model = None
    if has_apply_model and coverage is not None:
        apply_model = hl.Struct(
            high_or_low_coverage="high" if coverage >= 40 else "low",
            model_group=hl.Struct(cpg=sub["cpg"], genomic_region=genomic_region),
        )
    return dict(
        locus=hl.Locus(contig, pos, "GRCh38"),
        alleles=[sub["ref"], sub["alt"]],
        **sub,
        exomes_coverage=coverage,
        vep=hl.Struct(transcript_consequences=csqs),
        calibrate_mu=hl.Struct(
            observed_variants=observed,
            possible_variants=possible,
            apply_model=apply_model,
        ),
    )


def _preprocessed_ht(skip_coverage_model: bool = False) -> hl.Table:
    """Return a small Table shaped like ``prepare_ht_for_constraint_calculations``.

    One gene with a MANE Select transcript (T1) and two other transcripts (T2 and
    T3), and a chrX non-PAR gene (G2, transcript TX). Synonymous variants are at high
    and low coverage, so the coverage model changes their expected count. Three of
    the synonymous variants share their substitution, coverage, transcript, and
    consequence, so the aggregated path sums them into one row with three possible
    variants before applying the models. T1's missense variant has a PolyPhen
    prediction, which becomes its modifier. T3 has six CpG missense variants at two
    coverages and two methylation levels, so the aggregated path applies the models
    to four rows with different mutation rates and coverage corrections. The last
    four rows are dropped before the models are applied, or by the coding-consequence
    filter.

    :param skip_coverage_model: Whether to give low coverage sites no apply model,
        as preprocessing does with ``--skip-coverage-model``. Default is False.
    """
    variant = functools.partial(_variant, skip_coverage_model=skip_coverage_model)
    rows = [
        variant(
            1,
            NON_CPG,
            HIGH_COV,
            [1, 0],
            1,
            [
                _csq("synonymous_variant"),
                _csq("missense_variant", "T2", canonical=None, mane_select=None),
            ],
        ),
        variant(2, NON_CPG, LOW_COV, [0, 0], 1, [_csq("synonymous_variant")]),
        variant(
            3,
            CPG,
            HIGH_COV,
            [1, 1],
            1,
            [_csq("missense_variant", polyphen="probably_damaging")],
        ),
        variant(4, CPG, LOW_COV, [0, 0], 1, [_csq("stop_gained", lof="HC")]),
        variant(5, NON_CPG, HIGH_COV, [1, 0], 1, [_csq("stop_gained", lof="LC")]),
        # Same substitution, coverage, transcript, and consequence as position 1.
        variant(10, NON_CPG, HIGH_COV, [0, 0], 1, [_csq("synonymous_variant")]),
        variant(11, NON_CPG, HIGH_COV, [1, 1], 1, [_csq("synonymous_variant")]),
        variant(
            3_000_000,
            NON_CPG,
            HIGH_COV,
            [1, 0],
            1,
            [_csq("synonymous_variant", "TX", gene="G2")],
            contig="chrX",
            genomic_region="chrx_nonpar",
        ),
        # One CpG group in T3: (methylation level, coverage) of (2, high) twice,
        # (2, low), (1, high), and (1, low) twice.
        *[
            variant(
                pos,
                sub,
                coverage,
                observed,
                1,
                [
                    _csq(
                        "missense_variant",
                        "T3",
                        canonical=None,
                        mane_select=None,
                        polyphen="benign",
                    )
                ],
            )
            for pos, sub, coverage, observed in [
                (20, CPG, HIGH_COV, [1, 1]),
                (21, CPG, HIGH_COV, [1, 0]),
                (22, CPG, LOW_COV, [1, 0]),
                (23, CPG_METHYLATION_1, HIGH_COV, [0, 0]),
                (24, CPG_METHYLATION_1, LOW_COV, [1, 1]),
                (25, CPG_METHYLATION_1, LOW_COV, [1, 0]),
            ]
        ],
        # No apply model: outside both coverage models.
        variant(
            6,
            NON_CPG,
            30,
            [0, 0],
            1,
            [_csq("synonymous_variant")],
            has_apply_model=False,
        ),
        # Not possible: e.g. a common variant.
        variant(7, NON_CPG, HIGH_COV, [0, 0], 0, [_csq("synonymous_variant")]),
        # Exome coverage undefined: observed and possible are missing.
        variant(8, NON_CPG, None, None, None, [_csq("synonymous_variant")]),
        # Non-coding consequence.
        variant(9, NON_CPG, HIGH_COV, [1, 0], 1, [_csq("intron_variant")]),
    ]
    return hl.Table.parallelize(rows, PREPROCESSED_TYPE, key=["locus", "alleles"])


def _mutation_ht() -> hl.Table:
    """Return a mutation rate Table for the substitutions in the fixture."""
    return hl.Table.parallelize(
        [
            {**{k: sub[k] for k in MU_GROUPING}, "mu_snp": mu_snp}
            for sub, mu_snp in [
                (NON_CPG, MU_SNP[False]),
                (CPG, MU_SNP[True]),
                (CPG_METHYLATION_1, MU_SNP_CPG_METHYLATION_1),
            ]
        ],
        hl.tstruct(
            context=hl.tstr,
            ref=hl.tstr,
            alt=hl.tstr,
            methylation_level=hl.tint32,
            mu_snp=hl.tfloat64,
        ),
        key=list(MU_GROUPING),
    )


def _coverage_model_expr(
    coverage_model: Optional[Tuple[float, float]],
) -> Optional[hl.expr.ArrayExpression]:
    """Return the coverage model as a Hail expression, or None to skip it."""
    return None if coverage_model is None else hl.literal(list(coverage_model))


def _rows_by_group(ht: hl.Table) -> Dict[Tuple[str, str, str], hl.Struct]:
    """Return rows keyed by (transcript, annotation, modifier)."""
    return {(r.transcript, r.annotation, r.modifier): r for r in ht.collect()}


@functools.lru_cache(maxsize=None)
def _prepared(use_mane_select: bool) -> Tuple[List[str], List[str], List[hl.Struct]]:
    """Return the groupings, row fields, and rows of ``_prepare_ht_for_apply_models``.

    Results are cached because each Hail run costs more than the assertions.
    """
    ht, groupings = _prepare_ht_for_apply_models(
        _preprocessed_ht(), use_mane_select=use_mane_select
    )
    return list(groupings), list(ht.row), ht.collect()


@functools.lru_cache(maxsize=None)
def _per_variant_expected(
    coverage_model: Optional[Tuple[float, float]], form: str = "linear"
) -> Dict:
    """Return the fields, globals, and rows of ``create_per_variant_expected_ht``.

    ``form`` picks the linear or the exponential plateau models.
    """
    ht = create_per_variant_expected_ht(
        _preprocessed_ht(skip_coverage_model=coverage_model is None),
        _mutation_ht(),
        _plateau_models(form),
        _coverage_model_expr(coverage_model),
        use_mane_select=True,
    )
    return {
        "fields": list(ht.row),
        "params": hl.eval(ht.apply_models_globals),
        "rows": {(r.locus.position, r.transcript): r for r in ht.collect()},
    }


@functools.lru_cache(maxsize=None)
def _path_sums(
    path: str,
    coverage_model: Optional[Tuple[float, float]],
    log10_coverage: bool = False,
    form: str = "linear",
) -> Dict:
    """Return the key, row type, globals, and rows of one path's per-group sums.

    ``path`` is "per_variant" (apply the models per variant, then aggregate) or
    "aggregated" (aggregate the counts, then apply the models). ``form`` picks the
    linear or the exponential plateau models.
    """
    preprocessed_ht = _preprocessed_ht(skip_coverage_model=coverage_model is None)
    if path == "per_variant":
        ht = create_per_variant_expected_ht(
            preprocessed_ht,
            _mutation_ht(),
            _plateau_models(form),
            _coverage_model_expr(coverage_model),
            log10_coverage=log10_coverage,
            use_mane_select=True,
        )
        ht = aggregate_per_variant_expected_ht(ht)
    else:
        ht = create_aggregated_expected_ht(
            preprocessed_ht,
            _mutation_ht(),
            _plateau_models(form),
            _coverage_model_expr(coverage_model),
            log10_coverage=log10_coverage,
            use_mane_select=True,
        )
    return {
        "key": list(ht.key),
        "row_type": ht.row_value.dtype,
        "params": hl.eval(ht.apply_models_globals),
        "rows": _rows_by_group(ht),
    }


class TestPrepareHtForApplyModels:
    """Test the _prepare_ht_for_apply_models function."""

    @pytest.mark.parametrize(
        "use_mane_select, expected_groupings",
        [(True, GROUPINGS), (False, GROUPINGS[:-1])],
    )
    def test_groupings(
        self, use_mane_select: bool, expected_groupings: List[str]
    ) -> None:
        """Test the VEP grouping fields, with and without the MANE Select group."""
        groupings, fields, _ = _prepared(use_mane_select)
        assert groupings == expected_groupings
        assert all(g in fields for g in expected_groupings)
        assert "vep" not in fields

    def test_filters_and_explodes(self) -> None:
        """Test that unusable variants are dropped and consequences are exploded.

        Variants with no apply model, no possible count, or undefined exome
        coverage are dropped. A variant with two transcript consequences gives two
        rows.
        """
        _, _, rows = _prepared(True)
        assert sorted((r.locus.position, r.transcript) for r in rows) == [
            (1, "T1"),
            (1, "T2"),
            (2, "T1"),
            (3, "T1"),
            (4, "T1"),
            (5, "T1"),
            (9, "T1"),
            (10, "T1"),
            (11, "T1"),
            *[(pos, "T3") for pos in range(20, 26)],
            (3_000_000, "TX"),
        ]

    def test_promotes_calibrate_mu_fields(self) -> None:
        """Test that the calibrate_mu fields are available at the top level."""
        _, fields, _ = _prepared(True)
        for field in ["observed_variants", "possible_variants", "apply_model"]:
            assert field in fields

    @pytest.mark.parametrize(
        "func, args",
        [
            (_prepare_ht_for_apply_models, ()),
            (create_per_variant_expected_ht, ("mutation_ht", "plateau_models", None)),
            (create_aggregated_expected_ht, ("mutation_ht", "plateau_models", None)),
        ],
    )
    def test_vep_annotation_is_not_an_option(self, func: Callable, args: Tuple) -> None:
        """Test that the models can only be applied to the transcript consequences.

        ``worst_csq_by_gene`` never ran end to end on v4: the metrics, ranking, and
        release steps need transcripts. See issue #62.
        """
        inputs = {
            "mutation_ht": _mutation_ht(),
            "plateau_models": hl.literal(PLATEAU_MODELS),
        }
        args = [inputs.get(a, a) for a in args]
        with pytest.raises(TypeError, match="custom_vep_annotation"):
            func(_preprocessed_ht(), *args, custom_vep_annotation="worst_csq_by_gene")


class TestApplyConstraintModels:
    """Test the _apply_constraint_models and _annotate_apply_models_globals functions."""

    PLATEAU_MODELS = {
        hl.Struct(cpg=False): [[0.1, 2e7]],
        hl.Struct(cpg=True): [[0.2, 1e7]],
    }

    def _ht(self, coverage_groups: List[str]) -> hl.Table:
        """Return sites at high coverage (60) or low coverage (20)."""
        rows = [
            dict(
                idx=i,
                mu_snp=1e-8,
                possible_variants=1,
                exomes_coverage=60 if g == "high" else 20,
                apply_model=hl.Struct(
                    high_or_low_coverage=g, model_group=hl.Struct(cpg=False)
                ),
            )
            for i, g in enumerate(coverage_groups)
        ]
        return hl.Table.parallelize(
            rows,
            hl.tstruct(
                idx=hl.tint32,
                mu_snp=hl.tfloat64,
                possible_variants=hl.tint64,
                exomes_coverage=hl.tint32,
                apply_model=hl.tstruct(
                    high_or_low_coverage=hl.tstr,
                    model_group=hl.tstruct(cpg=hl.tbool),
                ),
            ),
            key="idx",
        )

    def test_without_coverage_model(self) -> None:
        """Test that skipping the coverage model gives plateau-only expected counts.

        With ``--skip-coverage-model``, preprocessing assigns sites only to the high
        coverage model, so the correction is 1 and ``coverage_correction`` is still
        present for the downstream sums.
        """
        ht = _apply_constraint_models(
            self._ht(["high", "high"]), hl.literal(self.PLATEAU_MODELS), None
        )
        for row in ht.collect():
            assert row.coverage_correction == 1.0
            assert row.mu == pytest.approx(1e-8)
            assert row.expected_variants[0] == pytest.approx(0.3)

    @pytest.mark.parametrize(
        "log10_coverage, expected_correction",
        [(False, 0.1 + 0.02 * 20), (True, 0.1 + 0.02 * math.log10(20))],
    )
    def test_with_coverage_model(
        self, log10_coverage: bool, expected_correction: float
    ) -> None:
        """Test that the coverage model corrects only low coverage sites."""
        ht = _apply_constraint_models(
            self._ht(["high", "low"]),
            hl.literal(self.PLATEAU_MODELS),
            hl.literal([0.1, 0.02]),
            log10_coverage=log10_coverage,
        )
        high, low = ht.order_by("idx").collect()
        assert high.coverage_correction == 1.0
        assert low.coverage_correction == pytest.approx(expected_correction)
        assert low.expected_variants[0] == pytest.approx(0.3 * expected_correction)

    def test_missing_plateau_model(self) -> None:
        """Test that a site whose model group has no plateau model raises an error.

        Regression test: the lookup returned missing, so the site's expected count
        dropped out of the sums while its observed count stayed, with no error.
        """
        plateau_models = {hl.Struct(cpg=True): [[0.2, 1e7]]}
        ht = _apply_constraint_models(
            self._ht(["high"]), hl.literal(plateau_models), None
        )
        with pytest.raises(Exception, match="No plateau model"):
            ht.collect()

    def test_plateau_model_key_not_in_model_group(self) -> None:
        """Test that models keyed by a field the model groups lack raise up front."""
        with pytest.raises(ValueError, match="genomic_region"):
            _apply_constraint_models(
                self._ht(["high"]), _plateau_models("exponential"), None
            )

    @pytest.mark.parametrize(
        "coverage_model, expected", [(None, None), ([0.1, 0.02], [0.1, 0.02])]
    )
    def test_globals(
        self, coverage_model: Optional[List[float]], expected: Optional[List[float]]
    ) -> None:
        """Test that the coverage model global is a typed missing value when skipped."""
        ht = _annotate_apply_models_globals(
            self._ht(["high"]),
            hl.literal(self.PLATEAU_MODELS),
            hl.literal(coverage_model) if coverage_model else None,
            True,
            ["gene"],
        )
        assert ht.apply_models_globals.coverage_model.dtype == hl.tarray(hl.tfloat64)
        assert hl.eval(ht.apply_models_globals.coverage_model) == expected


class TestCreatePerVariantExpectedHt:
    """Test the create_per_variant_expected_ht function."""

    @pytest.mark.parametrize("coverage_model", [COVERAGE_MODEL, None])
    def test_high_coverage_site(
        self, coverage_model: Optional[Tuple[float, float]]
    ) -> None:
        """Test mu, expected, and coverage correction at a high coverage site."""
        high = _per_variant_expected(coverage_model)["rows"][(1, "T1")]
        assert high.mu_snp == pytest.approx(MU_SNP[False])
        assert high.coverage_correction == pytest.approx(1.0)
        assert high.mu == pytest.approx(MU_SNP[False])
        assert high.predicted_proportion_observed == pytest.approx([0.3, 0.15])
        assert high.expected_variants == pytest.approx([0.3, 0.15])

    @pytest.mark.parametrize(
        "site, ppo",
        [
            # CpG on an autosome.
            ((3, "T1"), [0.4, 0.2]),
            # Non-CpG in chrX non-PAR.
            ((3_000_000, "TX"), [0.2, 0.1]),
        ],
    )
    def test_plateau_model_lookup(
        self, site: Tuple[int, str], ppo: List[float]
    ) -> None:
        """Test that each high coverage site gets the plateau model for its group."""
        row = _per_variant_expected(COVERAGE_MODEL)["rows"][site]
        assert row.predicted_proportion_observed == pytest.approx(ppo)
        assert row.expected_variants == pytest.approx(ppo)

    @pytest.mark.parametrize(
        "site, genomic_region, mu, correction",
        [
            ((1, "T1"), "autosome_or_par", MU_SNP[False], 1.0),
            # CpG, with the same model as the non-CpG sites of its region.
            ((3, "T1"), "autosome_or_par", MU_SNP[True], 1.0),
            ((2, "T1"), "autosome_or_par", MU_SNP[False], LOW_COV_CORRECTION),
            ((3_000_000, "TX"), "chrx_nonpar", MU_SNP[False], 1.0),
        ],
    )
    def test_exponential_plateau_model_lookup(
        self,
        site: Tuple[int, str],
        genomic_region: str,
        mu: float,
        correction: float,
    ) -> None:
        """
        Test that each site gets the exponential model of its region.

        The models are keyed by ``genomic_region`` alone, so they're looked up by that
        field of the ``(cpg, genomic_region)`` model group, and the coverage model
        multiplies them at low coverage.
        """
        row = _per_variant_expected(COVERAGE_MODEL, "exponential")["rows"][site]
        ppo = _exponential_ppo(genomic_region, mu)
        assert row.predicted_proportion_observed == pytest.approx(ppo)
        assert row.expected_variants == pytest.approx([p * correction for p in ppo])

    def test_built_models_apply_after_save_and_read(self, tmp_path: Path) -> None:
        """
        Test that models built by gnomad_methods apply after a save and a read.

        The training points follow ``EXPONENTIAL_PLATEAU_MODELS`` without noise, with
        CpG and non-CpG points in each region. The models built from them per region,
        as ``--build-models`` builds them, written with ``write_expression`` and read
        back as the apply steps read ``plateau.he``, give each site its region's model,
        so a change in the type, key or shape of the built models fails here.
        """
        rows = []
        for group, models in EXPONENTIAL_PLATEAU_MODELS.items():
            for level in range(20):
                mu = 0.1e-8 * 1.3**level
                rows.append(
                    {
                        "context": "ACA",
                        "ref": "C",
                        "alt": "T",
                        "methylation_level": level,
                        "mu_snp": mu,
                        "build_model": hl.Struct(
                            high_or_low_coverage="high",
                            model_group=hl.Struct(
                                cpg=level % 2 == 0,
                                genomic_region=group.genomic_region,
                            ),
                        ),
                        "exomes_coverage": HIGH_COV,
                        "observed_variants": [
                            round(1e6 * (1 - m.c - m.c0 * math.exp(-m.k * mu)))
                            for m in models
                        ],
                        "possible_variants": 1_000_000,
                    }
                )
        train_ht = hl.Table.parallelize(
            rows,
            hl.tstruct(
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                mu_snp=hl.tfloat64,
                build_model=hl.tstruct(
                    high_or_low_coverage=hl.tstr,
                    model_group=hl.tstruct(cpg=hl.tbool, genomic_region=hl.tstr),
                ),
                exomes_coverage=hl.tint32,
                observed_variants=hl.tarray(hl.tint64),
                possible_variants=hl.tint64,
            ),
        )
        _, plateau_models = build_models(
            train_ht,
            train_ht.exomes_coverage,
            model_group_expr=train_ht.build_model,
            skip_coverage_model=True,
            plateau_model_form=get_plateau_model_form(
                "exponential", model_group_fields=EXPONENTIAL_PLATEAU_GROUPING
            ),
        )
        assert plateau_models.dtype.key_type == hl.tstruct(genomic_region=hl.tstr)
        path = str(tmp_path / "plateau.he")
        hl.experimental.write_expression(plateau_models, path)

        ht = create_per_variant_expected_ht(
            _preprocessed_ht(),
            _mutation_ht(),
            hl.experimental.read_expression(path),
            _coverage_model_expr(COVERAGE_MODEL),
            use_mane_select=True,
        )
        rows = {(r.locus.position, r.transcript): r for r in ht.collect()}
        for site, genomic_region, mu in [
            ((1, "T1"), "autosome_or_par", MU_SNP[False]),
            ((3, "T1"), "autosome_or_par", MU_SNP[True]),
            ((3_000_000, "TX"), "chrx_nonpar", MU_SNP[False]),
        ]:
            assert rows[site].predicted_proportion_observed == pytest.approx(
                _exponential_ppo(genomic_region, mu), rel=1e-3
            )

    def test_missing_exponential_plateau_model(self) -> None:
        """Test that a site whose region has no exponential model raises an error."""
        autosome = hl.Struct(genomic_region="autosome_or_par")
        ht = create_per_variant_expected_ht(
            _preprocessed_ht(),
            _mutation_ht(),
            hl.literal({autosome: EXPONENTIAL_PLATEAU_MODELS[autosome]}),
            _coverage_model_expr(COVERAGE_MODEL),
            use_mane_select=True,
        )
        with pytest.raises(Exception, match="No plateau model.*chrx_nonpar"):
            ht.collect()

    def test_exponential_globals(self) -> None:
        """Test that the globals record the exponential plateau models."""
        params = _per_variant_expected(COVERAGE_MODEL, "exponential")["params"]
        assert params.plateau_models == EXPONENTIAL_PLATEAU_MODELS

    def test_low_coverage_site(self) -> None:
        """Test that the coverage model corrects a low coverage site."""
        low = _per_variant_expected(COVERAGE_MODEL)["rows"][(2, "T1")]
        assert low.coverage_correction == pytest.approx(LOW_COV_CORRECTION)
        assert low.mu == pytest.approx(MU_SNP[False] * LOW_COV_CORRECTION)
        assert low.expected_variants == pytest.approx(
            [0.3 * LOW_COV_CORRECTION, 0.15 * LOW_COV_CORRECTION]
        )

    def test_low_coverage_site_without_coverage_model(self) -> None:
        """Test that low coverage sites are dropped without a coverage model.

        With ``--skip-coverage-model``, preprocessing gives low coverage sites no
        apply model, so they have no expected counts.
        """
        rows = _per_variant_expected(None)["rows"]
        assert (1, "T1") in rows
        assert (2, "T1") not in rows

    def test_drops_promoted_calibrate_mu_fields(self) -> None:
        """Test that only the nested calibrate_mu struct keeps the counts."""
        fields = _per_variant_expected(COVERAGE_MODEL)["fields"]
        assert "calibrate_mu" in fields
        for field in ["observed_variants", "possible_variants", "apply_model"]:
            assert field not in fields

    @pytest.mark.parametrize("coverage_model", [COVERAGE_MODEL, None])
    def test_globals(self, coverage_model: Optional[Tuple[float, float]]) -> None:
        """Test the model parameters and groupings stored in the globals."""
        params = _per_variant_expected(coverage_model)["params"]
        assert params.coverage_model == (
            None if coverage_model is None else list(coverage_model)
        )
        assert params.log10_coverage is False
        assert list(params.groupings) == GROUPINGS


class TestAggregatePerVariantExpectedHt:
    """Test the aggregate_per_variant_expected_ht function."""

    def test_sums_and_coding_filter(self) -> None:
        """Test the sums per transcript and consequence, and the coding filter."""
        rows = _path_sums("per_variant", COVERAGE_MODEL)["rows"]
        assert set(rows) == {
            ("T1", "synonymous_variant", "None"),
            ("T1", "missense_variant", "probably_damaging"),
            ("T1", "stop_gained", "HC"),
            ("T1", "stop_gained", "LC"),
            ("T2", "missense_variant", "None"),
            ("T3", "missense_variant", "benign"),
            ("TX", "synonymous_variant", "None"),
        }

        # Three high coverage synonymous variants and one low coverage one.
        syn = rows[("T1", "synonymous_variant", "None")]
        assert syn.observed_variants == [2, 1]
        assert syn.possible_variants == 4
        assert syn.mu_snp == pytest.approx(4 * MU_SNP[False])
        assert syn.coverage_correction == pytest.approx(3 + LOW_COV_CORRECTION)
        assert syn.expected_variants == pytest.approx(
            [0.3 * (3 + LOW_COV_CORRECTION), 0.15 * (3 + LOW_COV_CORRECTION)]
        )

    def test_missense_modifier_is_polyphen(self) -> None:
        """
        Test that a missense variant's PolyPhen prediction becomes its modifier.

        T1's missense variant is "probably_damaging", and T2's, with no prediction,
        gets the modifier "None".
        """
        rows = _path_sums("per_variant", COVERAGE_MODEL)["rows"]
        mis = rows[("T1", "missense_variant", "probably_damaging")]
        assert mis.observed_variants == [1, 1]
        assert mis.expected_variants == pytest.approx([0.4, 0.2])
        assert rows[("T2", "missense_variant", "None")].possible_variants == 1

    def test_cpg_group_sums(self) -> None:
        """
        Test the sums of a CpG group at two coverages and two methylation levels.

        T3 has three variants at methylation level 2 (CpG plateau ppo [0.4, 0.2])
        and three at level 1 (ppo [0.3, 0.15]); at each level one or two are at low
        coverage.
        """
        cpg = _path_sums("per_variant", COVERAGE_MODEL)["rows"][
            ("T3", "missense_variant", "benign")
        ]
        assert cpg.observed_variants == [5, 2]
        assert cpg.possible_variants == 6
        assert cpg.mu_snp == pytest.approx(
            3 * MU_SNP[True] + 3 * MU_SNP_CPG_METHYLATION_1
        )
        assert cpg.coverage_correction == pytest.approx(3 + 3 * LOW_COV_CORRECTION)
        # Level 2: two high and one low. Level 1: one high and two low.
        assert cpg.expected_variants == pytest.approx(
            [
                0.4 * (2 + LOW_COV_CORRECTION) + 0.3 * (1 + 2 * LOW_COV_CORRECTION),
                0.2 * (2 + LOW_COV_CORRECTION) + 0.15 * (1 + 2 * LOW_COV_CORRECTION),
            ]
        )

    def test_include_mu_annotations_in_grouping(self) -> None:
        """Test that the mutation rate fields can be added to the grouping."""
        ht = create_per_variant_expected_ht(
            _preprocessed_ht(),
            _mutation_ht(),
            hl.literal(PLATEAU_MODELS),
            _coverage_model_expr(COVERAGE_MODEL),
            use_mane_select=True,
        )
        ht = aggregate_per_variant_expected_ht(
            ht, include_mu_annotations_in_grouping=True
        )
        assert list(ht.key) == [*MU_GROUPING, *GROUPINGS]
        # The seven groups, with T3's split by methylation level.
        assert ht.count() == 8

    def test_regional_rr(self) -> None:
        """
        Test that expected counts are multiplied by the rr of the window and context.

        The windows include both ends, as the pipeline's feature windows do. The first
        covers positions 1-4 of chr1 (rr 2 for the non-CpG context and 0.5 for the CpG
        one); position 5 is just past its end, so its rr is 1. The second window covers
        positions 10 and 11 but has no rr for their context: a missing value under the
        context's key, as in the rr Tables ``compute_rr_ht`` writes, which have every
        context as a key. The chrX site has no window, so its rr is 1 too, as are 10
        and 11's. Only the expected counts change.

        Guards against a lookup that treats only an absent key as no rr. Such a lookup
        makes these sites' expected counts missing, so they drop out of the sums; it
        passed when this fixture left the context's key out.
        """
        ht = create_per_variant_expected_ht(
            _preprocessed_ht(),
            _mutation_ht(),
            hl.literal(PLATEAU_MODELS),
            _coverage_model_expr(COVERAGE_MODEL),
            use_mane_select=True,
        )

        def _window(start: int, end: int) -> hl.Interval:
            return hl.Interval(
                hl.Locus("chr1", start, "GRCh38"),
                hl.Locus("chr1", end, "GRCh38"),
                includes_end=True,
            )

        rr_ht = hl.Table.parallelize(
            [
                {
                    "interval": _window(1, 4),
                    "adj_r": {NON_CPG["context"]: 2.0, CPG["context"]: 0.5},
                },
                {
                    "interval": _window(10, 11),
                    "adj_r": {NON_CPG["context"]: None, CPG["context"]: 3.0},
                },
            ],
            hl.tstruct(
                interval=hl.tinterval(hl.tlocus("GRCh38")),
                adj_r=hl.tdict(hl.tstr, hl.tfloat64),
            ),
            key="interval",
        ).annotate_globals(rr_globals=hl.struct(ridge_penalty=0.3))
        rows = _rows_by_group(
            aggregate_per_variant_expected_ht(ht, regional_rr_ht=rr_ht)
        )
        unadjusted = _path_sums("per_variant", COVERAGE_MODEL)["rows"]
        assert set(rows) == set(unadjusted)

        # Positions 1 (high coverage) and 2 (low coverage) get rr 2; 10 and 11 get 1.
        syn = rows[("T1", "synonymous_variant", "None")]
        assert syn.expected_variants == pytest.approx(
            [0.3 * (4 + 2 * LOW_COV_CORRECTION), 0.15 * (4 + 2 * LOW_COV_CORRECTION)]
        )
        for group, rr in [
            (("T1", "missense_variant", "probably_damaging"), 0.5),
            (("T1", "stop_gained", "HC"), 0.5),
            (("T1", "stop_gained", "LC"), 1.0),
            (("T2", "missense_variant", "None"), 2.0),
            (("TX", "synonymous_variant", "None"), 1.0),
        ]:
            assert rows[group].expected_variants == pytest.approx(
                [rr * e for e in unadjusted[group].expected_variants]
            )
        for group, row in rows.items():
            for field in [
                "observed_variants",
                "possible_variants",
                "mu_snp",
                "coverage_correction",
            ]:
                assert row[field] == pytest.approx(unadjusted[group][field])

    def test_regional_rr_globals(self) -> None:
        """Test that the rr Table's ``rr_globals`` are kept only when rr is applied."""
        ht = create_per_variant_expected_ht(
            _preprocessed_ht(),
            _mutation_ht(),
            hl.literal(PLATEAU_MODELS),
            _coverage_model_expr(COVERAGE_MODEL),
            use_mane_select=True,
        )
        rr_ht = hl.Table.parallelize(
            [],
            hl.tstruct(
                interval=hl.tinterval(hl.tlocus("GRCh38")),
                adj_r=hl.tdict(hl.tstr, hl.tfloat64),
            ),
            key="interval",
        )
        assert (
            "regional_rr_globals" not in aggregate_per_variant_expected_ht(ht).globals
        )
        assert (
            "regional_rr_globals" not in aggregate_per_variant_expected_ht(
                ht, regional_rr_ht=rr_ht
            ).globals
        )
        rr_ht = rr_ht.annotate_globals(rr_globals=hl.struct(ridge_penalty=0.3))
        ht = aggregate_per_variant_expected_ht(ht, regional_rr_ht=rr_ht)
        assert hl.eval(ht.regional_rr_globals.ridge_penalty) == 0.3


class TestCreateAggregatedExpectedHt:
    """Test the create_aggregated_expected_ht function."""

    def test_schema_matches_per_variant_path(self) -> None:
        """Test that both paths have the same key and summed fields."""
        aggregated = _path_sums("aggregated", COVERAGE_MODEL)
        per_variant = _path_sums("per_variant", COVERAGE_MODEL)
        assert aggregated["key"] == per_variant["key"] == GROUPINGS
        assert aggregated["row_type"] == per_variant["row_type"]
        assert set(aggregated["row_type"]) == set(AGGREGATE_SUM_FIELDS)

    @pytest.mark.parametrize("coverage_model", [COVERAGE_MODEL, None])
    def test_globals(self, coverage_model: Optional[Tuple[float, float]]) -> None:
        """Test the model parameters and groupings stored in the globals."""
        params = _path_sums("aggregated", coverage_model)["params"]
        assert params.coverage_model == (
            None if coverage_model is None else list(coverage_model)
        )
        assert list(params.groupings) == GROUPINGS


class TestPerVariantAndAggregatedPathsAgree:
    """Test that the per-variant and aggregated paths give the same sums.

    The two paths apply the models at different stages: per variant and then
    summed, or to summed counts. Every summed field should agree. The aggregated
    path multiplies by the summed possible count, which the three synonymous
    variants that share a row test. T3's CpG group sums rows with different
    mutation rates and coverage corrections, and the observed counts differ between
    the two frequency entries.
    """

    @pytest.mark.parametrize(
        "coverage_model, log10_coverage, form",
        [
            (COVERAGE_MODEL, False, "linear"),
            (COVERAGE_MODEL, True, "linear"),
            (None, False, "linear"),
            (COVERAGE_MODEL, False, "exponential"),
            (COVERAGE_MODEL, True, "exponential"),
            (None, False, "exponential"),
        ],
    )
    def test_same_sums(
        self,
        coverage_model: Optional[Tuple[float, float]],
        log10_coverage: bool,
        form: str,
    ) -> None:
        """Test every summed field for every transcript and consequence."""
        per_variant = _path_sums("per_variant", coverage_model, log10_coverage, form)
        aggregated = _path_sums("aggregated", coverage_model, log10_coverage, form)
        per_variant, aggregated = per_variant["rows"], aggregated["rows"]
        assert set(per_variant) == set(aggregated)

        for group, pv_row in per_variant.items():
            for field in AGGREGATE_SUM_FIELDS:
                assert aggregated[group][field] == pytest.approx(pv_row[field]), (
                    group,
                    field,
                )


@functools.lru_cache(maxsize=None)
def _constraint_groups() -> Dict:
    """Return the globals, constraint group type, and rows of the grouped sums.

    The input has per-transcript, per-consequence sums. T1 has every consequence
    type. T2 has only unobserved variants. T3 has no observed and no expected
    variants. T4 has expected but no observed variants. T5's only observed variant
    is an LC pLoF. These describe the first (adj) frequency entry.

    Every row except T3's has a second frequency entry with one more observed and
    0.25 more expected variant than adj, so a sum that skips the second entry or
    mixes up the entries gives different values.
    """
    # (transcript, annotation, modifier, adj observed, adj expected)
    groups = [
        ("T1", "synonymous_variant", "None", 2, 3.0),
        ("T1", "missense_variant", "probably_damaging", 3, 4.0),
        ("T1", "missense_variant", "benign", 2, 2.0),
        ("T1", "stop_gained", "HC", 0, 2.5),
        ("T1", "stop_gained", "LC", 1, 0.5),
        ("T1", "splice_donor_variant", "HC", 1, 1.0),
        ("T1", "stop_gained", "None", 0, 0.7),
        ("T2", "synonymous_variant", "None", 0, 1.0),
        ("T2", "stop_gained", "HC", 0, 2.0),
        ("T3", "synonymous_variant", "None", 0, 0.0),
        ("T4", "synonymous_variant", "None", 0, 1.5),
        ("T5", "synonymous_variant", "None", 0, 1.0),
        ("T5", "stop_gained", "LC", 1, 0.5),
    ]
    ht = hl.Table.parallelize(
        [
            dict(
                gene="G1",
                transcript=t,
                canonical=True,
                annotation=a,
                modifier=m,
                mu_snp=1e-8,
                mu=1e-8,
                observed_variants=[o, o + 1 if t != "T3" else 0],
                possible_variants=10,
                predicted_proportion_observed=[
                    e / 10,
                    (e + 0.25) / 10 if t != "T3" else 0.0,
                ],
                coverage_correction=1.0,
                expected_variants=[e, e + 0.25 if t != "T3" else 0.0],
            )
            for t, a, m, o, e in groups
        ],
        hl.tstruct(
            gene=hl.tstr,
            transcript=hl.tstr,
            canonical=hl.tbool,
            annotation=hl.tstr,
            modifier=hl.tstr,
            mu_snp=hl.tfloat64,
            mu=hl.tfloat64,
            observed_variants=hl.tarray(hl.tint64),
            possible_variants=hl.tint64,
            predicted_proportion_observed=hl.tarray(hl.tfloat64),
            coverage_correction=hl.tfloat64,
            expected_variants=hl.tarray(hl.tfloat64),
        ),
    )
    ht = aggregate_by_constraint_groups(ht)
    return {
        "meta": hl.eval(ht.constraint_group_meta),
        "cg_type": ht.constraint_groups.dtype.element_type,
        "rows": {r.transcript: r for r in ht.collect()},
    }


class TestAggregateByConstraintGroups:
    """Test the aggregate_by_constraint_groups function."""

    GROUP_NAMES = ["syn", "mis", "lof_classic", "lof_hc_lc", "lof_hc"]
    """Names of the groups in the order of the ``constraint_group_meta`` global."""

    def _group(self, transcript: str, group: str) -> hl.Struct:
        """Return one constraint group of one transcript."""
        row = _constraint_groups()["rows"][transcript]
        return row.constraint_groups[self.GROUP_NAMES.index(group)]

    def test_meta(self) -> None:
        """Test the constraint group metadata global."""
        assert _constraint_groups()["meta"] == [
            {"csq_set": "syn"},
            {"csq_set": "mis"},
            {"lof": "classic"},
            {"lof": "hc_lc"},
            {"lof": "hc"},
        ]

    @pytest.mark.parametrize(
        "group, observed, expected, n_variants",
        [
            # Observed and expected are per frequency entry: (adj, second entry).
            ("syn", (2, 3), (3.0, 3.25), 1),
            ("mis", (5, 7), (6.0, 6.5), 2),
            ("lof_classic", (2, 6), (4.7, 5.7), 4),
            ("lof_hc_lc", (2, 5), (4.0, 4.75), 3),
            ("lof_hc", (1, 3), (3.5, 4.0), 2),
        ],
    )
    def test_group_sums(
        self,
        group: str,
        observed: Tuple[int, int],
        expected: Tuple[float, float],
        n_variants: int,
    ) -> None:
        """Test the observed, expected, and possible sums of each group.

        Classic LoF is by consequence only, so it includes the stop_gained with no
        LOFTEE annotation. HC and HC+LC are by LOFTEE annotation. Both frequency
        entries are summed; the second feeds the released downsampling columns.
        """
        cg = self._group("T1", group)
        assert [x.observed_variants for x in cg.oe_info] == list(observed)
        assert [x.expected_variants for x in cg.oe_info] == pytest.approx(expected)
        assert [x.predicted_proportion_observed for x in cg.oe_info] == pytest.approx(
            [e / 10 for e in expected]
        )
        assert cg.possible_variants == 10 * n_variants

    def test_oe_info_shape(self) -> None:
        """Test that the per-frequency arrays become one oe_info struct per entry."""
        cg_type = _constraint_groups()["cg_type"]
        assert set(cg_type) == {
            "mu_snp",
            "mu",
            "possible_variants",
            "coverage_correction",
            "oe_info",
        }
        assert set(cg_type["oe_info"].element_type) == {
            "observed_variants",
            "predicted_proportion_observed",
            "expected_variants",
        }
        assert len(self._group("T1", "syn").oe_info) == 2

    def test_unobserved_group_sums_to_zero(self) -> None:
        """Test that a group with only unobserved variants has 0 observed."""
        lof_hc = self._group("T2", "lof_hc")
        assert lof_hc.oe_info[0].observed_variants == 0
        assert lof_hc.oe_info[0].expected_variants == pytest.approx(2.0)

    def test_group_with_no_variants(self) -> None:
        """Test a group with no variants in the transcript.

        T2 has no missense variants, so its missense group sums no rows: possible
        is 0 and oe_info is missing.
        """
        mis = self._group("T2", "mis")
        assert mis.possible_variants == 0
        assert mis.oe_info is None

    def test_no_variants_and_filter(self) -> None:
        """Test the no_variants flag and the filter on observed or expected.

        T3 has no observed and no expected variants and is dropped. T4 has no
        observed variants but some expected, so it is kept with no_variants set.
        """
        rows = _constraint_groups()["rows"]
        assert set(rows) == {"T1", "T2", "T4", "T5"}
        assert rows["T1"].no_variants is False
        assert rows["T2"].no_variants is True
        assert rows["T4"].no_variants is True

    def test_no_variants_counts_syn_mis_and_hc_lof(self) -> None:
        """
        Test that no_variants counts only synonymous, missense, and HC pLoF variants.

        T5's only observed variant is an LC stop_gained, which is in the classic and
        HC+LC LoF groups but not in the syn, mis, or HC LoF groups, so no_variants
        is set. This matches main, where no_variants summed the syn, mis, and lof
        (HC) observed counts.
        """
        assert _constraint_groups()["rows"]["T5"].no_variants is True
