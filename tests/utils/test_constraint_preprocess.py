"""Tests for the preprocessing functions in ``gnomad_constraint.utils.constraint``."""

import inspect
from typing import Any, Dict, List, Optional, Tuple

import hail as hl
import pytest
from hail.utils.misc import new_temp_file

from gnomad_constraint.utils.constraint import (
    calculate_mu_by_downsampling,
    create_training_set,
    filter_freq_for_constraint,
    get_annotations_for_computing_mu,
    get_build_calibration_model_annotation,
    get_build_plateau_model_expr,
    get_exome_coverage_expr,
    get_exomes_observed_and_possible,
    prepare_context_ht,
    prepare_ht_for_constraint_calculations,
)

FREQ_TYPE = hl.tarray(hl.tstruct(AC=hl.tint32, AF=hl.tfloat64))

GENOMES_FREQ_META = [
    {"group": "adj"},
    {"group": "adj", "pop": "global", "downsampling": "1000"},
    {"group": "adj", "pop": "afr", "downsampling": "1000"},
    {"group": "raw"},
]
"""Genomes frequency metadata, which labels genetic ancestry groups with ``pop``."""

AN_STRATA_META = [
    {"group": "adj"},
    {"group": "adj", "sex": "XX"},
    {"group": "adj", "sex": "XY"},
]
AN_STRATA_SAMPLE_COUNT = [100, 60, 40]
"""Exome AN strata: 100 samples, 60 XX and 40 XY."""


def _locus(contig: str, pos: int) -> hl.Locus:
    """Return a GRCh38 locus."""
    return hl.Locus(contig, pos, reference_genome="GRCh38")


def _freq(ac: int, af: float) -> List[hl.Struct]:
    """
    Return frequency entries for adj and for a group with half of adj's alleles.

    The entries differ, so reading the wrong one changes the counts: a single adj
    allele is not observed in the second group.
    """
    return [hl.Struct(AC=ac, AF=af), hl.Struct(AC=ac // 2, AF=af / 2)]


class TestFilterFreqForConstraint:
    """Test the filter_freq_for_constraint function."""

    FREQ_META = [
        {"group": "adj"},
        {"group": "raw"},
        {"group": "adj", "gen_anc": "afr"},
        {"group": "adj", "gen_anc": "nfe"},
        {"group": "adj", "gen_anc": "global", "downsampling": "100"},
        {"group": "adj", "gen_anc": "afr", "downsampling": "100"},
    ]

    @pytest.mark.parametrize(
        "kwargs, expected_idx",
        [
            ({}, [0]),
            ({"gen_ancs": ["afr"]}, [0, 2]),
            ({"downsamplings": [100]}, [0, 4]),
            (
                {
                    "gen_ancs": ["afr"],
                    "downsamplings": [100],
                    "downsampling_gen_ancs": ["afr"],
                },
                [0, 2, 4, 5],
            ),
            ({"gen_ancs": ["amr"]}, [0]),
        ],
    )
    def test_keeps_requested_entries_in_order(
        self, kwargs: Dict[str, Any], expected_idx: List[int]
    ) -> None:
        """Test that adj is always kept, followed by the requested entries in order."""
        freq_expr = hl.literal(
            [hl.Struct(AC=i, AF=0.0) for i in range(len(self.FREQ_META))]
        )
        freq_expr, meta = filter_freq_for_constraint(
            freq_expr, self.FREQ_META, **kwargs
        )
        assert meta == [self.FREQ_META[i] for i in expected_idx]
        assert [x.AC for x in hl.eval(freq_expr)] == expected_idx


class TestGetAnnotationsForComputingMu:
    """Test the get_annotations_for_computing_mu function."""

    # name, locus, filters, (adj AC, global downsampling AC), mean coverage, GERP,
    # most severe consequence.
    ROWS = [
        ("kept", ("chr1", 1000), set(), (3, 1), 30, 0.0, "intron_variant"),
        ("ds_unobserved", ("chr1", 1001), set(), (3, 0), 30, 0.0, "intergenic_variant"),
        ("absent", ("chr1", 1002), None, None, 30, 0.0, "intron_variant"),
        ("chrx_nonpar", ("chrX", 10000000), set(), (3, 1), 30, 0.0, "intron_variant"),
        ("chrx_par", ("chrX", 100000), set(), (3, 1), 30, 0.0, "intron_variant"),
        ("cov_14", ("chr1", 1003), set(), (3, 1), 14, 0.0, "intron_variant"),
        ("cov_15", ("chr1", 1004), set(), (3, 1), 15, 0.0, "intron_variant"),
        ("cov_60", ("chr1", 1005), set(), (3, 1), 60, 0.0, "intron_variant"),
        ("cov_61", ("chr1", 1006), set(), (3, 1), 61, 0.0, "intron_variant"),
        ("cov_missing", ("chr1", 1007), set(), (3, 1), None, 0.0, "intron_variant"),
        ("gerp_at_lower", ("chr1", 1008), set(), (3, 1), 30, -3.9885, "intron_variant"),
        ("gerp_at_upper", ("chr1", 1009), set(), (3, 1), 30, 2.6607, "intron_variant"),
        ("gerp_inside", ("chr1", 1010), set(), (3, 1), 30, 2.66, "intron_variant"),
        ("missense", ("chr1", 1011), set(), (3, 1), 30, 0.0, "missense_variant"),
        ("filtered", ("chr1", 1012), {"AC0"}, (3, 1), 30, 0.0, "intron_variant"),
        ("ds_ac_5", ("chr1", 1013), set(), (9, 5), 30, 0.0, "intron_variant"),
        ("ds_ac_6", ("chr1", 1014), set(), (9, 6), 30, 0.0, "intron_variant"),
    ]

    @classmethod
    def _ht(cls, gen_ancs: Optional[List[str]] = None) -> hl.Table:
        """Return the sites in ``ROWS`` annotated with the mutation rate annotations."""
        rows = []
        for name, (contig, pos), filters, ac, cov, gerp, csq in cls.ROWS:
            # Entries follow GENOMES_FREQ_META: adj, global ds, afr ds, raw.
            freq = (
                None
                if ac is None
                else [
                    hl.Struct(AC=ac[0], AF=ac[0] / 1e5),
                    hl.Struct(AC=ac[1], AF=ac[1] / 2e3),
                    hl.Struct(AC=ac[1], AF=ac[1] / 2e3),
                    hl.Struct(AC=ac[0], AF=ac[0] / 1e5),
                ]
            )
            rows.append(
                dict(
                    name=name,
                    locus=_locus(contig, pos),
                    filters=filters,
                    freq=freq,
                    cov=cov,
                    gerp=gerp,
                    csq=csq,
                )
            )
        ht = hl.Table.parallelize(
            rows,
            hl.tstruct(
                name=hl.tstr,
                locus=hl.tlocus("GRCh38"),
                filters=hl.tset(hl.tstr),
                freq=FREQ_TYPE,
                cov=hl.tint32,
                gerp=hl.tfloat64,
                csq=hl.tstr,
            ),
            key="name",
        )
        expr, globals_expr = get_annotations_for_computing_mu(
            ht.locus,
            ht.filters,
            ht.freq,
            GENOMES_FREQ_META,
            ht.cov,
            ht.gerp,
            ht.csq,
            gen_ancs=gen_ancs,
        )
        return ht.annotate(**expr).annotate_globals(calculate_mu_globals=globals_expr)

    @pytest.fixture(scope="class")
    @classmethod
    def mu_rows(cls) -> Dict[str, hl.Struct]:
        """Return the annotated sites by name, collected once for the class."""
        return {r.name: r for r in cls._ht().collect()}

    @pytest.mark.parametrize(
        "name, observed, possible",
        [
            ("kept", [1, 1], 1),
            ("ds_unobserved", [1, 0], 1),
            ("chrx_nonpar", None, None),
            ("chrx_par", None, None),
            ("cov_14", None, None),
            ("cov_15", [1, 1], 1),
            ("cov_60", [1, 1], 1),
            ("cov_61", None, None),
            ("cov_missing", None, None),
            ("gerp_at_lower", None, None),
            ("gerp_at_upper", None, None),
            ("gerp_inside", [1, 1], 1),
            ("missense", None, None),
            ("filtered", None, None),
            ("ds_ac_5", [1, 1], 1),
            ("ds_ac_6", None, None),
        ],
    )
    def test_observed_and_possible(
        self,
        mu_rows: Dict[str, hl.Struct],
        name: str,
        observed: Optional[List[int]],
        possible: Optional[int],
    ) -> None:
        """Test which sites are kept for the mutation rate, and their counts.

        Sites must be autosomal (PAR excluded), have mean genome coverage in
        [15, 60], GERP strictly between the cutoffs, an intron or intergenic most
        severe consequence, and pass genome filters with AC <= 5 at the
        downsampling. Excluded sites get missing counts.
        """
        row = mu_rows[name]
        assert row.observed_variants == observed
        assert row.possible_variants == possible

    def test_site_absent_from_genomes(self, mu_rows: Dict[str, hl.Struct]) -> None:
        """Test that a site absent from the genomes is possible but not observed.

        The filtered frequency array of an absent site holds missing entries rather
        than being missing itself, so each observed count is 0.
        """
        row = mu_rows["absent"]
        assert row.genomes_freq == [None, None]
        assert row.observed_variants == [0, 0]
        assert row.possible_variants == 1

    def test_genomes_freq_is_filtered(self, mu_rows: Dict[str, hl.Struct]) -> None:
        """Test that the returned frequency array keeps adj and the downsampling."""
        row = mu_rows["ds_ac_5"]
        assert [f.AC for f in row.genomes_freq] == [9, 5]

    @pytest.mark.parametrize(
        "gen_ancs, freq_meta",
        [
            (None, GENOMES_FREQ_META[:2]),
            (["afr"], GENOMES_FREQ_META[:3]),
        ],
    )
    def test_globals(
        self, gen_ancs: Optional[List[str]], freq_meta: List[Dict[str, str]]
    ) -> None:
        """Test the globals, which always include the global downsampling."""
        ht = self._ht(gen_ancs)
        g = hl.eval(ht.calculate_mu_globals)
        assert g.freq_meta == freq_meta
        assert g.downsampling_idx == 1
        assert g.downsampling_level == 1000
        assert g.genetic_ancestry_groups == gen_ancs
        assert (g.ac_cutoff, g.min_cov, g.max_cov) == (5, 15, 60)
        assert (g.gerp_lower_cutoff, g.gerp_upper_cutoff) == (-3.9885, 2.6607)
        assert g.most_severe_consequence == ["intron_variant", "intergenic_variant"]
        row = {r.name: r for r in ht.collect()}["kept"]
        assert len(row.observed_variants) == len(freq_meta)


class TestGetExomeCoverageExpr:
    """Test the get_exome_coverage_expr function."""

    AN_PERCENT = {
        "autosome": 75,
        "autosome_boundary": 99,
        "chrx_nonpar": 50,
        "chry_nonpar": 50,
        "chrx_par": 50,
        "missing_an": None,
    }

    def _ht(
        self,
        coverage_fields: Dict[str, Any],
        strata_meta: List[Dict[str, str]] = AN_STRATA_META,
        strata_sample_count: List[int] = AN_STRATA_SAMPLE_COUNT,
    ) -> hl.Table:
        """Return sites on an autosome, chrX/chrY non-PAR, and the chrX PAR."""
        rows = [
            dict(
                name=name,
                locus=_locus(contig, pos),
                coverage=hl.Struct(exomes=hl.Struct(**coverage_fields)),
                AN=hl.Struct(exomes=an),
            )
            for name, contig, pos, an in [
                ("autosome", "chr1", 1000, 150),
                ("autosome_boundary", "chr1", 1001, 199),
                ("chrx_nonpar", "chrX", 10000000, 80),
                ("chry_nonpar", "chrY", 3000000, 20),
                ("chrx_par", "chrX", 100000, 100),
                ("missing_an", "chr1", 1002, None),
            ]
        ]
        ht = hl.Table.parallelize(
            rows,
            hl.tstruct(
                name=hl.tstr,
                locus=hl.tlocus("GRCh38"),
                coverage=hl.tstruct(
                    exomes=hl.tstruct(**{k: hl.tint32 for k in coverage_fields})
                ),
                AN=hl.tstruct(exomes=hl.tint32),
            ),
            key="name",
        )
        return ht.annotate_globals(
            an_globals=hl.struct(
                exomes=hl.struct(
                    strata_meta=strata_meta,
                    strata_sample_count=strata_sample_count,
                )
            )
        )

    def _coverage(self, ht: hl.Table, metric: str) -> Dict[str, Optional[int]]:
        """Return the coverage expression's value for each site, by site name."""
        ht = ht.annotate(cov=get_exome_coverage_expr(ht, metric))
        return {r.name: r.cov for r in ht.collect()}

    def test_an_percent(self) -> None:
        """Test AN as a percent of the alleles possible on each chromosome.

        The denominator is 2 * all samples on autosomes and in the PAR,
        2 * XX + XY samples on chrX non-PAR, and XY samples on chrY non-PAR. The
        result is truncated to an integer.
        """
        cov = self._coverage(self._ht({"median_approx": 30}), "AN_percent")
        assert cov == self.AN_PERCENT

    def test_an_percent_strata_order(self) -> None:
        """
        Test that the AN strata are looked up by their metadata, not their position.

        Regression test: the adj stratum was assumed to be first.
        """
        ht = self._ht(
            {"median_approx": 30},
            strata_meta=AN_STRATA_META[1:] + AN_STRATA_META[:1],
            strata_sample_count=AN_STRATA_SAMPLE_COUNT[1:] + AN_STRATA_SAMPLE_COUNT[:1],
        )
        assert self._coverage(ht, "AN_percent") == self.AN_PERCENT

    def test_an_percent_missing_sex_stratum(self) -> None:
        """
        Test that an AN Table without the XX or XY stratum raises an error.

        Regression test: the missing stratum's index was missing, so every chrX and
        chrY non-PAR site got missing coverage, and was later dropped, with no error.
        """
        ht = self._ht(
            {"median_approx": 30},
            strata_meta=AN_STRATA_META[:2],
            strata_sample_count=AN_STRATA_SAMPLE_COUNT[:2],
        )
        with pytest.raises(ValueError, match="XY"):
            get_exome_coverage_expr(ht, "AN_percent")

    def test_an(self) -> None:
        """Test that the AN metric is the exome allele number."""
        cov = self._coverage(self._ht({"median_approx": 30}), "AN")
        assert cov["autosome"] == 150
        assert cov["missing_an"] is None

    def test_median(self) -> None:
        """Test that the median metric is the approximate median depth.

        ``prepare_context_ht`` keeps only ``median_approx``, so there is no exact
        median to fall back to.
        """
        cov = self._coverage(self._ht({"median_approx": 30}), "median")
        assert cov["autosome"] == 30

    def test_invalid_metric(self) -> None:
        """Test that an unknown coverage metric raises an error."""
        with pytest.raises(ValueError, match="Exome coverage metric must be one of"):
            get_exome_coverage_expr(self._ht({"median": 20}), "mean")


class TestGetExomesObservedAndPossible:
    """Test the get_exomes_observed_and_possible function."""

    FREQ_META = [{"group": "adj"}, {"group": "adj", "gen_anc": "afr"}]

    def _ht(self, **kwargs: Any) -> hl.Table:
        """
        Return sites covering each observed/possible case, with obs/pos annotated.

        :param kwargs: Extra arguments for ``get_exomes_observed_and_possible``.
        :return: Table with the annotations and an ``obs_pos_globals`` global.
        """
        rows = [
            # name, group, filters, freq, coverage
            ("observed", "g1", set(), _freq(1, 1e-5), 30),
            ("absent", "g1", None, None, 30),
            ("filtered", "g2", {"AC0"}, _freq(0, 0.0), 30),
            ("absent2", "g2", None, None, 30),
            ("common", "g3", set(), _freq(500, 0.2), 30),
            ("no_coverage", "g4", None, None, None),
            ("filtered_rare", "g5", {"AS_VQSR"}, _freq(3, 1e-5), 30),
            ("filtered_common", "g5", {"InbreedingCoeff"}, _freq(500, 0.2), 30),
            # Rare overall but above max_af in the afr group, and the reverse.
            ("rare_overall", "g6", set(), [_freq(1, 1e-5)[0], _freq(1, 0.002)[0]], 30),
            (
                "common_overall",
                "g7",
                set(),
                [_freq(500, 0.2)[0], _freq(1, 5e-4)[0]],
                30,
            ),
        ]
        ht = hl.Table.parallelize(
            [
                dict(name=n, grp=g, filters=f, freq=fr, coverage=c)
                for n, g, f, fr, c in rows
            ],
            hl.tstruct(
                name=hl.tstr,
                grp=hl.tstr,
                filters=hl.tset(hl.tstr),
                freq=FREQ_TYPE,
                coverage=hl.tint32,
            ),
            key="name",
        )
        expr, globals_expr = get_exomes_observed_and_possible(
            ht.filters, ht.freq, self.FREQ_META, ht.coverage, gen_ancs=["afr"], **kwargs
        )
        return ht.annotate(**expr).annotate_globals(obs_pos_globals=globals_expr)

    @pytest.mark.parametrize(
        "name, observed, possible",
        [
            ("observed", [1, 0], 1),
            ("absent", [0, 0], 1),
            ("filtered", [0, 0], 1),
            ("common", [0, 0], 0),
            ("no_coverage", None, None),
            ("filtered_rare", [0, 0], 1),
            ("filtered_common", [0, 0], 0),
            ("rare_overall", [1, 1], 1),
            ("common_overall", [0, 0], 0),
        ],
    )
    def test_per_variant_counts(
        self, name: str, observed: Optional[List[int]], possible: Optional[int]
    ) -> None:
        """
        Test observed and possible counts for each kind of site.

        A filtered variant is never observed, and counts as possible only if it is
        rare, like a PASS variant. Regression test: a filtered variant above
        ``max_af`` counted as possible, while a PASS variant at the same AF didn't.

        Whether a variant is rare comes from the full dataset's adj AF, for every
        frequency group. Regression test: each group's own AF was compared with
        ``max_af``, so a small group could never observe a variant (one allele in a
        10-person downsampling is an AF of 0.05), and a variant common overall
        counted as observed in a group where it looked rare.
        """
        row = {r.name: r for r in self._ht().collect()}[name]
        assert row.observed_variants == observed
        assert row.possible_variants == possible

    def test_unobserved_group_sums_to_zero(self) -> None:
        """Test that a group with no observed variants sums to 0, not missing.

        Regression test for gnomad_production#2294: unobserved possible variants
        used to get a missing observed count, so a group with no observed
        variants summed to missing.
        """
        ht = self._ht()
        ht = ht.group_by("grp").aggregate(
            obs=hl.agg.array_sum(ht.observed_variants),
            pos=hl.agg.sum(ht.possible_variants),
        )
        sums = {r.grp: (r.obs, r.pos) for r in ht.collect()}
        assert sums["g1"] == ([1, 0], 2)
        assert sums["g2"] == ([0, 0], 2)
        assert sums["g3"] == ([0, 0], 0)
        assert sums["g5"] == ([0, 0], 1)

    def test_no_max_af(self) -> None:
        """
        Test that ``max_af=None`` counts variants at any frequency.

        A common PASS variant is observed in every group where its AC is above 0 and
        is possible, and a common filtered variant is possible but not observed.
        Regression test: ``max_af=None`` had a branch in the rarity check, but
        building the globals failed, because ``hl.struct(max_af=None)`` can't infer a
        type. The globals now record a missing ``max_af``.
        """
        ht = self._ht(max_af=None)
        assert ht.obs_pos_globals.max_af.dtype == hl.tfloat64
        assert hl.eval(ht.obs_pos_globals.max_af) is None
        rows = {
            r.name: (r.observed_variants, r.possible_variants) for r in ht.collect()
        }
        assert rows == {
            "observed": ([1, 0], 1),
            "absent": ([0, 0], 1),
            "filtered": ([0, 0], 1),
            "absent2": ([0, 0], 1),
            "common": ([1, 1], 1),
            "no_coverage": (None, None),
            "filtered_rare": ([0, 0], 1),
            "filtered_common": ([0, 0], 1),
            "rare_overall": ([1, 1], 1),
            "common_overall": ([1, 1], 1),
        }

    DS_FREQ_META = [
        {"group": "adj"},
        {"group": "adj", "gen_anc": "afr"},
        {"group": "adj", "gen_anc": "global", "downsampling": "10"},
        {"group": "adj", "gen_anc": "afr", "downsampling": "10"},
        {"group": "adj", "gen_anc": "global", "downsampling": "100"},
    ]
    """Exomes frequency metadata with downsamplings."""

    @pytest.mark.parametrize(
        "include_downsamplings, kept_idx, downsamplings",
        [(False, [0, 1], None), (True, [0, 1, 2, 4, 3], [10, 100])],
    )
    def test_include_downsamplings(
        self,
        include_downsamplings: bool,
        kept_idx: List[int],
        downsamplings: Optional[List[int]],
    ) -> None:
        """Test that the downsamplings are counted only when requested.

        The kept entries are adj, the requested genetic ancestry groups, then the
        downsamplings of the global group followed by those of each requested group.
        The site is observed in every other frequency entry, so the counts show
        which entries were kept.
        """
        ac = [1, 0, 1, 0, 1]
        ht = hl.Table.parallelize(
            [
                dict(
                    filters=set(),
                    freq=[hl.Struct(AC=x, AF=x / 1e5) for x in ac],
                    coverage=30,
                )
            ],
            hl.tstruct(filters=hl.tset(hl.tstr), freq=FREQ_TYPE, coverage=hl.tint32),
        )
        expr, globals_expr = get_exomes_observed_and_possible(
            ht.filters,
            ht.freq,
            self.DS_FREQ_META,
            ht.coverage,
            gen_ancs=["afr"],
            include_downsamplings=include_downsamplings,
        )
        g = hl.eval(globals_expr)
        assert g.exomes_freq_meta == [self.DS_FREQ_META[i] for i in kept_idx]
        assert g.downsamplings == downsamplings
        assert ht.annotate(**expr).collect()[0].observed_variants == [
            ac[i] for i in kept_idx
        ]


class TestGetBuildCalibrationModelAnnotation:
    """Test the get_build_calibration_model_annotation function."""

    CSQ_TYPE = hl.tstruct(
        transcript_id=hl.tstr,
        most_severe_consequence=hl.tstr,
        canonical=hl.tint32,
        mane_select=hl.tstr,
    )

    # name, (transcript ID, most severe consequence, canonical, MANE Select),
    # exome coverage (AN percent; the default high coverage cutoff is 90), CpG.
    ROWS = [
        ("mane_syn_high", ("ENST1", "synonymous_variant", 1, "NM_1"), 95, False),
        ("mane_syn_high_cpg", ("ENST1", "synonymous_variant", 1, "NM_1"), 95, True),
        ("mane_syn_low_cpg", ("ENST1", "synonymous_variant", 1, "NM_1"), 50, True),
        ("canonical_syn", ("ENST2", "synonymous_variant", 1, None), 95, False),
        ("mane_missense", ("ENST1", "missense_variant", 1, "NM_1"), 95, False),
        ("refseq_syn", ("NM_1", "synonymous_variant", 1, "NM_1"), 95, False),
        ("mane_syn_zero_cov", ("ENST1", "synonymous_variant", 1, "NM_1"), 0, False),
        ("mane_syn_cov_100", ("ENST1", "synonymous_variant", 1, "NM_1"), 100, False),
        ("no_csqs", None, 95, False),
    ]

    def _build_models(self, **kwargs: Any) -> Dict[str, Optional[hl.Struct]]:
        """Return the build model annotation for each site in ``ROWS``, by name."""
        rows = [
            dict(
                name=name,
                csqs=(
                    []
                    if csq is None
                    else [
                        hl.Struct(
                            transcript_id=csq[0],
                            most_severe_consequence=csq[1],
                            canonical=csq[2],
                            mane_select=csq[3],
                        )
                    ]
                ),
                cov=cov,
                cpg=cpg,
            )
            for name, csq, cov, cpg in self.ROWS
        ]
        ht = hl.Table.parallelize(
            rows,
            hl.tstruct(
                name=hl.tstr,
                csqs=hl.tarray(self.CSQ_TYPE),
                cov=hl.tint32,
                cpg=hl.tbool,
            ),
            key="name",
        )
        ht = ht.annotate(
            build_model=get_build_calibration_model_annotation(
                ht.cov, ht.csqs, ht.cpg, hl.literal("autosome_or_par"), **kwargs
            )
        )
        return {r.name: r.build_model for r in ht.collect()}

    def test_mane_select(self) -> None:
        """Test model groups when filtering to MANE Select synonymous variants.

        Only Ensembl MANE Select synonymous variants get a group. CpG is kept only
        in the high coverage model, where a CpG site keeps ``cpg=True``, and
        coverage 0 is in neither model.
        """
        bm = self._build_models()
        assert bm["mane_syn_high"] == hl.Struct(
            high_or_low_coverage="high",
            model_group=hl.Struct(cpg=False, genomic_region="autosome_or_par"),
        )
        assert bm["mane_syn_high_cpg"] == hl.Struct(
            high_or_low_coverage="high",
            model_group=hl.Struct(cpg=True, genomic_region="autosome_or_par"),
        )
        assert bm["mane_syn_low_cpg"] == hl.Struct(
            high_or_low_coverage="low",
            model_group=hl.Struct(cpg=None, genomic_region="autosome_or_par"),
        )
        assert bm["mane_syn_cov_100"].high_or_low_coverage == "high"
        for name in [
            "canonical_syn",
            "mane_missense",
            "refseq_syn",
            "mane_syn_zero_cov",
            "no_csqs",
        ]:
            assert bm[name] is None, name

    def test_canonical(self) -> None:
        """Test that canonical mode keeps canonical transcripts without MANE Select."""
        bm = self._build_models(synonymous_transcript_filter_field="canonical")
        assert bm["canonical_syn"].high_or_low_coverage == "high"
        assert bm["mane_syn_high"].high_or_low_coverage == "high"
        assert bm["mane_missense"] is None

    def test_skip_coverage_model(self) -> None:
        """Test that low coverage sites get no group without a coverage model."""
        bm = self._build_models(skip_coverage_model=True)
        assert bm["mane_syn_high"].high_or_low_coverage == "high"
        assert bm["mane_syn_low_cpg"] is None

    def test_coverage_cutoffs(self) -> None:
        """Test the low and upper coverage cutoffs."""
        bm = self._build_models(low_cov_cutoff=50, upper_cov_cutoff=97)
        assert bm["mane_syn_low_cpg"] is None
        assert bm["mane_syn_cov_100"] is None
        assert bm["mane_syn_high"].high_or_low_coverage == "high"

    def test_invalid_filter_field(self) -> None:
        """Test that an unknown transcript filter field raises an error."""
        csqs = hl.empty_array(self.CSQ_TYPE)
        with pytest.raises(ValueError, match="must be either 'canonical' or"):
            get_build_calibration_model_annotation(
                hl.int32(50),
                csqs,
                hl.bool(False),
                hl.literal("autosome_or_par"),
                synonymous_transcript_filter_field="ensembl",
            )


class TestGetBuildPlateauModelExpr:
    """Test the get_build_plateau_model_expr function."""

    BUILD_MODEL = hl.Struct(
        high_or_low_coverage="high",
        model_group=hl.Struct(cpg=True, genomic_region="chrx_nonpar"),
    )

    @pytest.mark.parametrize(
        "form, model_group",
        [
            ("linear", hl.Struct(cpg=True, genomic_region="chrx_nonpar")),
            ("exponential", hl.Struct(genomic_region="chrx_nonpar")),
        ],
    )
    def test_model_group(self, form: str, model_group: hl.Struct) -> None:
        """Test that the exponential models are grouped by region alone."""
        build_model = hl.eval(
            get_build_plateau_model_expr(hl.literal(self.BUILD_MODEL), form)
        )
        assert build_model == self.BUILD_MODEL.annotate(model_group=model_group)

    def test_invalid_form(self) -> None:
        """Test that an unknown plateau model form raises an error."""
        with pytest.raises(ValueError, match="plateau_model_form"):
            get_build_plateau_model_expr(hl.literal(self.BUILD_MODEL), "quadratic")


class TestCreateTrainingSet:
    """Test the create_training_set function."""

    BUILD_MODEL_TYPE = hl.tstruct(
        high_or_low_coverage=hl.tstr,
        model_group=hl.tstruct(cpg=hl.tbool, genomic_region=hl.tstr),
    )

    MU_SNP = {2: 1e-7, 1: 5e-8}
    """Mutation rate of ACG C>T at each methylation level in the fixture."""

    def _ht(self) -> hl.Table:
        """
        Return preprocessed ACG C>T sites with build model groups.

        Sites a, b, and c share a group. Every other site differs from them in one
        grouping field: coverage, methylation level, or genomic region.
        """

        def _build_model(coverage: str, region: str = "autosome_or_par") -> hl.Struct:
            return hl.Struct(
                high_or_low_coverage=coverage,
                model_group=hl.Struct(
                    cpg=True if coverage == "high" else None, genomic_region=region
                ),
            )

        high, low = _build_model("high"), _build_model("low")
        # name, build model, coverage, methylation level, genomic region, observed,
        # possible.
        sites = [
            ("a", high, 50, 2, "autosome_or_par", [1, 0], 1),
            ("b", high, 50, 2, "autosome_or_par", [0, 0], 1),
            ("c", high, 50, 2, "autosome_or_par", [1, 1], 1),
            ("d", low, 20, 2, "autosome_or_par", [1, 1], 1),
            ("methylation_1", high, 50, 1, "autosome_or_par", [1, 0], 1),
            (
                "chrx_nonpar",
                _build_model("high", "chrx_nonpar"),
                50,
                2,
                "chrx_nonpar",
                [1, 1],
                1,
            ),
            ("no_build_model", None, 50, 2, "autosome_or_par", [1, 1], 1),
            # Alone in its coverage, so it would make a group of its own.
            ("not_possible", high, 60, 2, "autosome_or_par", [0, 0], 0),
        ]
        rows = [
            dict(
                name=name,
                context="ACG",
                ref="C",
                alt="T",
                methylation_level=methylation_level,
                cpg=True,
                transition=True,
                mutation_type="CpG",
                mutation_type_model="CpG",
                genomic_region=region,
                exomes_coverage=cov,
                calibrate_mu=hl.Struct(
                    observed_variants=obs, possible_variants=pos, build_model=bm
                ),
            )
            for name, bm, cov, methylation_level, region, obs, pos in sites
        ]
        return hl.Table.parallelize(
            rows,
            hl.tstruct(
                name=hl.tstr,
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                cpg=hl.tbool,
                transition=hl.tbool,
                mutation_type=hl.tstr,
                mutation_type_model=hl.tstr,
                genomic_region=hl.tstr,
                exomes_coverage=hl.tint32,
                calibrate_mu=hl.tstruct(
                    observed_variants=hl.tarray(hl.tint32),
                    possible_variants=hl.tint32,
                    build_model=self.BUILD_MODEL_TYPE,
                ),
            ),
            key="name",
        )

    def _mutation_ht(self) -> hl.Table:
        """Return a mutation rate Table for ACG C>T at methylation levels 1 and 2."""
        return hl.Table.parallelize(
            [
                dict(context="ACG", ref="C", alt="T", methylation_level=m, mu_snp=mu)
                for m, mu in self.MU_SNP.items()
            ],
            hl.tstruct(
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                mu_snp=hl.tfloat64,
            ),
            key=["context", "ref", "alt", "methylation_level"],
        )

    def test_counts_by_group(self) -> None:
        """
        Test that counts are summed per group, and each group gets its mutation rate.

        Groups are by genomic region, methylation level, coverage model, and
        coverage. The mutation rate depends only on the substitution and methylation
        level, so the chrX non-PAR group gets the same one as the autosomal group.

        Sites without a build model group or with no possible variants are dropped.
        Regression test for the second: the not-possible site is alone at coverage
        60, so without the ``possible_variants > 0`` filter that group would appear
        with nothing in it.
        """
        ht = create_training_set(self._ht(), self._mutation_ht(), partition_hint=1)
        rows = {
            (
                r.genomic_region,
                r.methylation_level,
                r.build_model.high_or_low_coverage,
                r.exomes_coverage,
            ): (r.observed_variants, r.possible_variants, r.mu_snp)
            for r in ht.collect()
        }
        assert rows == {
            ("autosome_or_par", 2, "high", 50): ([2, 1], 3, pytest.approx(1e-7)),
            ("autosome_or_par", 2, "low", 20): ([1, 1], 1, pytest.approx(1e-7)),
            ("autosome_or_par", 1, "high", 50): ([1, 0], 1, pytest.approx(5e-8)),
            ("chrx_nonpar", 2, "high", 50): ([1, 1], 1, pytest.approx(1e-7)),
        }


class TestCalculateMuByDownsampling:
    """Test the calculate_mu_by_downsampling function."""

    def _ht(self, extra_sites: Tuple = ()) -> hl.Table:
        """Return sites in two substitution groups with per-group observed counts."""
        # context, ref, alt, observed (adj, downsampling), possible.
        sites = [
            ("ACG", "C", "T", [1, 1], 1),
            ("ACG", "C", "T", [1, 0], 1),
            ("ACG", "C", "T", [0, 0], 1),
            ("ACG", "C", "T", [0, 0], 1),
            ("ACA", "C", "A", [1, 0], 1),
            ("ACA", "C", "A", [0, 0], 1),
            ("ACA", "C", "A", None, None),
            *extra_sites,
        ]
        rows = [
            dict(
                idx=i,
                context=c,
                ref=r,
                alt=a,
                methylation_level=0,
                compute_mu=hl.Struct(observed_variants=obs, possible_variants=pos),
            )
            for i, (c, r, a, obs, pos) in enumerate(sites)
        ]
        ht = hl.Table.parallelize(
            rows,
            hl.tstruct(
                idx=hl.tint32,
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                compute_mu=hl.tstruct(
                    observed_variants=hl.tarray(hl.tint32),
                    possible_variants=hl.tint32,
                ),
            ),
            key="idx",
        )
        return ht.annotate_globals(calculate_mu_globals=hl.struct(downsampling_idx=1))

    def test_mutation_rate(self) -> None:
        """Test the proportion observed and mutation rate formula.

        There are 6 possible variants, so 2 bases. Summed observed counts are
        [3, 1], giving correction factors of 1.2e-8 / ([3, 1] / 2). ``mu_snp`` is
        the mutation rate at the downsampling index.
        """
        ht = calculate_mu_by_downsampling(self._ht())
        rows = {(r.context, r.ref, r.alt): r for r in ht.collect()}
        cpg, tv = rows[("ACG", "C", "T")], rows[("ACA", "C", "A")]
        correction = [1.2e-8 / (3 / 2), 1.2e-8 / (1 / 2)]

        assert cpg.possible_variants == 4 and cpg.observed_variants == [2, 1]
        assert cpg.proportion_observed == pytest.approx([0.5, 0.25])
        assert cpg.mu == pytest.approx([correction[0] * 0.5, correction[1] * 0.25])
        assert cpg.mu_snp == pytest.approx(correction[1] * 0.25)

        assert tv.possible_variants == 2 and tv.observed_variants == [1, 0]
        assert tv.mu == pytest.approx([correction[0] * 0.5, 0.0])
        assert tv.mu_snp == pytest.approx(0.0)

    def test_substitution_without_mutation_rate_sites(self) -> None:
        """Test that a substitution with no mutation rate sites gets no row.

        Only sites with ``compute_mu`` counts are summed. Grouping every site gave
        such a substitution a row with no possible variants and a missing mutation
        rate; either way, looking it up later fails with "Missing mu".
        """
        # A transversion with no site in the mutation rate site set.
        ht = self._ht(extra_sites=[("AAA", "A", "C", None, None)])
        rows = calculate_mu_by_downsampling(ht).collect()
        assert {(r.context, r.ref, r.alt) for r in rows} == {
            ("ACG", "C", "T"),
            ("ACA", "C", "A"),
        }

    def test_mutation_type(self) -> None:
        """Test that mutation type annotations are added."""
        ht = calculate_mu_by_downsampling(self._ht())
        rows = {(r.context, r.ref, r.alt): r for r in ht.collect()}
        assert rows[("ACG", "C", "T")].mutation_type == "CpG"
        assert rows[("ACG", "C", "T")].cpg
        assert rows[("ACA", "C", "A")].mutation_type == "transversion"
        assert not rows[("ACA", "C", "A")].transition


CSQ_TYPE = hl.tstruct(
    transcript_id=hl.tstr,
    gene_id=hl.tstr,
    gene_symbol=hl.tstr,
    biotype=hl.tstr,
    consequence_terms=hl.tarray(hl.tstr),
    mane_select=hl.tstr,
    canonical=hl.tint32,
    lof=hl.tstr,
    lof_filter=hl.tstr,
    lof_flags=hl.tstr,
    lof_info=hl.tstr,
)
"""VEP transcript consequence fields used by prepare_context_ht."""

# name, locus, heptamer context, consequence, LOFTEE (lof, lof_filter, lof_info),
# exomes AF (missing when absent from the exomes), exomes filters.
CONTEXT_SITES = [
    ("syn_cpg", ("chr1", 1000), "AAACGAA", "synonymous_variant", None, 1e-5, set()),
    (
        "lof_end_trunc",
        ("chr1", 2000),
        "AAACAAA",
        "stop_gained",
        ("HC", None, "GERP_DIST:-5.0,50_BP_RULE:FAIL"),
        None,
        None,
    ),
    (
        "lof_hc",
        ("chr1", 3000),
        "AAACAAA",
        "stop_gained",
        ("HC", None, "GERP_DIST:5.0,50_BP_RULE:PASS"),
        0.0,
        {"AC0"},
    ),
    (
        "lof_lc_end_trunc",
        ("chr1", 4000),
        "AAACAAA",
        "stop_gained",
        ("LC", "END_TRUNC", "GERP_DIST:5.0,50_BP_RULE:PASS"),
        None,
        None,
    ),
    # Exome AN 120, so 60% of samples: between the build and apply model cutoffs
    # used by TestPrepareHtForConstraintCalculations.
    ("syn_mid_cov", ("chr1", 5000), "AAACGAA", "synonymous_variant", None, 5e-3, set()),
    # Exome AN 100, so 50% of samples. Absent from the exomes.
    ("syn_low_cov", ("chr1", 8000), "AAACAAA", "synonymous_variant", None, None, None),
    # Exome AN 0, so 0% of samples: below every coverage model. Absent from the
    # exomes.
    ("syn_no_cov", ("chr1", 7000), "AAACAAA", "synonymous_variant", None, None, None),
    # Reaches the mutation rate sites: autosomal intron variant absent from genomes.
    ("intron_mu", ("chr1", 6000), "AAACAAA", "intron_variant", None, None, None),
    ("chrx_nonpar", ("chrX", 10000000), "AAACAAA", "intron_variant", None, 0.3, set()),
    ("chrx_par", ("chrX", 100000), "AAACAAA", "intron_variant", None, 0.7, set()),
    ("chry_nonpar", ("chrY", 3000000), "AAACAAA", "intron_variant", None, None, None),
    ("chry_par", ("chrY", 100000), "AAACAAA", "intron_variant", None, None, None),
]

EXOMES_AN = {"syn_mid_cov": 120, "syn_low_cov": 100, "syn_no_cov": 0}
"""Exome adj AN of sites that don't have the default of 150."""


def _context_inputs() -> Dict[str, Any]:
    """Return the context Table and the resource Tables prepare_context_ht joins."""
    loci = {name: _locus(*locus) for name, locus, *_ in CONTEXT_SITES}

    def _csq(csq: str, lof: Optional[tuple]) -> hl.Struct:
        lof = lof or (None, None, None)
        return hl.Struct(
            transcript_id="ENST1",
            gene_id="ENSG1",
            gene_symbol="G1",
            biotype="protein_coding",
            consequence_terms=[csq],
            mane_select="NM_1",
            canonical=1,
            lof=lof[0],
            lof_filter=lof[1],
            lof_flags=None,
            lof_info=lof[2],
        )

    context_ht = hl.Table.parallelize(
        [
            dict(
                locus=loci[name],
                alleles=["C", "T"],
                context=context,
                was_split=False,
                vep=hl.Struct(
                    most_severe_consequence=csq,
                    transcript_consequences=[_csq(csq, lof)],
                ),
            )
            for name, _, context, csq, lof, *_ in CONTEXT_SITES
        ],
        hl.tstruct(
            locus=hl.tlocus("GRCh38"),
            alleles=hl.tarray(hl.tstr),
            context=hl.tstr,
            was_split=hl.tbool,
            vep=hl.tstruct(
                most_severe_consequence=hl.tstr,
                transcript_consequences=hl.tarray(CSQ_TYPE),
            ),
        ),
        key=["locus", "alleles"],
    )

    def _locus_ht(
        field_values: Dict[str, Any], dtypes: Dict[str, hl.HailType]
    ) -> hl.Table:
        return hl.Table.parallelize(
            [dict(locus=loci[n], **field_values[n]) for n in field_values],
            hl.tstruct(locus=hl.tlocus("GRCh38"), **dtypes),
            key="locus",
        )

    def _coverage_ht(mean: int) -> hl.Table:
        return _locus_ht(
            {n: dict(mean=mean, median_approx=mean) for n in loci},
            dict(mean=hl.tint32, median_approx=hl.tint32),
        )

    def _an_ht(an: int, site_an: Optional[Dict[str, int]] = None) -> hl.Table:
        # One AN per stratum in AN_STRATA_META: adj, then XX and XY splitting it
        # 60/40, so reading a sex stratum instead of adj changes the AN.
        site_an = site_an or {}
        ans = {n: site_an.get(n, an) for n in loci}
        ht = _locus_ht(
            {n: dict(AN=[a, a * 3 // 5, a - a * 3 // 5]) for n, a in ans.items()},
            dict(AN=hl.tarray(hl.tint32)),
        )
        return ht.annotate_globals(
            strata_meta=AN_STRATA_META, strata_sample_count=AN_STRATA_SAMPLE_COUNT
        )

    exomes = {name: (af, filters) for name, _, _, _, _, af, filters in CONTEXT_SITES}
    # Entries follow the exomes freq_meta: adj, then raw with two more alleles, so
    # reading raw instead of adj changes the SFS bin and the kept frequency.
    exomes_freq_ht = hl.Table.parallelize(
        [
            dict(
                locus=loci[name],
                alleles=["C", "T"],
                freq=[
                    hl.Struct(AC=int(af * 1e5), AF=af),
                    hl.Struct(AC=int(af * 1e5) + 2, AF=af + 1e-3),
                ],
                filters=filters,
            )
            for name, (af, filters) in exomes.items()
            if af is not None
        ],
        hl.tstruct(
            locus=hl.tlocus("GRCh38"),
            alleles=hl.tarray(hl.tstr),
            freq=FREQ_TYPE,
            filters=hl.tset(hl.tstr),
        ),
        key=["locus", "alleles"],
    ).annotate_globals(freq_meta=[{"group": "adj"}, {"group": "raw"}])
    # Entries follow GENOMES_FREQ_META: adj, global ds, afr ds, raw.
    genomes_freq_ht = hl.Table.parallelize(
        [
            dict(
                locus=loci["syn_cpg"],
                alleles=["C", "T"],
                freq=[
                    hl.Struct(AC=2, AF=1e-4),
                    hl.Struct(AC=1, AF=5e-4),
                    hl.Struct(AC=0, AF=0.0),
                    hl.Struct(AC=3, AF=1.5e-4),
                ],
                filters=set(),
            )
        ],
        exomes_freq_ht.row.dtype,
        key=["locus", "alleles"],
    ).annotate_globals(freq_meta=GENOMES_FREQ_META)

    adj_r = {
        n: dict(adj_r={"ACG": 0.9, "ACA": 1.1}) for n in loci if "chr1" in str(loci[n])
    }
    return dict(
        ht=context_ht,
        coverage_hts={"exomes": _coverage_ht(50), "genomes": _coverage_ht(30)},
        an_hts={"exomes": _an_ht(150, EXOMES_AN), "genomes": _an_ht(100)},
        freq_hts={
            "exomes": exomes_freq_ht.select("freq"),
            "genomes": genomes_freq_ht.select("freq"),
        },
        filter_hts={
            "exomes": exomes_freq_ht.select("filters"),
            "genomes": genomes_freq_ht.select("filters"),
        },
        methylation_ht=_locus_ht(
            {n: dict(methylation_level=10) for n in loci},
            dict(methylation_level=hl.tint32),
        ),
        gerp_ht=_locus_ht({n: dict(S=0.5) for n in loci}, dict(S=hl.tfloat64)),
        adj_r_ht=_locus_ht(adj_r, dict(adj_r=hl.tdict(hl.tstr, hl.tfloat64))),
        syn_adj_r_ht=_locus_ht(
            {n: dict(adj_r={"ACG": 0.8, "ACA": 1.0}) for n in adj_r},
            dict(adj_r=hl.tdict(hl.tstr, hl.tfloat64)),
        ),
    )


@pytest.fixture(scope="module")
def annotated_context_ht() -> hl.Table:
    """Return the output of prepare_context_ht, checkpointed once for the module."""
    ht = prepare_context_ht(**_context_inputs())
    return ht.checkpoint(new_temp_file("prepare_context_ht", "ht"))


def _rows_by_site(ht: hl.Table) -> Dict[str, hl.Struct]:
    """Return the rows of a Table keyed by locus, by ``CONTEXT_SITES`` name."""
    names = {_locus(*locus): name for name, locus, *_ in CONTEXT_SITES}
    return {names[r.locus]: r for r in ht.collect()}


class TestPrepareContextHt:
    """Test the prepare_context_ht function."""

    @pytest.fixture(scope="class")
    @classmethod
    def context_rows(cls, annotated_context_ht: hl.Table) -> Dict[str, hl.Struct]:
        """Return the annotated context rows by site name."""
        return _rows_by_site(annotated_context_ht)

    def test_genomic_region(self, context_rows: Dict[str, hl.Struct]) -> None:
        """Test the genomic region labels, with the chrX and chrY PARs as autosome_or_par.

        A chrY PAR site gets the same label as its chrX copy. This pins the current
        behavior; whether chrY PAR sites should be counted at all is still open.
        """
        rows = context_rows
        assert {n: r.genomic_region for n, r in rows.items()} == {
            "syn_cpg": "autosome_or_par",
            "lof_end_trunc": "autosome_or_par",
            "lof_hc": "autosome_or_par",
            "lof_lc_end_trunc": "autosome_or_par",
            "syn_mid_cov": "autosome_or_par",
            "syn_low_cov": "autosome_or_par",
            "syn_no_cov": "autosome_or_par",
            "intron_mu": "autosome_or_par",
            "chrx_nonpar": "chrx_nonpar",
            "chrx_par": "autosome_or_par",
            "chry_nonpar": "chry_nonpar",
            "chry_par": "autosome_or_par",
        }

    def test_sfs_bin(self, context_rows: Dict[str, hl.Struct]) -> None:
        """Test the SFS bin from the exomes adj AF.

        A site absent from the exomes and an AF of 0 are both bin 0, and an AF
        above the last cutoff (0.5) has no bin. The raw AF is higher, so binning it
        instead would move syn_cpg, lof_hc, and syn_mid_cov to other bins.
        """
        rows = context_rows
        assert {n: r.sfs_bin for n, r in rows.items()} == {
            "syn_cpg": 4,
            "lof_end_trunc": 0,
            "lof_hc": 0,
            "lof_lc_end_trunc": 0,
            "syn_mid_cov": 7,
            "syn_low_cov": 0,
            "syn_no_cov": 0,
            "intron_mu": 0,
            "chrx_nonpar": 8,
            "chrx_par": None,
            "chry_nonpar": 0,
            "chry_par": 0,
        }

    def test_adj_r(self, context_rows: Dict[str, hl.Struct]) -> None:
        """Test that adj_r and syn_adj_r are looked up by locus and trimer context."""
        rows = context_rows
        assert rows["syn_cpg"].context == "ACG"
        assert rows["syn_cpg"].adj_r == pytest.approx(0.9)
        assert rows["syn_cpg"].syn_adj_r == pytest.approx(0.8)
        assert rows["lof_hc"].adj_r == pytest.approx(1.1)
        assert rows["chrx_nonpar"].adj_r is None

    def test_loftee_end_trunc(self, context_rows: Dict[str, hl.Struct]) -> None:
        """Test the END_TRUNC fix in both directions.

        HC LoF at an unconstrained end truncation becomes LC, and LC LoF whose only
        filter is END_TRUNC, at a constrained end truncation, becomes HC.
        """
        rows = context_rows
        assert rows["lof_end_trunc"].vep.transcript_consequences[0].lof == "LC"
        assert rows["lof_hc"].vep.transcript_consequences[0].lof == "HC"
        assert rows["lof_lc_end_trunc"].vep.transcript_consequences[0].lof == "HC"

    def test_coverage_and_an(self, context_rows: Dict[str, hl.Struct]) -> None:
        """Test that coverage and the adj AN are reshaped per data type.

        The XX and XY strata have smaller ANs, so the AN must come from adj.
        """
        row = context_rows["syn_cpg"]
        assert row.coverage.exomes == hl.Struct(mean=50, median_approx=50)
        assert row.coverage.genomes.mean == 30
        assert row.AN == hl.Struct(exomes=150, genomes=100)


class TestPrepareHtForConstraintCalculations:
    """Test the prepare_ht_for_constraint_calculations function."""

    # Non-default settings that differ from each other, so a setting passed to the
    # wrong place shows in the annotations or the globals.
    SETTINGS = dict(
        exome_coverage_metric="AN_percent",
        calculate_mutation_rate_min_cov=20,
        calculate_mutation_rate_max_cov=40,
        calculate_mutation_rate_gerp_lower_cutoff=-1.0,
        calculate_mutation_rate_gerp_upper_cutoff=1.0,
        calculate_mutation_rate_ac_cutoff=3,
        max_af=0.01,
        build_model_high_cov_cutoff=70,
        apply_model_high_cov_cutoff=50,
    )

    @pytest.fixture(
        scope="class",
        params=[False, True],
        ids=["coverage_model", "skip_coverage_model"],
    )
    @classmethod
    def preprocessed(
        cls, request: pytest.FixtureRequest, annotated_context_ht: hl.Table
    ) -> Tuple[bool, Dict[str, hl.Struct], hl.Struct]:
        """Return whether the coverage model is skipped, the rows by site, and the globals."""
        ht = prepare_ht_for_constraint_calculations(
            annotated_context_ht, skip_coverage_model=request.param, **cls.SETTINGS
        )
        return request.param, _rows_by_site(ht), hl.eval(ht.globals)

    def test_annotations(
        self, preprocessed: Tuple[bool, Dict[str, hl.Struct], hl.Struct]
    ) -> None:
        """
        Test the coverage, observed/possible, and mutation rate annotations.

        The kept frequencies are the exomes adj entry and the genomes adj and
        global downsampling entries, which differ from the others in the fixture.
        """
        _, rows, _ = preprocessed
        syn = rows["syn_cpg"]
        assert "freq" not in syn
        assert syn.exomes_coverage == 75
        assert [f.AC for f in syn.calibrate_mu.exomes_freq] == [1]
        assert [f.AC for f in syn.compute_mu.genomes_freq] == [2, 1]
        assert syn.calibrate_mu.observed_variants == [1]
        assert syn.calibrate_mu.possible_variants == 1
        # A CpG site keeps cpg in the high coverage build model.
        assert syn.calibrate_mu.build_model == hl.Struct(
            high_or_low_coverage="high",
            model_group=hl.Struct(cpg=True, genomic_region="autosome_or_par"),
        )
        assert syn.calibrate_mu.apply_model.high_or_low_coverage == "high"
        # AF 0.005 is under the max_af of 0.01, though not the default of 0.001.
        assert rows["syn_mid_cov"].calibrate_mu.observed_variants == [1]
        # Absent from the exomes, and AC0-filtered: possible but not observed.
        for name in ["lof_end_trunc", "lof_hc"]:
            assert rows[name].calibrate_mu.observed_variants == [0], name
            assert rows[name].calibrate_mu.possible_variants == 1, name
            assert rows[name].calibrate_mu.build_model is None, name
        # Genome coverage 30, GERP 0.5, but a synonymous most severe consequence.
        assert syn.compute_mu.possible_variants is None
        # Intron variant, but not autosomal.
        assert rows["chrx_par"].compute_mu.possible_variants is None
        # Autosomal intron variant inside the coverage and GERP cutoffs, and absent
        # from the genomes: possible but not observed.
        mu = rows["intron_mu"].compute_mu
        assert mu.observed_variants == [0, 0]
        assert mu.possible_variants == 1

    def test_model_groups(
        self, preprocessed: Tuple[bool, Dict[str, hl.Struct], hl.Struct]
    ) -> None:
        """Test the model groups of a site between the build and apply cutoffs.

        Its exome coverage (60%) is under the build high coverage cutoff (70) and
        over the apply one (50), so it trains the low coverage model, unless the
        coverage model is skipped, and the high coverage model is applied to it.
        """
        skip, rows, _ = preprocessed
        site = rows["syn_mid_cov"]
        assert site.exomes_coverage == 60
        build = site.calibrate_mu.build_model
        assert (build is None) if skip else (build.high_or_low_coverage == "low")
        assert site.calibrate_mu.apply_model.high_or_low_coverage == "high"

    def test_zero_coverage_site(
        self, preprocessed: Tuple[bool, Dict[str, hl.Struct], hl.Struct]
    ) -> None:
        """
        Test that a site with exome coverage 0 is in neither coverage model.

        Regression test: with no low coverage cutoff, building left sites at 0 out of
        the low coverage model but applying put them in it, where the coverage
        correction is 0, so their expected count was 0 while their possible (and any
        observed) count still counted.
        """
        _, rows, _ = preprocessed
        site = rows["syn_no_cov"]
        assert site.exomes_coverage == 0
        assert site.calibrate_mu.build_model is None
        assert site.calibrate_mu.apply_model is None

    def test_coverage_cutoffs(self, annotated_context_ht: hl.Table) -> None:
        """
        Test that each low, high, and upper coverage cutoff reaches its own model.

        The cutoffs all differ, and the synonymous sites at 50%, 60%, and 75% exome
        coverage change model group if any cutoff is left at its default or given to
        the wrong parameter. The 50% site is at the build low cutoff and the 60%
        site at the apply one, so each is left out of that model, and the 75% site is
        above the build upper cutoff.
        """
        cutoffs = dict(
            build_model_low_cov_cutoff=50,
            build_model_high_cov_cutoff=70,
            build_model_upper_cov_cutoff=74,
            apply_model_low_cov_cutoff=60,
            apply_model_high_cov_cutoff=80,
        )
        ht = prepare_ht_for_constraint_calculations(
            annotated_context_ht, **{**self.SETTINGS, **cutoffs}
        )
        rows = _rows_by_site(ht)
        models = {}
        for name in ["syn_low_cov", "syn_mid_cov", "syn_cpg"]:
            mu = rows[name].calibrate_mu
            models[name] = tuple(
                None if m is None else m.high_or_low_coverage
                for m in (mu.build_model, mu.apply_model)
            )
        assert [rows[n].exomes_coverage for n in models] == [50, 60, 75]
        assert models == {
            "syn_low_cov": (None, None),
            "syn_mid_cov": ("low", None),
            "syn_cpg": (None, "low"),
        }

        g = hl.eval(ht.globals)
        build, apply = g.build_models_globals, g.apply_models_globals
        assert (build.low_cov_cutoff, build.high_cov_cutoff) == (50, 70)
        assert build.upper_cov_cutoff == 74
        assert (apply.low_cov_cutoff, apply.high_cov_cutoff) == (60, 80)

    def test_default_coverage_metric(self) -> None:
        """
        Test that the default exome coverage metric matches the pipeline's.

        Regression test: this function defaulted to ``median`` while
        ``--exome-coverage-metric`` defaults to ``AN_percent``.
        """
        params = inspect.signature(prepare_ht_for_constraint_calculations).parameters
        assert params["exome_coverage_metric"].default == "AN_percent"

    def test_globals(
        self, preprocessed: Tuple[bool, Dict[str, hl.Struct], hl.Struct]
    ) -> None:
        """Test that the globals record the settings used."""
        skip, _, g = preprocessed
        # With no low coverage cutoff given, sites at 0 are left out, and the globals
        # record that cutoff.
        assert g.build_models_globals == hl.Struct(
            synonymous_transcript_filter_field="mane_select",
            low_cov_cutoff=0,
            high_cov_cutoff=70,
            upper_cov_cutoff=None,
            skip_coverage_model=skip,
        )
        assert g.apply_models_globals == hl.Struct(
            low_cov_cutoff=0,
            high_cov_cutoff=50,
            skip_coverage_model=skip,
            exome_coverage_metric="AN_percent",
        )
        mu = g.calculate_mu_globals
        assert (mu.min_cov, mu.max_cov, mu.ac_cutoff) == (20, 40, 3)
        assert (mu.gerp_lower_cutoff, mu.gerp_upper_cutoff) == (-1.0, 1.0)
        assert mu.downsampling_idx == 1
        assert g.exomes_freq_meta == [{"group": "adj"}]
        assert g.max_af == 0.01
