"""Tests for the import functions in ``gnomad_constraint.utils.import_data``."""

import gzip
from pathlib import Path
from typing import List

import hail as hl
import pytest
from gnomad.resources.resource_utils import TableResource

from gnomad_constraint.resources.constants import (
    GENOMIC_FEATURE_COLUMNS,
    GENOMIC_FEATURE_MISSING,
    SATTERSTROM_2026_AB_FILTERED_DATASETS,
)
from gnomad_constraint.resources.resource_utils import get_dnm_sources
from gnomad_constraint.utils.import_data import (
    DNM_COHORT_FORMATS,
    SATTERSTROM_2026_IMPORT_ARGS,
    annotate_genomic_feature_summary,
    check_dnm_cohort_counts,
    check_unique_windows,
    combine_dnm_cohorts,
    format_genomic_features,
    get_genomic_feature_import_args,
    lift_grch37_dnms,
)

VARIANT_KEY_TYPE = hl.tstruct(locus=hl.tlocus("GRCh38"), alleles=hl.tarray(hl.tstr))
GRCH37_KEY = [hl.Struct(locus=hl.Locus("1", 100, "GRCh37"), alleles=["A", "G"])]
"""The GRCh37 key the liftover stand-in gets for a DNM at 1:100 A>G."""


@pytest.fixture
def lifted(monkeypatch: pytest.MonkeyPatch) -> list:
    """
    Replace liftover with a stand-in, since it needs the chain file on GCS.

    The stand-in records the key of each Table it gets, which must be the GRCh37
    locus and alleles. Like ``default_lift_data``, it drops the sites that fail to
    lift over (here, any off chromosome 1) and returns the rest keyed by their
    GRCh38 variant, with the extra fields liftover adds, which the caller must drop.

    :return: The keys liftover got, one list per call.
    """
    calls = []

    def lift(ht: hl.Table) -> hl.Table:
        calls.append(ht.key.collect())
        new_locus = hl.or_missing(
            ht.locus.contig == "1",
            hl.locus("chr" + ht.locus.contig, ht.locus.position, "GRCh38"),
        )
        ht = ht.annotate(
            new_locus=new_locus,
            new_alleles=ht.alleles,
            original_locus=ht.locus,
            original_alleles=ht.alleles,
            locus_fail_liftover=hl.is_missing(new_locus),
            ref_allele_mismatch=False,
        )
        ht = ht.filter(~ht.locus_fail_liftover)
        return ht.key_by(locus=ht.new_locus, alleles=ht.new_alleles)

    monkeypatch.setattr("gnomad_constraint.utils.import_data.default_lift_data", lift)
    return calls


def _feature_ht(element_ids: List[str], value: float = 1.0) -> hl.Table:
    """
    Return a formatted feature Table with one window per element ID.

    :param element_ids: BED windows, as "chr-start-end".
    :param value: Value of every feature in every window. Default is 1.0.
    :return: Table from ``format_genomic_features``.
    """
    ht = hl.Table.parallelize(
        [
            {"element_id": e, **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, value)}
            for e in element_ids
        ],
        hl.tstruct(
            element_id=hl.tstr, **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, hl.tfloat64)
        ),
    )
    return format_genomic_features(ht)


class TestLiftGrch37Dnms:
    """Test the lift_grch37_dnms function."""

    def test_lift(self, lifted: list) -> None:
        """
        Test that the GRCh37 variant is what gets lifted over, and the result is keyed.

        The position can be given as a string, as when it is split from a
        "chr:position" field. A site that fails to lift over (on chromosome 2 here)
        is dropped.
        """
        ht = hl.Table.parallelize(
            [{"chr": c, "pos": "100"} for c in ["1", "2"]],
            hl.tstruct(chr=hl.tstr, pos=hl.tstr),
        )
        ht = lift_grch37_dnms(ht, ht.chr, ht.pos, hl.array(["A", "G"]))
        assert lifted == [
            GRCH37_KEY
            + [hl.Struct(locus=hl.Locus("2", 100, "GRCh37"), alleles=["A", "G"])]
        ]
        assert list(ht.key) == ["locus", "alleles"]
        assert ht.select().collect() == TestDnmCohortFormats.EXPECTED


class TestDnmCohortFormats:
    """Test each DNM cohort's format in DNM_COHORT_FORMATS."""

    EXPECTED = [hl.Struct(locus=hl.Locus("chr1", 100, "GRCh38"), alleles=["A", "G"])]

    def test_every_cohort_has_a_format(self) -> None:
        """
        Test that every cohort in get_dnm_sources has a format, and no other.

        A cohort read from a file needs its import arguments and a cohort read from a
        resource has none, so a file cohort registered without them fails here, with
        its name, rather than with a TypeError at ``--import-dnms``.
        """
        sources = get_dnm_sources()
        assert set(DNM_COHORT_FORMATS) == set(sources)
        for cohort, source in sources.items():
            assert (DNM_COHORT_FORMATS[cohort].import_args is None) == isinstance(
                source, TableResource
            ), cohort

    @pytest.mark.parametrize(
        "cohort, text, build",
        [
            (
                "satterstrom_2026_asd",
                "Variant,Study,Confidence,Dataset,AB\n"
                'chr1:100:A:G,"ASD, 2026",HIGH,CTL,0.5\n',
                "GRCh38",
            ),
            ("satterstrom_2026_ddd", "Variant,LCR\nchr1:100:A:G,FALSE\n", "GRCh38"),
            ("decode_psychencode", "locus\tref\talt\nchr1:100\tA\tG\n", "GRCh38"),
            (
                "ofc_2020",
                "Chromosome\tPosition (build 38)\tRef\tAlt\n1\t100\tA\tG\n",
                "GRCh38",
            ),
            ("chd_2017", "CHROM\tPOS\tREF\tALT\n1\t100\tA\tG\n", "GRCh37"),
            (
                "ee_2014",
                "hg19 coordinates (chr:position)\tRef/Alt alleles\nchr1:100\tA/G\n",
                "GRCh37",
            ),
            ("cdh_2021", "chr\tposition\tref\talt\n1\t100\tA\tG\n", "GRCh37"),
        ],
    )
    def test_cohorts(
        self, tmp_path: Path, lifted: list, cohort: str, text: str, build: str
    ) -> None:
        """
        Test that each cohort's file is read and keyed by its GRCh38 variant.

        The file holds a DNM at 1:100 A>G in the cohort's layout and is read with the
        cohort's import arguments (gzip compressed when they force it, as the
        Satterstrom 2026 files are). A GRCh37 cohort's variant goes through
        liftover; a GRCh38 cohort's doesn't. No other field is kept.
        """
        cohort_format = DNM_COHORT_FORMATS[cohort]
        path = tmp_path / "dnms.txt"
        if cohort_format.import_args.get("force"):
            path = tmp_path / "dnms.txt.gz"
            with gzip.open(path, "wt") as f:
                f.write(text)
        else:
            path.write_text(text)
        ht = cohort_format.format_dnms(
            hl.import_table(str(path), **cohort_format.import_args)
        )
        assert lifted == ([GRCH37_KEY] if build == "GRCh37" else [])
        assert list(ht.key) == ["locus", "alleles"]
        assert ht.row.dtype == VARIANT_KEY_TYPE
        assert ht.collect() == self.EXPECTED

    def test_gnomad_v4_1(self) -> None:
        """Test that the gnomAD de novos, read from their resource, keep only their key."""
        cohort_format = DNM_COHORT_FORMATS["gnomad_v4_1"]
        assert cohort_format.import_args is None
        ht = hl.Table.parallelize(
            [{"locus": hl.Locus("chr1", 100, "GRCh38"), "alleles": ["A", "G"], "x": 1}],
            hl.tstruct(
                locus=hl.tlocus("GRCh38"), alleles=hl.tarray(hl.tstr), x=hl.tint32
            ),
        )
        ht = cohort_format.format_dnms(ht)
        assert list(ht.key) == ["locus", "alleles"]
        assert ht.row.dtype == VARIANT_KEY_TYPE
        assert ht.collect() == self.EXPECTED

    @pytest.mark.parametrize(
        "cohort, text",
        [
            (
                "satterstrom_2026_asd",
                "Variant,Confidence,Dataset,AB\nchr1:100:A:G,HIGH,CTL,0.5\n"
                "chr1:200:A:G,MEDIUM,CTL,0.5\nchr1:300:A:G,Published,DDD autism,0.5\n",
            ),
            (
                "satterstrom_2026_ddd",
                "Variant,LCR\nchr1:100:A:G,FALSE\nchr1:200:A:G,TRUE\n"
                "chr1:300:A:G,FALSE\n",
            ),
        ],
    )
    def test_satterstrom_2026_flagged_calls(
        self, tmp_path: Path, cohort: str, text: str
    ) -> None:
        """
        Test that the Satterstrom 2026 calls the files flag are dropped.

        The ASD call of MEDIUM confidence (200) is dropped, and the HIGH (100) and
        Published (300) ones are kept. The DDD call in a low-complexity region (200)
        is dropped. The flags are spelled as in the files.
        """
        cohort_format = DNM_COHORT_FORMATS[cohort]
        path = tmp_path / "dnms.txt.gz"
        with gzip.open(path, "wt") as f:
            f.write(text)
        ht = cohort_format.format_dnms(
            hl.import_table(str(path), **cohort_format.import_args)
        )
        assert [r.locus.position for r in ht.collect()] == [100, 300]

    @pytest.mark.parametrize("dataset", SATTERSTROM_2026_AB_FILTERED_DATASETS)
    def test_satterstrom_2026_asd_low_ab_calls(
        self, tmp_path: Path, dataset: str
    ) -> None:
        """
        Test that the SPARK and ASC B14 calls with an AB below 0.40 are dropped.

        Those calls carry an excess of A>C sequencing errors. The dataset's call
        just below 0.40 (100) is dropped, and the one at 0.40 (200) is kept, as is
        another dataset's call below 0.40 (300). The filter acts on calls, not
        variants: a variant with a dropped call and a kept one (400) stays.
        """
        text = (
            "Variant,Confidence,Dataset,AB\n"
            f"chr1:100:A:G,HIGH,{dataset},0.397727272727273\n"
            f"chr1:200:A:G,HIGH,{dataset},0.4\n"
            "chr1:300:A:G,HIGH,CTL,0.35\n"
            f"chr1:400:A:G,HIGH,{dataset},0.35\n"
            "chr1:400:A:G,HIGH,ASC B15-16,0.45\n"
        )
        cohort_format = DNM_COHORT_FORMATS["satterstrom_2026_asd"]
        path = tmp_path / "dnms.txt.gz"
        with gzip.open(path, "wt") as f:
            f.write(text)
        ht = cohort_format.format_dnms(
            hl.import_table(str(path), **cohort_format.import_args)
        )
        assert [r.locus.position for r in ht.collect()] == [200, 300, 400]

    def test_satterstrom_import_args(self, tmp_path: Path) -> None:
        """
        Test that the Satterstrom 2026 arguments read gzipped CSVs with quoted commas.

        The files are named .gz, so Hail needs ``force`` to read them, and some of
        their fields have commas inside quotes.
        """
        path = tmp_path / "dnms.csv.gz"
        with gzip.open(path, "wt") as f:
            f.write(
                "Variant,Study,Role\n"
                'chr1:100:A:G,"ASD, 2026",proband\n'
                'chr2:5:C:T,DDD,"proband, affected"\n'
            )
        ht = hl.import_table(str(path), **SATTERSTROM_2026_IMPORT_ARGS)
        assert ht.collect() == [
            hl.Struct(Variant="chr1:100:A:G", Study="ASD, 2026", Role="proband"),
            hl.Struct(Variant="chr2:5:C:T", Study="DDD", Role="proband, affected"),
        ]


def _cohort_ht(variants: list) -> hl.Table:
    """
    Return a formatted DNM cohort Table of variants on chr1.

    :param variants: (position, alleles) of each DNM.
    :return: Table keyed by ``locus`` and ``alleles``, as from a cohort's format.
    """
    return hl.Table.parallelize(
        [{"locus": hl.Locus("chr1", p, "GRCh38"), "alleles": a} for p, a in variants],
        VARIANT_KEY_TYPE,
        key=["locus", "alleles"],
    )


class TestCombineDnmCohorts:
    """Test the combine_dnm_cohorts function."""

    def test_combine(self) -> None:
        """
        Test that each variant is one row with the cohorts that list it.

        A variant listed twice by one cohort, or by two cohorts, is one row. Indels
        and the other allele orientation are kept: they're removed when the DNMs are
        joined to the context Table. The cohorts' sources are the only global.
        """
        sources = {"a": "gs://bucket/a.txt", "b": "gs://bucket/b.ht"}
        ht = combine_dnm_cohorts(
            {
                "a": (
                    _cohort_ht(
                        [(100, ["A", "G"]), (100, ["A", "G"]), (100, ["G", "A"])]
                    ).annotate_globals(x=1)
                ),
                "b": _cohort_ht([(100, ["A", "G"]), (200, ["C", "CT"])]),
            },
            sources,
        )
        assert list(ht.key) == ["locus", "alleles"]
        assert ht.collect() == [
            hl.Struct(
                locus=hl.Locus("chr1", 100, "GRCh38"),
                alleles=["A", "G"],
                cohorts={"a", "b"},
            ),
            hl.Struct(
                locus=hl.Locus("chr1", 100, "GRCh38"), alleles=["G", "A"], cohorts={"a"}
            ),
            hl.Struct(
                locus=hl.Locus("chr1", 200, "GRCh38"),
                alleles=["C", "CT"],
                cohorts={"b"},
            ),
        ]
        assert hl.eval(ht.globals) == hl.Struct(dnm_cohorts=sources)

    def test_sources_must_name_the_same_cohorts(self) -> None:
        """Test that sources for other cohorts than the Tables raise an error."""
        with pytest.raises(ValueError, match="name different cohorts"):
            combine_dnm_cohorts(
                {"a": _cohort_ht([(100, ["A", "G"])])},
                {"a": "gs://bucket/a.txt", "b": "gs://bucket/b.txt"},
            )


class TestCheckDnmCohortCounts:
    """Test the check_dnm_cohort_counts function."""

    @staticmethod
    def _dnm_ht(cohorts: dict) -> hl.Table:
        """Return the combined DNM Table of cohorts given as name to positions."""
        return combine_dnm_cohorts(
            {c: _cohort_ht([(p, ["A", "G"]) for p in ps]) for c, ps in cohorts.items()},
            {c: f"gs://bucket/{c}.txt" for c in cohorts},
        )

    def test_counts(self) -> None:
        """Test that each cohort's variants are counted, shared ones in each cohort."""
        ht = self._dnm_ht({"a": [100, 200], "b": [200]})
        assert check_dnm_cohort_counts(ht) == {"a": 2, "b": 1}

    def test_empty_cohort_raises(self) -> None:
        """
        Test that a cohort with no variants raises an error naming it.

        Regression test: ``--import-dnms`` wrote the DNM Table before counting, so a
        cohort that came out empty (for example one whose sites all failed liftover)
        replaced the Table under ``--overwrite`` and stayed in ``dnm_cohorts``, which
        the release reports as a cohort rr was trained on.
        """
        ht = self._dnm_ht({"a": [100], "b": [], "c": [200]})
        with pytest.raises(ValueError, match="cohorts b have no variants"):
            check_dnm_cohort_counts(ht)


class TestFormatGenomicFeatures:
    """Test the format_genomic_features function."""

    def test_windows(self) -> None:
        """
        Test that each window is its BED window in 1-based positions.

        The BED window ``chr1-0-1000`` covers positions 1-1000 and ``chr1-1000-2000``
        positions 1001-2000.
        """
        ht = hl.Table.parallelize(
            [
                {
                    "element_id": "chr1-0-1000",
                    **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, 1.0),
                },
                {
                    "element_id": "chr1-1000-2000",
                    **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, 2.0),
                },
            ],
            hl.tstruct(
                element_id=hl.tstr,
                **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, hl.tfloat64),
            ),
        )
        ht = format_genomic_features(ht)
        assert list(ht.row) == ["interval", "element_id", *GENOMIC_FEATURE_COLUMNS]
        loci_ht = hl.Table.parallelize(
            [{"pos": p} for p in [1, 1000, 1001, 2000, 2001]], hl.tstruct(pos=hl.tint32)
        )
        window = ht[hl.locus("chr1", loci_ht.pos, "GRCh38")]
        loci_ht = loci_ht.annotate(
            element_id=window.element_id, dist2telo_1k=window.dist2telo_1k
        )
        rows = {r.pos: (r.element_id, r.dist2telo_1k) for r in loci_ht.collect()}
        assert rows == {
            1: ("chr1-0-1000", 1.0),
            1000: ("chr1-0-1000", 1.0),
            1001: ("chr1-1000-2000", 2.0),
            2000: ("chr1-1000-2000", 2.0),
            2001: (None, None),
        }


class TestGetGenomicFeatureImportArgs:
    """Test the get_genomic_feature_import_args function."""

    def test_spellings_are_missing(self, tmp_path: Path) -> None:
        """
        Test that each missing-value spelling is imported as missing, not NaN.

        Regression test: this test called ``hl.import_table`` with its own
        arguments, so it still passed with ``missing`` dropped from the import in
        ``prepare_data.py --import-genomic-features``.
        """
        n = len(GENOMIC_FEATURE_COLUMNS)
        spellings = (GENOMIC_FEATURE_MISSING * n)[:n]
        path = tmp_path / "features.tsv"
        path.write_text(
            "\t".join(["element_id", *GENOMIC_FEATURE_COLUMNS])
            + "\n"
            + "\t".join(["chr1-0-1000", *spellings])
            + "\n"
            + "\t".join(["chr1-1000-2000", *[str(i / 2) for i in range(n)]])
            + "\n"
        )
        ht = hl.import_table(str(path), **get_genomic_feature_import_args())
        rows = {
            r.element_id: [r[c] for c in GENOMIC_FEATURE_COLUMNS] for r in ht.collect()
        }
        assert rows == {
            "chr1-0-1000": [None] * n,
            "chr1-1000-2000": [i / 2 for i in range(n)],
        }


class TestAnnotateGenomicFeatureSummary:
    """Test the annotate_genomic_feature_summary function."""

    def test_summary(self) -> None:
        """
        Test the window start sum and each feature's sum and number of defined values.

        Each feature has its own values, so summing the wrong column fails, and the
        first feature is missing in one window.
        """
        cols = GENOMIC_FEATURE_COLUMNS
        ht = hl.Table.parallelize(
            [
                {
                    "element_id": "chr1-0-1000",
                    **{c: float(i) for i, c in enumerate(cols)},
                },
                {
                    "element_id": "chr2-1000-2000",
                    **{c: None if i == 0 else 0.5 for i, c in enumerate(cols)},
                },
            ],
            hl.tstruct(element_id=hl.tstr, **dict.fromkeys(cols, hl.tfloat64)),
        )
        ht = annotate_genomic_feature_summary(format_genomic_features(ht))
        summary = hl.eval(ht.feature_summary)
        # chr1:1 is global position 0.
        assert summary.window_start_sum == hl.eval(
            hl.locus("chr2", 1001, reference_genome="GRCh38").global_position()
        )
        assert summary[cols[0]] == hl.Struct(sum=0.0, n_defined=1)
        for i, c in enumerate(cols[1:], start=1):
            assert summary[c] == hl.Struct(sum=i + 0.5, n_defined=2), c

    def test_changes_with_values_and_windows(self) -> None:
        """
        Test that the summary changes with a value or a window, not only a row count.

        Regression test: the rr steps compare the genomic features' globals and row
        count with the ones they recorded, and the import wrote no globals, so
        features re-imported with other values in as many windows (a corrected
        matrix, for example) passed the checks.
        """

        def summary(element_ids: List[str], value: float = 1.0) -> hl.Struct:
            ht = annotate_genomic_feature_summary(_feature_ht(element_ids, value))
            return hl.eval(ht.feature_summary)

        windows = ["chr1-0-1000", "chr1-1000-2000"]
        assert summary(windows) == summary(windows)
        assert summary(windows, value=2.0) != summary(windows)
        assert summary(["chr1-0-1000", "chr1-2000-3000"]) != summary(windows)


class TestCheckUniqueWindows:
    """Test the check_unique_windows function."""

    def test_unique(self) -> None:
        """Test that a matrix with each window once passes."""
        check_unique_windows(_feature_ht(["chr1-0-1000", "chr1-1000-2000"]))

    def test_duplicated(self) -> None:
        """Test that a window listed twice raises, with the number of extra rows."""
        ht = _feature_ht(["chr1-0-1000", "chr1-1000-2000", "chr1-0-1000"])
        with pytest.raises(ValueError, match="^1 windows are duplicated"):
            check_unique_windows(ht)
