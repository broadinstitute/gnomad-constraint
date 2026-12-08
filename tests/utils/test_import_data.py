"""Tests for the import functions in ``gnomad_constraint.utils.import_data``."""

import gzip
from pathlib import Path
from typing import List

import hail as hl
import pytest

from gnomad_constraint.resources.constants import (
    GENOMIC_FEATURE_COLUMNS,
    GENOMIC_FEATURE_MISSING,
)
from gnomad_constraint.utils.import_data import (
    check_unique_windows,
    combine_dnm_cohorts,
    format_dnm_cohort,
    format_genomic_features,
    get_dnm_import_args,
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
    locus and alleles, and returns the same variant on GRCh38 with liftover's extra
    ``original_locus`` field, which the caller must drop.

    :return: The keys liftover got, one list per call.
    """
    calls = []

    def lift(ht: hl.Table) -> hl.Table:
        calls.append(ht.key.collect())
        ht = ht.annotate(original_locus=ht.locus)
        return ht.key_by(
            locus=hl.locus("chr" + ht.locus.contig, ht.locus.position, "GRCh38"),
            alleles=ht.alleles,
        )

    monkeypatch.setattr("gnomad_constraint.utils.import_data.default_lift_data", lift)
    return calls


def _feature_ht(element_ids: List[str]) -> hl.Table:
    """
    Return a formatted feature Table with one window per element ID.

    :param element_ids: BED windows, as "chr-start-end".
    :return: Table from ``format_genomic_features``.
    """
    ht = hl.Table.parallelize(
        [
            {"element_id": e, **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, 1.0)}
            for e in element_ids
        ],
        hl.tstruct(
            element_id=hl.tstr, **dict.fromkeys(GENOMIC_FEATURE_COLUMNS, hl.tfloat64)
        ),
    )
    return format_genomic_features(ht)


class TestGetDnmImportArgs:
    """Test the get_dnm_import_args function."""

    def test_reads_satterstrom_format(self, tmp_path: Path) -> None:
        """
        Test that the Satterstrom arguments read a gzip compressed CSV with quoted commas.

        The Satterstrom 2026 files are gzip, not bgzip, so Hail needs ``force``, and
        some of their fields have commas inside quotes.
        """
        path = tmp_path / "dnms.csv.gz"
        with gzip.open(path, "wt") as f:
            f.write(
                "Variant,Study,Role\n"
                'chr1:100:A:G,"ASD, 2026",proband\n'
                'chr2:5:C:T,DDD,"proband, affected"\n'
            )
        for cohort in ["satterstrom_2026_asd", "satterstrom_2026_ddd"]:
            ht = hl.import_table(str(path), **get_dnm_import_args(cohort))
            assert ht.collect() == [
                hl.Struct(Variant="chr1:100:A:G", Study="ASD, 2026", Role="proband"),
                hl.Struct(Variant="chr2:5:C:T", Study="DDD", Role="proband, affected"),
            ]

    def test_reads_tab_separated_format(self, tmp_path: Path) -> None:
        """
        Test that other cohorts' arguments read tab-separated text, imputing types.

        A column name with spaces is kept.
        """
        path = tmp_path / "dnms.txt"
        path.write_text("Chromosome\tPosition (build 38)\tRef\tAlt\n1\t100\tA\tG\n")
        ht = hl.import_table(str(path), **get_dnm_import_args("other"))
        assert ht.collect() == [
            hl.Struct(
                **{"Chromosome": 1, "Position (build 38)": 100, "Ref": "A", "Alt": "G"}
            )
        ]


class TestLiftGrch37Dnms:
    """Test the lift_grch37_dnms function."""

    @pytest.mark.parametrize("contig_type", [hl.tstr, hl.tint32])
    def test_lift(self, lifted: list, contig_type: hl.HailType) -> None:
        """
        Test that the GRCh37 variant is what gets lifted over, and the result is keyed.

        The position can be given as a string, as when it is split from a
        "chr:position" field, and the contig as a number converted to a string.
        """
        ht = hl.Table.parallelize(
            [{"chr": 1 if contig_type == hl.tint32 else "1", "pos": "100"}],
            hl.tstruct(chr=contig_type, pos=hl.tstr),
        )
        ht = lift_grch37_dnms(ht, hl.str(ht.chr), ht.pos, hl.array(["A", "G"]))
        assert lifted == [GRCH37_KEY]
        assert list(ht.key) == ["locus", "alleles"]
        assert ht.select().collect() == TestFormatDnmCohort.EXPECTED


class TestFormatDnmCohort:
    """Test the format_dnm_cohort function."""

    EXPECTED = [hl.Struct(locus=hl.Locus("chr1", 100, "GRCh38"), alleles=["A", "G"])]

    @pytest.mark.parametrize(
        "cohort, row, schema, build",
        [
            (
                "satterstrom_2026_asd",
                {"Variant": "chr1:100:A:G", "Confidence": "high"},
                hl.tstruct(Variant=hl.tstr, Confidence=hl.tstr),
                "GRCh38",
            ),
            (
                "satterstrom_2026_ddd",
                {"Variant": "chr1:100:A:G", "LCR": "False"},
                hl.tstruct(Variant=hl.tstr, LCR=hl.tstr),
                "GRCh38",
            ),
        ],
    )
    def test_cohorts(
        self, lifted: list, cohort: str, row: dict, schema: hl.tstruct, build: str
    ) -> None:
        """
        Test that each cohort is keyed by its GRCh38 variant, with no other fields.

        A DNM at 1:100 A>G in each cohort's layout. A GRCh37 cohort's variant goes
        through liftover; a GRCh38 cohort's doesn't.
        """
        ht = format_dnm_cohort(cohort, hl.Table.parallelize([row], schema))
        assert lifted == ([GRCH37_KEY] if build == "GRCh37" else [])
        assert list(ht.key) == ["locus", "alleles"]
        assert ht.row.dtype == VARIANT_KEY_TYPE
        assert ht.collect() == self.EXPECTED

    def test_unknown_cohort(self) -> None:
        """Test that an unknown cohort name raises an error."""
        ht = hl.Table.parallelize([], hl.tstruct(x=hl.tint32))
        with pytest.raises(ValueError, match="Unknown DNM cohort"):
            format_dnm_cohort("other", ht)


def _cohort_ht(variants: list) -> hl.Table:
    """
    Return a formatted DNM cohort Table of variants on chr1.

    :param variants: (position, alleles) of each DNM.
    :return: Table keyed by ``locus`` and ``alleles``, as from ``format_dnm_cohort``.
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
                "a": _cohort_ht(
                    [(100, ["A", "G"]), (100, ["A", "G"]), (100, ["G", "A"])]
                ).annotate_globals(x=1),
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
