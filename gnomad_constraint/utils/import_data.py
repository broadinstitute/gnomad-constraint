"""
Functions to format the external data imported for the regional mutation rate (rr).

The data are imported by ``prepare_data.py --import-dnms`` and
``--import-genomic-features``:

    - De novo mutations (DNMs) from published trio cohorts, lifted over to GRCh38
      where needed.
    - The 1kb regional genomic feature matrix from Gnocchi
      (https://github.com/atgu/gnomad_nc_constraint).
"""

from typing import Any, Dict

import hail as hl
from gnomad.utils.liftover import default_lift_data

from gnomad_constraint.resources.constants import (
    GENOMIC_FEATURE_COLUMNS,
    GENOMIC_FEATURE_MISSING,
)


def get_dnm_import_args(cohort: str) -> Dict[str, Any]:
    """
    Return the ``hl.import_table`` arguments for a published DNM cohort's file.

    The Satterstrom 2026 files are gzip (not bgzip) compressed CSVs that quote fields
    with commas. Other cohorts' files are read as tab-separated text, with each
    column's type imputed.

    :param cohort: Cohort name (see
        :func:`~gnomad_constraint.resources.resource_utils.get_dnm_cohort_resources`).
    :return: Keyword arguments for ``hl.import_table``.
    """
    if cohort.startswith("satterstrom_2026"):
        return {"delimiter": ",", "quote": '"', "force": True}

    return {"impute": True}


def get_genomic_feature_import_args() -> Dict[str, Any]:
    """
    Return the ``hl.import_table`` arguments for the published genomic feature matrix.

    The feature columns are read as floats, and every spelling of a missing value in
    ``GENOMIC_FEATURE_MISSING`` as missing, so NaN never reaches the rr models.

    :return: Keyword arguments for ``hl.import_table``.
    """
    return {
        "types": {c: hl.tfloat64 for c in GENOMIC_FEATURE_COLUMNS},
        "missing": GENOMIC_FEATURE_MISSING,
    }


def lift_grch37_dnms(
    ht: hl.Table,
    contig: hl.expr.StringExpression,
    position: hl.expr.Expression,
    alleles: hl.expr.ArrayExpression,
) -> hl.Table:
    """
    Key DNMs given on GRCh37 by their GRCh38 variant.

    The variants are lifted over with ``default_lift_data``, which drops the sites
    that fail to lift over.

    :param ht: Imported cohort.
    :param contig: GRCh37 contig of each DNM, without "chr".
    :param position: GRCh37 position of each DNM, as an integer or a string.
    :param alleles: Reference and alternate allele of each DNM.
    :return: Table keyed by GRCh38 ``locus`` and ``alleles``.
    """
    return default_lift_data(
        ht.key_by(
            locus=hl.locus(contig, hl.int32(position), reference_genome="GRCh37"),
            alleles=alleles,
        )
    )


def format_dnm_cohort(cohort: str, ht: hl.Table) -> hl.Table:
    """
    Key one imported de novo mutation (DNM) cohort by its GRCh38 variant.

    The cohorts' layouts:

        - ``satterstrom_2026_asd``, ``satterstrom_2026_ddd``: a "chrom:pos:ref:alt"
          ``Variant``, GRCh38.

    Cohorts on GRCh37 are lifted over to GRCh38 with :func:`lift_grch37_dnms`.
    Indels, and alleles that don't match the reference, are kept here; they are
    removed when the DNMs are joined to the context Table.

    :param cohort: Cohort name (see
        :func:`~gnomad_constraint.resources.resource_utils.get_dnm_cohort_resources`).
    :param ht: Imported cohort.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    if cohort in {"satterstrom_2026_asd", "satterstrom_2026_ddd"}:
        ht = ht.key_by(**hl.parse_variant(ht.Variant, reference_genome="GRCh38"))
    else:
        raise ValueError(f"Unknown DNM cohort: {cohort}!")

    return ht.select()


def combine_dnm_cohorts(
    cohort_hts: Dict[str, hl.Table], cohort_sources: Dict[str, str]
) -> hl.Table:
    """
    Combine the formatted DNM cohorts into one Table with one row per variant.

    The cohorts and their sources are recorded in the ``dnm_cohorts`` global, so
    steps built from the Table can record which DNMs they used.

    :param cohort_hts: Dictionary of cohort name to its Table from
        :func:`format_dnm_cohort`.
    :param cohort_sources: Dictionary of cohort name to the path it was read from,
        with the same cohorts as ``cohort_hts``.
    :return: Table keyed by ``locus`` and ``alleles`` with ``cohorts``, the set of
        cohorts that list the variant, and a ``dnm_cohorts`` global, the
        ``cohort_sources`` dictionary.
    """
    if set(cohort_sources) != set(cohort_hts):
        raise ValueError(
            "The DNM cohort sources and Tables name different cohorts:"
            f" {sorted(cohort_sources)} and {sorted(cohort_hts)}."
        )
    ht = hl.Table.union(
        *[ht.annotate(cohort=cohort) for cohort, ht in cohort_hts.items()]
    )
    ht = ht.group_by(*ht.key).aggregate(cohorts=hl.agg.collect_as_set(ht.cohort))

    return ht.select_globals(
        dnm_cohorts=hl.literal(cohort_sources, hl.tdict(hl.tstr, hl.tstr))
    )


def format_genomic_features(ht: hl.Table) -> hl.Table:
    """
    Key an imported 1kb regional genomic feature matrix by window interval.

    Each window's interval is the BED window in ``element_id`` ("chr-start-end") in
    1-based positions, ``[start + 1, end]``. (The Gnocchi rr Tables used
    ``[start, end)``, 1bp left of the BED window.)

    :param ht: Imported feature matrix with ``element_id`` and
        ``GENOMIC_FEATURE_COLUMNS``.
    :return: Feature Table keyed by ``interval`` with ``element_id`` and
        ``GENOMIC_FEATURE_COLUMNS``.
    """
    coords = ht.element_id.split("-")
    ht = ht.key_by(
        interval=hl.locus_interval(
            coords[0],
            hl.int(coords[1]) + 1,
            hl.int(coords[2]),
            includes_end=True,
            reference_genome="GRCh38",
        )
    )

    return ht.select("element_id", *GENOMIC_FEATURE_COLUMNS)


def check_unique_windows(ht: hl.Table) -> None:
    """
    Raise an error if a window appears more than once in the feature matrix.

    Counting runs the Table's whole plan, so checkpoint it first.

    :param ht: Feature Table keyed by ``interval``, as returned by
        ``format_genomic_features``.
    :return: None.
    """
    n_duplicated = ht.count() - ht.distinct().count()
    if n_duplicated:
        raise ValueError(f"{n_duplicated} windows are duplicated!")
