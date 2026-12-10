"""
Functions to format the external data imported for the regional mutation rate (rr).

The data are imported by ``prepare_data.py --import-dnms`` and
``--import-genomic-features``:

    - De novo mutations (DNMs) from published trio cohorts. Each cohort has its own
      ``format_*`` function, which keys its file's layout by GRCh38 variant, and an
      entry in ``DNM_COHORT_FORMATS``.
    - The 1kb regional genomic feature matrix from Gnocchi
      (https://github.com/atgu/gnomad_nc_constraint).
"""

from typing import Any, Callable, Dict, NamedTuple, Optional

import hail as hl
from gnomad.utils.liftover import default_lift_data

from gnomad_constraint.resources.constants import (
    GENOMIC_FEATURE_COLUMNS,
    GENOMIC_FEATURE_MISSING,
    SATTERSTROM_2026_AB_FILTERED_DATASETS,
    SATTERSTROM_2026_MIN_AB,
)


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
    :return: Table keyed by GRCh38 ``locus`` and ``alleles``, with liftover's extra
        fields (``original_locus`` and others) still on it.
    """
    return default_lift_data(
        ht.key_by(
            locus=hl.locus(contig, hl.int32(position), reference_genome="GRCh37"),
            alleles=alleles,
        )
    )


def _key_satterstrom_2026_dnms(ht: hl.Table) -> hl.Table:
    """
    Key Satterstrom 2026 de novo mutations (DNMs) by their GRCh38 variant.

    The files have a "chrom:pos:ref:alt" ``Variant`` on GRCh38. Indels, and alleles
    that don't match the reference, are kept here, as for every cohort; they are
    removed when the DNMs are joined to the context Table.

    :param ht: Imported Satterstrom 2026 file.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    return ht.key_by(**hl.parse_variant(ht.Variant, reference_genome="GRCh38")).select()


def format_satterstrom_2026_asd_dnms(ht: hl.Table) -> hl.Table:
    """
    Key the Satterstrom 2026 ASD de novo mutations (DNMs) by GRCh38 variant.

    Calls of MEDIUM ``Confidence`` are dropped; HIGH and Published (the published
    calls of the DDD study's autism trios) are kept. The SPARK and ASC B14 calls
    (``Dataset`` in ``SATTERSTROM_2026_AB_FILTERED_DATASETS``) with an allele balance
    (``AB``) below ``SATTERSTROM_2026_MIN_AB`` are dropped too, as sequencing errors.
    A variant stays while any of its calls is kept. No other column filters the
    calls: ``Role`` (proband or sibling) and ``gnomad_non_neuro_AF`` aren't used.

    :param ht: Imported Satterstrom 2026 ASD file.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    low_ab = hl.literal(set(SATTERSTROM_2026_AB_FILTERED_DATASETS)).contains(
        ht.Dataset
    ) & (hl.float64(ht.AB) < SATTERSTROM_2026_MIN_AB)

    return _key_satterstrom_2026_dnms(ht.filter((ht.Confidence != "MEDIUM") & ~low_ab))


def format_satterstrom_2026_ddd_dnms(ht: hl.Table) -> hl.Table:
    """
    Key the Satterstrom 2026 DDD de novo mutations (DNMs) by GRCh38 variant.

    Calls in a low-complexity region (``LCR`` true) are dropped. No other column
    filters the calls: ``AB`` and ``gnomad_non_neuro_AF`` aren't used.

    :param ht: Imported Satterstrom 2026 DDD file.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    return _key_satterstrom_2026_dnms(ht.filter(~hl.bool(ht.LCR)))


def format_decode_psychencode_dnms(ht: hl.Table) -> hl.Table:
    """
    Key the deCODE and PsychENCODE de novo mutations (DNMs) Gnocchi used by variant.

    The file has a "chrom:pos" ``locus`` and ``ref`` and ``alt`` on GRCh38, and lists
    each DNM in both allele orientations; the one that doesn't match the reference
    drops out when the DNMs are joined to the context Table.

    :param ht: Imported deCODE/PsychENCODE file.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    return ht.key_by(
        locus=hl.parse_locus(ht.locus, reference_genome="GRCh38"),
        alleles=hl.array([ht.ref, ht.alt]),
    ).select()


def format_gnomad_v4_1_de_novos(ht: hl.Table) -> hl.Table:
    """
    Key the gnomAD v4.1 high-quality coding de novos by GRCh38 variant.

    The release Table is keyed by ``locus`` and ``alleles`` already; only the key is
    kept.

    :param ht: gnomAD v4.1 de novo release Table.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    return ht.key_by("locus", "alleles").select()


def format_ofc_2020_dnms(ht: hl.Table) -> hl.Table:
    """
    Key the 2020 orofacial cleft de novo mutations (DNMs) by GRCh38 variant.

    The file has ``Chromosome`` (without "chr"), ``Position (build 38)``, ``Ref`` and
    ``Alt``. It sits in the GRCh37 folder, but its positions are GRCh38, so it isn't
    lifted over.

    :param ht: Imported orofacial cleft file.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    return ht.key_by(
        locus=hl.locus(
            "chr" + hl.str(ht.Chromosome),
            hl.int32(ht["Position (build 38)"]),
            reference_genome="GRCh38",
        ),
        alleles=hl.array([ht.Ref, ht.Alt]),
    ).select()


def format_chd_2017_dnms(ht: hl.Table) -> hl.Table:
    """
    Key the 2017 congenital heart disease de novo mutations (DNMs) by GRCh38 variant.

    The file has ``CHROM``, ``POS``, ``REF`` and ``ALT`` on GRCh37, lifted over with
    :func:`lift_grch37_dnms`.

    :param ht: Imported congenital heart disease file.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    return lift_grch37_dnms(
        ht, hl.str(ht.CHROM), ht.POS, hl.array([ht.REF, ht.ALT])
    ).select()


def format_ee_2014_dnms(ht: hl.Table) -> hl.Table:
    """
    Key the 2014 epileptic encephalopathy de novo mutations (DNMs) by GRCh38 variant.

    The file has ``hg19 coordinates (chr:position)`` and ``Ref/Alt alleles``
    ("ref/alt") on GRCh37, lifted over with :func:`lift_grch37_dnms`.

    :param ht: Imported epileptic encephalopathy file.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    position = ht["hg19 coordinates (chr:position)"].replace("chr", "").split(":")
    return lift_grch37_dnms(
        ht, position[0], position[1], ht["Ref/Alt alleles"].split("/")
    ).select()


def format_cdh_2021_dnms(ht: hl.Table) -> hl.Table:
    """
    Key the 2021 congenital diaphragmatic hernia de novo mutations by GRCh38 variant.

    The file has ``chr``, ``position``, ``ref`` and ``alt`` on GRCh37, lifted over
    with :func:`lift_grch37_dnms`.

    :param ht: Imported congenital diaphragmatic hernia file.
    :return: Table keyed by ``locus`` and ``alleles`` (GRCh38) with no other fields.
    """
    return lift_grch37_dnms(
        ht, hl.str(ht.chr), ht.position, hl.array([ht.ref, ht.alt])
    ).select()


def combine_dnm_cohorts(
    cohort_hts: Dict[str, hl.Table], cohort_sources: Dict[str, str]
) -> hl.Table:
    """
    Combine the formatted DNM cohorts into one Table with one row per variant.

    The cohorts and their sources are recorded in the ``dnm_cohorts`` global, so
    steps built from the Table can record which DNMs they used.

    :param cohort_hts: Dictionary of cohort name to its Table from the cohort's
        ``format_*`` function in ``DNM_COHORT_FORMATS``.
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


def check_dnm_cohort_counts(ht: hl.Table) -> Dict[str, int]:
    """
    Count each DNM cohort's variants, raising an error if a cohort has none.

    A cohort with no variants (for example one whose sites all failed liftover)
    would still be listed in ``dnm_cohorts``, and so recorded as a cohort rr was
    trained on. Counting runs the Table's whole plan, so checkpoint it first.

    :param ht: DNM Table from ``combine_dnm_cohorts``.
    :return: Dictionary of each cohort in ``dnm_cohorts`` to its number of variants.
    """
    counts = ht.aggregate(hl.agg.explode(hl.agg.counter, ht.cohorts))
    # The counter only has the cohorts it saw, so the others are filled in as 0.
    counts = {cohort: counts.get(cohort, 0) for cohort in hl.eval(ht.dnm_cohorts)}
    empty = sorted(cohort for cohort, n in counts.items() if not n)
    if empty:
        raise ValueError(
            f"The DNM cohorts {', '.join(empty)} have no variants. Variants per"
            f" cohort: {counts}."
        )

    return counts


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


def annotate_genomic_feature_summary(ht: hl.Table) -> hl.Table:
    """
    Annotate a summary of the genomic features' windows and values as a global.

    The rr steps record the globals and row count of the genomic features they read
    (``check_rr_input_record`` in ``expected_models.py``), so with this summary in the
    globals, re-imported features with other values or windows are caught even when
    the number of windows is the same, for example a corrected matrix.

    Aggregating runs the Table's whole plan, so checkpoint it first.

    :param ht: Feature Table keyed by ``interval``, as returned by
        ``format_genomic_features``.
    :return: ``ht`` with a ``feature_summary`` global: ``window_start_sum``, the sum
        of the windows' start positions (``global_position``), and for each of
        ``GENOMIC_FEATURE_COLUMNS``, a struct of the ``sum`` and the number
        (``n_defined``) of its defined values.
    """
    summary = ht.aggregate(
        hl.struct(
            window_start_sum=hl.agg.sum(ht.interval.start.global_position()),
            **{
                c: hl.struct(
                    sum=hl.agg.sum(ht[c]),
                    n_defined=hl.agg.count_where(hl.is_defined(ht[c])),
                )
                for c in GENOMIC_FEATURE_COLUMNS
            },
        )
    )

    return ht.annotate_globals(feature_summary=summary)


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


class DnmCohortFormat(NamedTuple):
    """How to read and format one DNM cohort's file."""

    format_dnms: Callable[[hl.Table], hl.Table]
    """Keys the imported file by GRCh38 variant, with no other fields."""
    import_args: Optional[Dict[str, Any]] = None
    """
    Keyword arguments for ``hl.import_table`` on the cohort's file. A cohort whose
    source is a resource is read from it, so it has none.
    """


SATTERSTROM_2026_IMPORT_ARGS = {"delimiter": ",", "quote": '"', "force": True}
"""
The Satterstrom 2026 files are CSVs that quote fields with commas. They're block
gzipped but named .gz, so Hail needs ``force``, which reads each in one partition;
they're small.
"""

DNM_COHORT_FORMATS = {
    "satterstrom_2026_asd": DnmCohortFormat(
        format_satterstrom_2026_asd_dnms, SATTERSTROM_2026_IMPORT_ARGS
    ),
    "satterstrom_2026_ddd": DnmCohortFormat(
        format_satterstrom_2026_ddd_dnms, SATTERSTROM_2026_IMPORT_ARGS
    ),
    "decode_psychencode": DnmCohortFormat(
        format_decode_psychencode_dnms, {"impute": True}
    ),
    "gnomad_v4_1": DnmCohortFormat(format_gnomad_v4_1_de_novos),
    "ofc_2020": DnmCohortFormat(format_ofc_2020_dnms, {"impute": True}),
    "chd_2017": DnmCohortFormat(format_chd_2017_dnms, {"impute": True}),
    "ee_2014": DnmCohortFormat(format_ee_2014_dnms, {"impute": True}),
    "cdh_2021": DnmCohortFormat(format_cdh_2021_dnms, {"impute": True}),
}
"""
Each DNM cohort's format, keyed by the names in
:func:`~gnomad_constraint.resources.resource_utils.get_dnm_sources`.
"""
