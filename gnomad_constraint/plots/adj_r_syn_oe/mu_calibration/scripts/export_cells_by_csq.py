"""Export per-context counts of the v4.1.3 per-variant expected Table, by consequence.

Run on Dataproc (Hail only, no package imports). Reads the v4.1.3 per-variant expected
Table, keeps rows in Ensembl MANE Select transcripts with a synonymous, missense or pLoF
(stop gained, splice donor or acceptor) annotation, and sums per annotation, modifier,
context, ref, alt, methylation level, genomic region, exome coverage and coverage class:

- ``possible`` and ``observed``: the calibration counts in ``calibrate_mu`` (the
  same counts the plateau model is trained on);
- ``expected``: the released expected count, ``expected_variants[0]``;
- ``mu_snp``: the group's mutation rate.

The synonymous rows with ``build_model == "high"`` in ``autosome_or_par`` reproduce the
training set, which checks the export.
"""

import argparse

import hail as hl

PER_VARIANT_EXPECTED = (
    "gs://gnomad/v4.1.3/constraint_final_fixes/apply_models/transcript_consequences/"
    "gnomad.v4.1.3.per_variant_expected.ht"
)
ANNOTATIONS = [
    "synonymous_variant",
    "missense_variant",
    "stop_gained",
    "splice_donor_variant",
    "splice_acceptor_variant",
]


def main(args: argparse.Namespace) -> None:
    """Write the per-context counts TSV."""
    hl.init(tmp_dir="gs://gnomad-tmp-4day", log="/tmp/export_cells_by_csq.log")
    ht = hl.read_table(PER_VARIANT_EXPECTED)
    if args.test:
        ht = hl.filter_intervals(ht, [hl.parse_locus_interval("chr22", "GRCh38")])
    cal = ht.calibrate_mu
    ht = ht.filter(
        hl.or_else(ht.mane_select, False)
        & ht.transcript.startswith("ENST")
        & hl.literal(set(ANNOTATIONS)).contains(ht.annotation)
        & (cal.possible_variants > 0)
    )
    cal = ht.calibrate_mu
    cells = ht.group_by(
        annotation=ht.annotation,
        modifier=ht.modifier,
        context=ht.context,
        ref=ht.ref,
        alt=ht.alt,
        methylation_level=ht.methylation_level,
        cpg=ht.cpg,
        genomic_region=ht.genomic_region,
        exomes_coverage=ht.exomes_coverage,
        build_model=cal.build_model.high_or_low_coverage,
        apply_model=cal.apply_model.high_or_low_coverage,
    ).aggregate(
        possible=hl.agg.sum(cal.possible_variants),
        observed=hl.agg.sum(cal.observed_variants[0]),
        expected=hl.agg.sum(ht.expected_variants[0]),
        mu_snp=hl.agg.take(ht.mu_snp, 1)[0],
        rows=hl.agg.count(),
    )
    cells.export(args.out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, help="Output TSV path (.tsv.bgz).")
    parser.add_argument("--test", action="store_true", help="Only chr22.")
    main(parser.parse_args())
