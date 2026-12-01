"""Export per-transcript, per-context counts of the v4.1.3 per-variant expected Table.

Run on Dataproc (Hail only, no package imports). Like ``export_cells_by_csq.py``, but
keyed by transcript, for the between-gene spread within each context and for gene-level
O/E under the saturating curves. Keeps autosomal and PAR rows in Ensembl MANE Select
transcripts, in three consequence groups (``syn``: synonymous; ``mis``: missense;
``lof``: LOFTEE HC stop gained, splice donor or splice acceptor, as in the release's
``lof``), and sums per transcript, consequence, context, ref, alt, methylation level and
coverage class (``high``: the ``apply_model`` class is high):

- ``possible`` and ``observed``: the calibration counts in ``calibrate_mu``;
- ``expected``: the released expected count, ``expected_variants[0]``, which includes
  the coverage correction, so it can be rescaled by the curve ÷ line ratio of its
  context to get the expected count under the saturating curves.
"""

import argparse

import hail as hl

PER_VARIANT_EXPECTED = (
    "gs://gnomad/v4.1.3/constraint_final_fixes/apply_models/transcript_consequences/"
    "gnomad.v4.1.3.per_variant_expected.ht"
)
PLOF = ["stop_gained", "splice_donor_variant", "splice_acceptor_variant"]


def main(args: argparse.Namespace) -> None:
    """Write the per-transcript counts TSV."""
    hl.init(tmp_dir="gs://gnomad-tmp-4day", log="/tmp/export_cells_by_transcript.log")
    ht = hl.read_table(PER_VARIANT_EXPECTED)
    if args.test:
        ht = hl.filter_intervals(ht, [hl.parse_locus_interval("chr22", "GRCh38")])
    csq = (
        hl.case()
        .when(ht.annotation == "synonymous_variant", "syn")
        .when(ht.annotation == "missense_variant", "mis")
        .when(
            hl.literal(set(PLOF)).contains(ht.annotation)
            & (hl.or_else(ht.modifier, "") == "HC"),
            "lof",
        )
        .or_missing()
    )
    ht = ht.annotate(csq=csq)
    ht = ht.filter(
        hl.or_else(ht.mane_select, False)
        & ht.transcript.startswith("ENST")
        & (ht.genomic_region == "autosome_or_par")
        & hl.is_defined(ht.csq)
        & (ht.calibrate_mu.possible_variants > 0)
    )
    cal = ht.calibrate_mu
    cells = ht.group_by(
        transcript=ht.transcript,
        csq=ht.csq,
        context=ht.context,
        ref=ht.ref,
        alt=ht.alt,
        methylation_level=ht.methylation_level,
        cpg=ht.cpg,
        high=cal.apply_model.high_or_low_coverage == "high",
    ).aggregate(
        gene=hl.agg.take(ht.gene, 1)[0],
        possible=hl.agg.sum(cal.possible_variants),
        observed=hl.agg.sum(cal.observed_variants[0]),
        expected=hl.agg.sum(ht.expected_variants[0]),
        mu_snp=hl.agg.take(ht.mu_snp, 1)[0],
    )
    cells.export(args.out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, help="Output TSV path (.tsv.bgz).")
    parser.add_argument("--test", action="store_true", help="Only chr22.")
    main(parser.parse_args())
