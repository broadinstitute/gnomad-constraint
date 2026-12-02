r"""
Export per-variant observed and expected counts for a few synonymous outlier genes.

For the genes in ``--genes`` (a TSV with ``gene``, ``transcript``, ``chromosome``,
``start_position``, ``end_position`` and ``role``; written by
``per_variant_analysis.py --write-genes``), reads the v4.1.3 per-variant expected Table
(final_fixes) and keeps each gene's MANE Select synonymous variants, and its missense
variants for the ``target`` genes. For each variant it exports the mutation context,
methylation level, observed and expected counts of the full dataset (adj), the plateau
model's predicted proportion observed, the regional rr for the variant's window and
context of the ridge and Gnocchi-way runs, its legacy ``adj_r`` and ``syn_adj_r``, the
exome coverage metric, the GC share of the 101 bp around it, and whether it is in a
low-complexity region or a segmental duplication.

Submit to Dataproc with the code that made the v4.1.3 runs, for example::

    hailctl dataproc submit <cluster> per_variant_breakdown.py --pyfiles pyfiles.zip \\
        -- --genes gs://.../genes.tsv --out gs://.../variants.tsv.bgz

The local half of the analysis is ``per_variant_analysis.py``.
"""

import argparse

import hail as hl
from gnomad.resources.config import (
    GnomadPublicResourceSource,
    gnomad_public_resource_configuration,
)
from gnomad.resources.grch38.reference_data import lcr_intervals, seg_dup_intervals

import gnomad_constraint.resources.resource_utils as res_utils
from gnomad_constraint.resources.constants import ADJ_FREQ_META

VERSION = "4.1.3"
FASTA = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
"""GRCh38 reference sequence (with a ``.fai`` index next to it) for the GC share."""
GC_FLANK = 50
"""Bases on each side of a variant counted for its GC share."""


def main(genes_path: str, out_path: str) -> None:
    """Export the per-variant rows of the genes in ``genes_path``."""
    hl.init(log="/per_variant_breakdown.log", tmp_dir="gs://gnomad-tmp-4day")
    gnomad_public_resource_configuration.source = (
        GnomadPublicResourceSource.GOOGLE_CLOUD_PUBLIC_DATASETS
    )
    rg = hl.get_reference("GRCh38")
    rg.add_sequence(FASTA, f"{FASTA}.fai")

    genes = hl.import_table(genes_path, impute=True).collect()
    targets = {g.transcript for g in genes if g.role == "target"}
    transcripts = {g.transcript for g in genes}
    intervals = [
        hl.Interval(
            hl.Locus(g.chromosome, int(g.start_position), "GRCh38"),
            hl.Locus(g.chromosome, int(g.end_position), "GRCh38"),
            includes_end=True,
        )
        for g in genes
    ]

    base = res_utils.get_constraint_resources(
        VERSION, False, False, directory_post_fix="final_fixes"
    )
    ridge = res_utils.get_constraint_resources(
        VERSION,
        False,
        False,
        directory_post_fix="final_fixes_rr_ridge",
        apply_regional_rr=True,
    )
    gnocchi = res_utils.get_constraint_resources(
        VERSION,
        False,
        False,
        directory_post_fix="final_fixes_rr_gnocchi",
        apply_regional_rr=True,
    )
    ht = base.aggregate_per_variant_expected.per_variant_apply_ht.ht()
    rr_ht = ridge.aggregate_per_variant_expected.regional_rr_ht.ht()
    rr_gnocchi_ht = gnocchi.aggregate_per_variant_expected.regional_rr_ht.ht()
    print(f"Per-variant Table key: {list(ht.key)}; row fields: {list(ht.row)}")
    if list(ht.key)[0] == "locus":
        ht = hl.filter_intervals(ht, intervals)
    else:
        ht = ht.filter(hl.literal(intervals).any(lambda i: i.contains(ht.locus)))
    if "calibrate_mu" in ht.row:
        ht = ht.annotate(**ht.calibrate_mu)
    syn = ht.annotation == "synonymous_variant"
    mis = (ht.annotation == "missense_variant") & hl.literal(targets).contains(
        ht.transcript
    )
    ht = ht.filter(hl.literal(transcripts).contains(ht.transcript) & (syn | mis))

    adj = hl.eval(ht.exomes_freq_meta).index(ADJ_FREQ_META)
    seq = hl.get_sequence(
        ht.locus.contig,
        ht.locus.position,
        before=GC_FLANK,
        after=GC_FLANK,
        reference_genome="GRCh38",
    ).upper()
    gc = hl.len(seq.replace("[^GC]", "")) / hl.len(seq)
    missing = hl.missing(hl.tfloat64)
    ht = ht.select(
        "gene",
        "transcript",
        "annotation",
        "context",
        "ref",
        "alt",
        "methylation_level",
        "cpg",
        "mu_snp",
        possible=ht.possible_variants,
        observed=ht.observed_variants[adj],
        expected=ht.expected_variants[adj],
        ppo=ht.predicted_proportion_observed[adj],
        rr=hl.or_else(rr_ht[ht.locus].adj_r.get(ht.context), 1.0),
        rr_gnocchi=hl.or_else(rr_gnocchi_ht[ht.locus].adj_r.get(ht.context), 1.0),
        adj_r=ht.adj_r,
        syn_adj_r=ht.syn_adj_r,
        coverage=ht.exomes_coverage if "exomes_coverage" in ht.row else missing,
        gc=gc,
        lcr=hl.is_defined(lcr_intervals.ht()[ht.locus]),
        segdup=hl.is_defined(seg_dup_intervals.ht()[ht.locus]),
    )
    ht.export(out_path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--genes", required=True, help="TSV of genes (see above).")
    p.add_argument("--out", required=True, help="Output TSV path (.tsv.bgz).")
    a = p.parse_args()
    main(a.genes, a.out)
