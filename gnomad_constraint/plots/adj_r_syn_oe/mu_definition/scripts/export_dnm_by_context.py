r"""
Count the Satterstrom 2026 synonymous SNV DNMs per mutation context, on Dataproc.

The DNM files hold sample-level data, so they are read on the cluster only. This writes
the per-context counts that ``mu_definition.py`` reads (``data/dnm_by_context.tsv``):
autosomal SNVs the files mark as synonymous (``isSyn``, not ``isIndel``), with the
trinucleotide context from the GRCh38 reference written with an A or C reference, as in
the training Table, counted per cohort file (ASD, DDD). DNMs whose reference base
doesn't match, or whose context has an N, are counted in the log and left out.

Submit with::

    hailctl dataproc submit <cluster> export_dnm_by_context.py --pyfiles pyfiles.zip \\
        -- --out gs://gnomad-tmp-4day/<user>/mu_definition/dnm_by_context.tsv
"""

import argparse
import logging

import hail as hl

from gnomad_constraint.resources.resource_utils import get_dnm_cohort_resources

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("export_dnm_by_context")
logger.setLevel(logging.INFO)

FASTA = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
"""GRCh38 reference sequence, with a ``.fai`` index next to it."""
FILES = {"ASD": "satterstrom_2026_asd", "DDD": "satterstrom_2026_ddd"}
"""Cohort file label in the output, and its key in ``get_dnm_cohort_resources``."""
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def load(label: str, path: str) -> hl.Table:
    """Import one Satterstrom file and keep its autosomal synonymous SNVs."""
    ht = hl.import_table(path, delimiter=",", quote='"', force=True, missing="")
    ht = ht.filter((ht.isSyn.upper() == "TRUE") & (ht.isIndel.upper() == "FALSE"))
    v = ht.Variant.split(":")
    ht = ht.select(chrom=v[0], pos=hl.int(v[1]), ref=v[2], alt=v[3], file=label)
    autosomes = hl.literal({f"chr{i}" for i in range(1, 23)})
    return ht.filter(
        autosomes.contains(ht.chrom) & (hl.len(ht.ref) == 1) & (hl.len(ht.alt) == 1)
    )


def main(out: str) -> None:
    """Count the DNMs per context and cohort file, and export the counts."""
    hl.init(log="/export_dnm_by_context.log", tmp_dir="gs://gnomad-tmp-4day")
    rg = hl.get_reference("GRCh38")
    rg.add_sequence(FASTA, f"{FASTA}.fai")
    paths = get_dnm_cohort_resources()
    ht = hl.Table.union(*[load(k, paths[v]) for k, v in FILES.items()])
    ctx = hl.get_sequence(
        ht.chrom, ht.pos, before=1, after=1, reference_genome="GRCh38"
    ).upper()
    comp = hl.literal(COMPLEMENT)
    flip = hl.literal({"G", "T"}).contains(ht.ref)
    ht = ht.annotate(
        ok=(ctx[1] == ht.ref) & ~ctx.matches("[^ACGT]") & comp.contains(ht.alt),
        context=hl.if_else(
            flip, comp.get(ctx[2]) + comp.get(ctx[1]) + comp.get(ctx[0]), ctx
        ),
        alt_c=hl.if_else(flip, comp.get(ht.alt), ht.alt),
    )
    dropped = ht.aggregate(hl.agg.count_where(~ht.ok))
    logger.info("DNMs dropped (reference mismatch or N): %d", dropped)
    ht = ht.filter(ht.ok)
    counts = ht.group_by(ht.context, ref=ht.context[1], alt=ht.alt_c).aggregate(
        **{f"dnm_{k}": hl.agg.count_where(ht.file == k) for k in FILES}
    )
    counts.export(out)
    logger.info("Wrote %s", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, help="Output TSV path.")
    main(p.parse_args().out)
