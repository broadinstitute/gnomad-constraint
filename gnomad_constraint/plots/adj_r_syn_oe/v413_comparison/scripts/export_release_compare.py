"""Export slim per-transcript tables of the v4.1.2 release and the v4.1.3 runs."""

import argparse
import json

import hail as hl

RUNS = {
    "v4.1.2": "gs://gnomad/v4.1.2/constraint/release/gnomad.v4.1.2.constraint_metrics.ht",
    "baseline": "gs://gnomad/v4.1.3/constraint_final_fixes/release/gnomad.v4.1.3.constraint_metrics.ht",
    "rr_ridge": "gs://gnomad/v4.1.3/constraint_final_fixes_rr_ridge/release/gnomad.v4.1.3.constraint_metrics.rr.ht",
    "rr_gnocchi": "gs://gnomad/v4.1.3/constraint_final_fixes_rr_gnocchi/release/gnomad.v4.1.3.constraint_metrics.rr.ht",
    "rr_adj_r": "gs://gnomad/v4.1.3/constraint_final_fixes_rr_adj_r/release/gnomad.v4.1.3.constraint_metrics.rr.ht",
    "rr_ridge_sat": "gs://gnomad/v4.1.3/constraint_final_fixes_rr_ridge_sat/release/gnomad.v4.1.3.constraint_metrics.rr.ht",
}
TOP = [
    "gene",
    "gene_id",
    "transcript",
    "canonical",
    "mane_select",
    "transcript_type",
    "chromosome",
    "start_position",
    "end_position",
    "cds_length",
    "gene_flags",
    "constraint_flags",
    "gene_quality_metrics.exome_prop_bp_AN90",
    "gene_quality_metrics.exome_mean_AS_MQ",
    "gene_quality_metrics.exome_prop_segdup",
    "gene_quality_metrics.exome_prop_LCR",
]
GROUP = [
    "mu",
    "possible",
    "obs",
    "exp",
    "oe",
    "z_raw",
    "z_score",
    "oe_ci.lower",
    "oe_ci.upper",
]
EXTRA = {
    "lof": [
        "oe_ci.upper_rank",
        "oe_ci.upper_bin_decile",
        "oe_ci.upper_bin_sextile",
        "oe_ci.upper_bin_percentile",
        "pLI",
    ],
    "lof_hc_lc": ["pLI"],
}


def main(args: argparse.Namespace) -> None:
    """Export each run's slim table, schema, and globals."""
    hl.init(tmp_dir="gs://gnomad-tmp-4day")
    meta = {}
    for run, path in RUNS.items():
        if args.runs and run not in args.runs:
            continue
        ht = hl.read_table(path)
        meta[run] = {
            "path": path,
            "key": list(ht.key),
            "row_schema": str(ht.row.dtype),
            "globals": repr(hl.eval(ht.globals)),
        }
        ft = ht.key_by().flatten()
        wanted = TOP + [
            f"{g}.{f}"
            for g in ["syn", "mis", "lof_hc_lc", "lof"]
            for f in GROUP + EXTRA.get(g, [])
        ]
        cols = [c for c in wanted if c in ft.row]
        meta[run]["missing_columns"] = [c for c in wanted if c not in ft.row]
        ft = ft.select(*cols)
        for c in ["gene_flags", "constraint_flags"]:
            if c in ft.row:
                ft = ft.annotate(**{c: hl.delimit(hl.sorted(hl.array(ft[c])), "|")})
        ft.export(f"{args.out}/{run}.tsv.bgz")
        print(run, "done", meta[run]["missing_columns"], flush=True)
    with hl.hadoop_open(f"{args.out}/meta.json", "w") as f:
        json.dump(meta, f, indent=1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="gs://gnomad-tmp-4day/jg_v413_comparison")
    parser.add_argument("--runs", nargs="*", help="Runs to export; default all.")
    main(parser.parse_args())
