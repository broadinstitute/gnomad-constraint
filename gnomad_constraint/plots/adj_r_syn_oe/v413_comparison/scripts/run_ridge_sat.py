"""
One-off: v4.1.3 constraint metrics with the ridge rr and a saturating plateau curve.

Makes the "ridge + saturating curve" run for the v4.1.3 comparison:
``gs://gnomad/v4.1.3/constraint_final_fixes_rr_ridge_sat/``. Submit it to Dataproc with
the code that made the other v4.1.3 runs.

- ``aggregate``: reads the v4.1.3 per-variant expected Table (final_fixes). Each
  variant's expected count is ``possible * line(mu) * coverage correction``, where
  ``line`` is its plateau model group's straight line; this multiplies it by
  ``curve(mu) / line(mu)``, with ``curve(mu) = 1 - exp(-(a + b * mu))`` fit per model
  group (``fit_saturating_curve.py``, passed as ``--params``), so the variant gets
  ``possible * curve(mu) * coverage correction``. The ratio comes from the full-dataset
  (adj) line and is applied to every frequency group, but only the adj group is kept
  for the metrics. Then it aggregates with the pipeline's own
  aggregate_per_variant_expected_ht and the ridge run's rr Table, unchanged (its
  normalization was fit with the straight lines), and writes the result where
  constraint_metrics.py --apply-regional-rr reads the aggregated rr Table.
- ``metrics``: runs constraint_metrics.py's main() for the remaining steps with
  --apply-regional-rr and --directory-post-fix final_fixes_rr_ridge_sat, keeping only the
  full-dataset (adj) frequency group: no downsampling or genetic ancestry metrics.
"""

import argparse
import json

import hail as hl

import gnomad_constraint.pipeline.constraint_metrics as cm
import gnomad_constraint.resources.resource_utils as res_utils
from gnomad_constraint.resources.constants import ADJ_FREQ_META
from gnomad_constraint.utils.constraint import aggregate_per_variant_expected_ht

VERSION = "4.1.3"
POST_FIX = "final_fixes_rr_ridge_sat"


def aggregate(params_path: str, test: bool) -> None:
    """Write the aggregated per-variant expected Table with the curve and ridge rr."""
    hl.init(log="/ridge_sat_aggregate.log", tmp_dir="gs://gnomad-tmp-4day")
    with hl.hadoop_open(params_path) as f:
        params = json.load(f)
    base = res_utils.get_constraint_resources(
        VERSION, False, test, directory_post_fix="final_fixes"
    )
    ridge = res_utils.get_constraint_resources(
        VERSION,
        False,
        test,
        directory_post_fix="final_fixes_rr_ridge",
        apply_regional_rr=True,
    )
    out = res_utils.get_constraint_resources(
        VERSION, False, test, directory_post_fix=POST_FIX, apply_regional_rr=True
    )
    pv = base.aggregate_per_variant_expected.per_variant_apply_ht.ht()
    rr_ht = ridge.aggregate_per_variant_expected.regional_rr_ht.ht()
    path = out.aggregate_by_constraint_groups.apply_ht.path
    print(f"Reading {base.aggregate_per_variant_expected.per_variant_apply_ht.path}")
    print(f"rr Table {ridge.aggregate_per_variant_expected.regional_rr_ht.path}")
    print(f"Writing {path}")
    cm.check_regional_rr_input(pv, rr_ht)

    adj_idx = hl.eval(pv.exomes_freq_meta).index(ADJ_FREQ_META)
    curves = hl.literal(
        {(p["genomic_region"], p["cpg"]): (p["a"], p["b"]) for p in params}
    )
    group = pv.calibrate_mu.apply_model.model_group
    key = hl.tuple([group.genomic_region, group.cpg])
    ab = curves.get(key)
    line = pv.predicted_proportion_observed[adj_idx]
    curve = 1 - hl.exp(-(ab[0] + ab[1] * pv.mu_snp * 1e8))
    mult = hl.if_else(
        hl.or_else(hl.is_defined(ab) & (line > 0), False), curve / line, 1.0
    )

    hl._set_flags(use_new_shuffle="1")
    ht = pv.annotate(expected_variants=pv.expected_variants.map(lambda e: e * mult))
    ht = aggregate_per_variant_expected_ht(ht, regional_rr_ht=rr_ht)
    ht = ht.annotate_globals(
        plateau_curve_globals=hl.struct(
            curve="1 - exp(-(a + b * mu * 1e8)) per plateau model group, replacing the"
            " straight line; ratio from the adj line applied to every frequency group",
            params=json.dumps(params),
        )
    )
    ht.write(path, overwrite=False)
    hl._set_flags(use_new_shuffle=None)


def metrics(test: bool) -> None:
    """Run constraint_metrics.py's remaining steps, for the adj frequency group only."""
    compute = cm.compute_constraint_metrics

    def compute_adj_only(ht: hl.Table, **kwargs) -> hl.Table:
        meta = hl.eval(ht.exomes_freq_meta)
        i = meta.index(ADJ_FREQ_META)
        ht = ht.annotate(
            constraint_groups=ht.constraint_groups.map(
                lambda x: x.annotate(oe_info=hl.array([x.oe_info[i]]))
            )
        )
        ht = ht.annotate_globals(exomes_freq_meta=ht.exomes_freq_meta[i : i + 1])
        return compute(ht=ht.repartition(2000), **kwargs)

    cm.compute_constraint_metrics = compute_adj_only
    args = cm.get_script_argument_parser().parse_args(
        (["--test"] if test else [])
        + [
            "--version",
            VERSION,
            "--directory-post-fix",
            POST_FIX,
            "--apply-regional-rr",
            "--aggregate-by-constraint-groups",
            "--compute-constraint-metrics",
            "--prepare-release",
            "--export-release-tsv",
        ]
    )
    cm.main(args)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("step", choices=["aggregate", "metrics"])
    p.add_argument("--params", help="GCS path of saturating_curve_v4.1.3.json.")
    p.add_argument(
        "--test", action="store_true", help="Use the --test (chr20, chrX, chrY) runs."
    )
    a = p.parse_args()
    if a.step == "aggregate":
        aggregate(a.params, a.test)
    else:
        metrics(a.test)
