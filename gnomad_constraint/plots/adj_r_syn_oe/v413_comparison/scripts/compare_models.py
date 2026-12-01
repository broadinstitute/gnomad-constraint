"""Print the v4.1.1 and v4.1.3 plateau and coverage models and the preprocessing globals."""

import hail as hl

hl.init(tmp_dir="gs://gnomad-tmp-4day")
for v, root in [
    ("4.1.1", "gs://gnomad/v4.1.1/constraint"),
    ("4.1.3", "gs://gnomad/v4.1.3/constraint_final_fixes"),
]:
    for m in ["plateau", "coverage"]:
        e = hl.experimental.read_expression(f"{root}/models/gnomad.v{v}.{m}.he")
        print(f"MODEL {v} {m}: {hl.eval(e)}", flush=True)
for v, path in [
    (
        "4.1.1",
        "gs://gnomad/v4.1.1/constraint/apply_models/transcript_consequences/gnomad.v4.1.1.per_variant_expected.ht",
    ),
    (
        "4.1.3",
        "gs://gnomad/v4.1.3/constraint_final_fixes/apply_models/transcript_consequences/gnomad.v4.1.3.per_variant_expected.ht",
    ),
]:
    try:
        ht = hl.read_table(path)
        g = hl.eval(ht.globals)
        print(
            f"GLOBALS {v}: "
            + repr(
                {
                    k: g[k]
                    for k in g
                    if k
                    in (
                        "build_models_globals",
                        "apply_models_globals",
                        "calculate_mu_globals",
                        "max_af",
                    )
                }
            ),
            flush=True,
        )
        print(f"SCHEMA {v}: {ht.row.dtype}", flush=True)
    except Exception as err:  # noqa
        print(f"GLOBALS {v}: failed {err}", flush=True)
