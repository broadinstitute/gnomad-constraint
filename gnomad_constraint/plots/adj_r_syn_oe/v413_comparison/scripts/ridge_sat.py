"""
Compare the ridge run with ridge plus a saturating plateau curve (``run_ridge_sat.py``).

The curve run replaces each plateau model group's straight line with
``1 - exp(-(a + b * mu))`` (``fit_saturating_curve.py``) and keeps the ridge rr. Figure
``figures/rr/fig14_ridge_sat.png``:

- **a:** autosomal high-coverage training contexts, pooled into mutation-rate bins:
  observed over what the straight line and the curve predict;
- **b:** synonymous o/e by mutation class in the 300 control genes of
  ``../syn_outliers/scripts/per_variant_analysis.py``, with each run's expected counts
  (the curve's per variant: ridge's expected times curve over line, which matches the
  release for every gene);
- **c:** synonymous o/e by LOEUF decile (the ridge run's deciles);
- **d:** LOEUF change from ridge to ridge plus the curve, by LOEUF decile.

Also writes ``figures/numbers_ridge_sat.json`` and ``data/ridge_sat_by_class.tsv`` (the
summary behind b, used when the per-variant export isn't there). Run from the report
folder: ``python scripts/ridge_sat.py``.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from analysis import (  # noqa: E402
    AUTOSOMES,
    HISTONE,
    KEY,
    load_training,
    mane,
    ols,
    syn_z,
)
from report_style import (  # noqa: E402
    AQUA,
    BLUE,
    MUTED,
    SECONDARY,
    apply,
    boot_ci,
    finish,
    note,
    panel,
    save,
)
from scipy.stats import chi2  # noqa: E402

DATA = Path("data")
FIG = Path("figures")
CURVE = DATA / "saturating_curve_v4.1.3.json"
CLASS_SUMMARY = DATA / "ridge_sat_by_class.tsv"
PER_VARIANT = Path("../syn_outliers/data/per_variant_breakdown.tsv.bgz")
PER_VARIANT_GENES = Path("../syn_outliers/data/per_variant_genes.tsv")
RUNS = {
    "rr_ridge": ("ridge 0.3", BLUE, "o"),
    "rr_ridge_sat": ("ridge + curve", AQUA, "D"),
}
"""Runs compared: label, colour (the validated palette's slots 1 and 3) and marker."""
MU_BINS = [0.08, 0.13, 0.2, 0.3, 0.45, 0.7, 1.3, 4, 16]
"""Mutation-rate bins (× 1e-8) for panel a; the last two hold the CpG contexts."""
CLASSES = [
    "transversion",
    "non-CpG transition",
    "CpG transition, low methylation",
    "CpG transition, methylated",
]
NUM = {}


def load_release(release_dir: str, run: str) -> pd.DataFrame:
    """Ensembl MANE Select rows of one run's slim release table."""
    df = pd.read_csv(
        Path(release_dir) / f"{run}.tsv.bgz",
        sep="\t",
        compression="gzip",
        low_memory=False,
        na_values=["NA"],
        keep_default_na=False,
    )
    df["gene_flags"] = df.gene_flags.fillna("")
    return df[mane(df)].set_index(KEY)


def poisson_ci(o: float, e: float) -> tuple:
    """95% interval of ``o / e`` for a Poisson count ``o``."""
    lo = chi2.ppf(0.025, 2 * o) / 2 / e if o else 0.0
    return lo, chi2.ppf(0.975, 2 * (o + 1)) / 2 / e


def curve(params: dict, region: str, cpg: bool, mu: np.ndarray) -> np.ndarray:
    """Evaluate one plateau model group's saturating curve at mutation rates ``mu``."""
    a, b = params[(region, cpg)]
    return 1 - np.exp(-(a + b * np.asarray(mu) * 1e8))


def plateau(params: dict) -> pd.DataFrame:
    """Observed over the line's and the curve's prediction for each training context."""
    df = load_training("v4.1.3")
    bm = df.build_model
    rows = []
    for cpg in (False, True):
        g = df[
            bm.str.contains('"high"')
            & bm.str.contains(f'"cpg":{str(cpg).lower()}')
            & bm.str.contains("autosome_or_par")
        ]
        p = (
            g.groupby(["context", "ref", "alt", "methylation_level"])
            .agg(
                obs=("obs", "sum"),
                pos=("possible_variants", "sum"),
                mu=("mu_snp", "first"),
            )
            .reset_index()
        )
        intercept, slope = ols(p)
        p["line"] = p.pos * (intercept + slope * p.mu)
        p["curve"] = p.pos * curve(params, "autosome_or_par", cpg, p.mu)
        p["cpg"] = cpg
        rows.append(p)
    return pd.concat(rows)


def by_class(params: dict) -> pd.DataFrame:
    """Synonymous observed and each run's expected by mutation class, control genes."""
    if not PER_VARIANT.exists():
        return pd.read_csv(CLASS_SUMMARY, sep="\t")
    v = pd.read_csv(PER_VARIANT, sep="\t", compression="gzip")
    roles = pd.read_csv(PER_VARIANT_GENES, sep="\t")[["transcript", "role"]]
    v = v.merge(roles, on="transcript", validate="many_to_one")
    v = v[(v.role == "control") & (v.annotation == "synonymous_variant")].copy()
    ab = np.array([params[("autosome_or_par", bool(c))] for c in v.cpg])
    c = 1 - np.exp(-(ab[:, 0] + ab[:, 1] * v.mu_snp * 1e8))
    v["exp_rr_ridge"] = v.expected * v.rr
    v["exp_rr_ridge_sat"] = v.exp_rr_ridge * np.where(v.ppo > 0, c / v.ppo, 1.0)
    ti = (v.ref + v.alt).isin(["CT", "GA", "TC", "AG"])
    v["class"] = np.select(
        [v.cpg & ti & (v.methylation_level >= 2), v.cpg & ti, ti],
        [CLASSES[3], CLASSES[2], CLASSES[1]],
        CLASSES[0],
    )
    out = (
        v.groupby("class")
        .agg(
            observed=("observed", "sum"),
            exp_rr_ridge=("exp_rr_ridge", "sum"),
            exp_rr_ridge_sat=("exp_rr_ridge_sat", "sum"),
            sites=("observed", "size"),
        )
        .reset_index()
    )
    out.to_csv(CLASS_SUMMARY, sep="\t", index=False, float_format="%.3f")
    return out


def totals(d: dict) -> None:
    """Record totals, noise and outliers of each run."""
    base = d["baseline"]
    f = base[["chromosome", "gene_flags", "syn.obs", "syn.exp"]].rename(
        columns={"syn.obs": "obs", "syn.exp": "exp_baseline"}
    )
    for run in RUNS:
        f[f"exp_{run}"] = d[run]["syn.exp"]
    f = f.dropna()
    f = f[(f[[c for c in f if c.startswith("exp_")]] > 0).all(axis=1)]
    gene = f.index.get_level_values("gene").to_series(index=f.index).fillna("")
    no_flag = (f.gene_flags == "") & ~gene.str.match(HISTONE)
    f["core"] = (
        f.chromosome.isin(AUTOSOMES) & (f.gene_flags == "") & (f.exp_baseline >= 20)
    )
    everything = pd.Series(True, index=f.index)
    for run in RUNS:
        r = d[run]
        z = pd.Series(syn_z(f, run, everything), index=f.index)
        NUM[run] = {
            g: round(float(r[f"{g}.obs"].sum() / r[f"{g}.exp"].sum()), 4)
            for g in ("syn", "mis", "lof")
        } | {
            "noise core": round(float(np.mean(syn_z(f, run, f.core) ** 2)), 3),
            "noise all": round(float(np.mean(z**2)), 3),
            "unflagged excess outliers": int(((z > 8) & no_flag).sum()),
            "outliers": int((z.abs() > 8).sum()),
        }
    NUM["syn_sets"] = {"all": int(len(f)), "core": int(f.core.sum())}


def main(release_dir: str) -> None:
    """Draw the figure and write the numbers."""
    params = {
        (p["genomic_region"], p["cpg"]): (p["a"], p["b"])
        for p in json.load(open(CURVE))
    }
    d = {r: load_release(release_dir, r) for r in ["baseline", *RUNS]}
    totals(d)
    apply()
    fig, axes = plt.subplots(2, 2, figsize=(13, 10.5))
    fig.subplots_adjust(wspace=0.28, hspace=0.42)

    # a. The plateau: training contexts pooled into mutation-rate bins.
    ax = axes[0, 0]
    p = plateau(params)
    p["bin"] = pd.cut(p.mu * 1e8, MU_BINS)
    NUM["plateau"] = {}
    for j, (col, run, label) in enumerate(
        [("line", "rr_ridge", "straight line"), ("curve", "rr_ridge_sat", "curve")]
    ):
        _, colour, marker = RUNS[run]
        for cpg, g in p.groupby("cpg"):
            b = g.groupby("bin", observed=True).agg(
                obs=("obs", "sum"), pred=(col, "sum"), pos=("pos", "sum")
            )
            b["mu"] = g.groupby("bin", observed=True).apply(
                lambda x: np.exp(np.average(np.log(x.mu * 1e8), weights=x.pos)),
                include_groups=False,
            )
            ci = np.array([poisson_ci(o, e) for o, e in zip(b.obs, b.pred)])
            xs = b.mu * (1.04 if j else 1 / 1.04)
            ax.vlines(xs, ci[:, 0], ci[:, 1], color=colour, lw=1.5, zorder=2)
            ax.plot(
                xs,
                b.obs / b.pred,
                marker,
                ms=7,
                ls="-",
                lw=1,
                color=colour,
                markerfacecolor="white" if cpg else colour,
                markeredgewidth=1.5,
                zorder=3,
                label=f"{label}, {'CpG' if cpg else 'non-CpG'}",
            )
            NUM["plateau"][f"{col}, {'CpG' if cpg else 'non-CpG'}"] = dict(
                zip(
                    [f"{i.left}-{i.right}" for i in b.index],
                    (b.obs / b.pred).round(3).tolist(),
                )
            )
    ax.axhline(1, color=SECONDARY, lw=1, ls="--", zorder=1)
    ax.set_xscale("log")
    ax.set_xlabel("mutation rate (× 10⁻⁸)")
    ax.set_ylabel("observed / predicted")
    ax.legend(loc="lower right", fontsize=11, handletextpad=0.3)
    panel(ax, "a", "The plateau, by mutation rate")
    finish(ax, grid=None)

    # b. By mutation class in the control genes.
    ax = axes[0, 1]
    c = by_class(params).set_index("class").reindex(CLASSES)
    x = np.arange(len(CLASSES))
    NUM["by_class"] = {}
    for j, (run, (label, colour, marker)) in enumerate(RUNS.items()):
        e = c[f"exp_{run}"]
        oe = c.observed / e
        ci = np.array([poisson_ci(o, ee) for o, ee in zip(c.observed, e)])
        xs = x + (j - 0.5) * 0.25
        ax.vlines(xs, ci[:, 0], ci[:, 1], color=colour, lw=1.5)
        ax.plot(xs, oe, marker, ms=8, color=colour, ls="none", label=label)
        NUM["by_class"][run] = dict(zip(CLASSES, oe.round(3).tolist()))
    ax.axhline(1, color=SECONDARY, lw=1, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(
        [
            "transversion",
            "non-CpG\ntransition",
            "CpG ti,\nlow methyl.",
            "CpG ti,\nmethylated",
        ]
    )
    ax.set_ylabel("synonymous o/e")
    ax.legend(loc="upper right", fontsize=12)
    note(ax, "300 control genes", x=0.02, y=0.06, ha="left")
    panel(ax, "b", "By mutation class")
    finish(ax, grid=None)

    # c. Synonymous o/e by LOEUF decile.
    ax = axes[1, 0]
    ridge = d["rr_ridge"]
    dec = ridge["lof.oe_ci.upper_bin_decile"].dropna()
    NUM["syn_oe_by_decile"] = {}
    for j, (run, (label, colour, marker)) in enumerate(RUNS.items()):
        r = d[run].loc[dec.index]
        g = r.groupby(dec.values).agg(o=("syn.obs", "sum"), e=("syn.exp", "sum"))
        ci = np.array([poisson_ci(o, e) for o, e in zip(g.o, g.e)])
        xs = g.index.values + (j - 0.5) * 0.2
        ax.vlines(xs, ci[:, 0], ci[:, 1], color=colour, lw=1.5)
        ax.plot(xs, g.o / g.e, marker, ms=7, color=colour, ls="-", lw=1, label=label)
        NUM["syn_oe_by_decile"][run] = (g.o / g.e).round(3).tolist()
    ax.axhline(1, color=SECONDARY, lw=1, ls="--")
    ax.set_xticks(range(10))
    ax.set_xlabel("LOEUF decile (ridge)")
    ax.set_ylabel("synonymous o/e")
    ax.legend(loc="upper left", fontsize=12)
    panel(ax, "c", "Synonymous o/e by LOEUF decile")
    finish(ax, grid=None)

    # d. LOEUF change by decile.
    ax = axes[1, 1]
    sat = d["rr_ridge_sat"].loc[dec.index, "lof.oe_ci.upper"]
    change = 100 * (sat / ridge.loc[dec.index, "lof.oe_ci.upper"] - 1)
    meds, los, his = [], [], []
    for k in range(10):
        v = change[dec.values == k].dropna().values
        lo, hi = boot_ci(v)
        meds.append(np.median(v))
        los.append(np.percentile(v, 5))
        his.append(np.percentile(v, 95))
        ax.vlines(k, lo, hi, color=AQUA, lw=3)
    ax.vlines(range(10), los, his, color=MUTED, lw=1)
    ax.plot(range(10), meds, "D", ms=7, color=AQUA, zorder=3)
    ax.axhline(0, color=SECONDARY, lw=1, ls="--")
    moved = d["rr_ridge_sat"].loc[dec.index, "lof.oe_ci.upper_bin_decile"] != dec
    note(
        ax,
        f"median {np.median(change.dropna()):+.1f}%\n"
        f"{int(moved.sum()):,} of {len(dec):,} change decile\n"
        "grey: 5-95% of transcripts",
        x=0.02,
        y=0.96,
        ha="left",
    )
    ax.set_xticks(range(10))
    ax.set_xlabel("LOEUF decile (ridge)")
    ax.set_ylabel("LOEUF change (%)")
    panel(ax, "d", "LOEUF, ridge + curve vs ridge")
    finish(ax, grid=None)
    NUM["loeuf_change"] = {
        "median by decile": [round(float(m), 2) for m in meds],
        "median": round(float(np.median(change.dropna())), 2),
        "5-95%": [round(float(np.percentile(change.dropna(), q)), 2) for q in (5, 95)],
        "change decile": int(moved.sum()),
        "ranked": int(len(dec)),
    }
    save(fig, FIG / "rr" / "fig14_ridge_sat.png")
    with open(FIG / "numbers_ridge_sat.json", "w") as f:
        json.dump(NUM, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--release-dir",
        default="../../v413_comparison/data",
        help="Folder with the slim release exports.",
    )
    main(p.parse_args().release_dir)
