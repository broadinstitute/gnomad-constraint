"""
Compare the ridge run with ridge plus a saturating plateau curve (``run_ridge_sat.py``).

The curve run replaces each plateau model group's straight line with
``1 - exp(-(a + b * mu))`` (``fit_saturating_curve.py``) and keeps the ridge rr.
``figures/rr/fig14_plateau_fits.png`` shows the two fits on the training sites
(``plateau_figure``). Figure ``figures/rr/fig14_ridge_sat.png``:

- **a:** autosomal high-coverage training contexts, pooled into mutation-rate bins:
  observed over what the straight line and the curve predict;
- **b:** synonymous o/e of the least mutable sites against the share of sites included
  (D(-mu) of ``../mu_calibration``: 1 minus this at 5%), in the 300 control genes of
  ``../syn_outliers/scripts/per_variant_analysis.py``;
- **c:** synonymous o/e by substitution type in the same genes, ordered by mutation rate;
- **d, e:** synonymous o/e by LOEUF decile (the ridge run's) and by s_het decile;
- **f:** LOEUF change from ridge to ridge plus the curve, by LOEUF decile;
- **g:** per transcript, how much the curve changes the expected count of synonymous,
  missense and pLoF variants, and of missense and pLoF relative to synonymous.

b and c use each run's per-variant expected counts: ridge's from the per-variant export,
and the curve's as ridge's times curve over line, which matches the release for every
gene. They're summarised into ``data/ridge_sat_by_substitution.tsv`` and
``data/ridge_sat_least_mutable.tsv``, which the figure uses when the per-variant export
isn't there. Also writes ``figures/numbers_ridge_sat.json``. Run from the report folder:
``python scripts/ridge_sat.py``.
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
    read_shet,
    syn_z,
)
from report_style import (  # noqa: E402
    AQUA,
    BLUE,
    INK,
    MUTED,
    ORANGE,
    RED,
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
SUB_SUMMARY = DATA / "ridge_sat_by_substitution.tsv"
LEAST_SUMMARY = DATA / "ridge_sat_least_mutable.tsv"
PER_VARIANT = Path("../syn_outliers/data/per_variant_breakdown.tsv.bgz")
PER_VARIANT_GENES = Path("../syn_outliers/data/per_variant_genes.tsv")
RUNS = {
    "rr_ridge": ("ridge 2000", BLUE, "o"),
    "rr_ridge_sat": ("ridge + curve", AQUA, "D"),
}
"""Runs compared: label, colour (the validated palette's slots 1 and 3) and marker."""
METH_C = {0: "#9fe0c8", 1: AQUA, 2: "#0f6b4a"}
"""CpG methylation level colours, as in the mu calibration report."""
NO_RR = ["line_no_rr", "curve_no_rr"]
"""Expected counts without rr, straight line and curve, recorded for D(-mu) only."""
LOEUF_CUT = 0.6
"""LOEUF below which a gene is usually called constrained (panel f)."""
MU_BINS = [0.08, 0.13, 0.2, 0.3, 0.45, 0.7, 1.3, 4, 16]
"""Mutation-rate bins (× 1e-8) for panel a; the last two hold the CpG contexts."""
SHARES = np.unique(np.r_[np.geomspace(0.005, 1, 40), 0.05, 0.95])
"""Shares of sites, least mutable first, at which panel b's o/e is taken (5% and 95%
exactly, for D(-mu) and D(+mu))."""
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
    return pd.concat(rows, ignore_index=True)


def substitution(v: pd.DataFrame) -> pd.Series:
    """
    Label each variant's substitution with an A or C reference, with CpG C>T apart.

    These are the names the mu calibration report uses (A>C, A>G, A>T, C>A, C>G, C>T).
    """
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    flip = v.ref.isin(["G", "T"])
    sub = (
        v.ref.where(~flip, v.ref.map(comp)) + ">" + v.alt.where(~flip, v.alt.map(comp))
    )
    return sub.where(~((sub == "C>T") & v.cpg), "CpG C>T")


def control_sites(params: dict) -> tuple:
    """Summarise the control genes' synonymous sites by substitution and by mu rank."""
    if not PER_VARIANT.exists():
        return pd.read_csv(SUB_SUMMARY, sep="\t"), pd.read_csv(LEAST_SUMMARY, sep="\t")
    v = pd.read_csv(PER_VARIANT, sep="\t", compression="gzip")
    roles = pd.read_csv(PER_VARIANT_GENES, sep="\t")[["transcript", "role"]]
    v = v.merge(roles, on="transcript", validate="many_to_one")
    v = v[(v.role == "control") & (v.annotation == "synonymous_variant")].copy()
    c = np.array(
        [curve(params, "autosome_or_par", bool(g), m) for g, m in zip(v.cpg, v.mu_snp)]
    )
    v["exp_rr_ridge"] = v.expected * v.rr
    v["exp_rr_ridge_sat"] = v.exp_rr_ridge * np.where(v.ppo > 0, c / v.ppo, 1.0)
    # Without rr too, to show how little rr moves D(-mu).
    v["exp_line_no_rr"] = v.expected
    v["exp_curve_no_rr"] = v.expected * np.where(v.ppo > 0, c / v.ppo, 1.0)
    v["sub"] = substitution(v)
    exps = [f"exp_{run}" for run in [*RUNS, *NO_RR]]
    subs = (
        v.groupby("sub")
        .agg(
            observed=("observed", "sum"),
            **{e: (e, "sum") for e in exps},
            mu=("mu_snp", "median"),
            sites=("observed", "size"),
        )
        .reset_index()
    )
    v = v.sort_values("mu_snp")
    cum = v[["observed", "possible", *exps]].cumsum()
    share = cum.possible / cum.possible.iloc[-1]
    idx = np.searchsorted(share.values, SHARES)
    least = cum.iloc[np.minimum(idx, len(cum) - 1)].reset_index(drop=True)
    least.insert(0, "share", SHARES)
    subs.to_csv(SUB_SUMMARY, sep="\t", index=False, float_format="%.4g")
    least.to_csv(LEAST_SUMMARY, sep="\t", index=False, float_format="%.6g")
    return subs, least


def d_minus_mu(least: pd.DataFrame, run: str) -> float:
    """D(-mu): 1 minus the relative o/e of the least mutable 5% of sites."""
    tot = least.observed.iloc[-1] / least[f"exp_{run}"].iloc[-1]
    at = least.share == 0.05
    return float(1 - least.observed[at].iloc[0] / least[f"exp_{run}"][at].iloc[0] / tot)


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


def plateau_figure(params: dict) -> None:
    """
    Draw the v4.1.3 plateau fits: straight line and curve, non-CpG and CpG.

    a, b: each training context's share of possible sites observed against its mutation
    rate, with the straight line (the release's) and the saturating curve (the ridge +
    curve run's); c: CpG O/E by methylation level under each.
    """
    p = plateau(params)
    p["share"] = p.obs / p.pos
    ti = (p.ref + p.alt).isin(["CT", "GA", "TC", "AG"])
    fig, ax = plt.subplots(
        1, 3, figsize=(13, 5.4), gridspec_kw={"width_ratios": [1.2, 1, 0.75]}
    )
    fig.subplots_adjust(wspace=0.32, bottom=0.25)
    num = NUM["plateau_fit"] = {}
    for k, (cpg, letter, title) in enumerate(
        [(False, "a", "Non-CpG synonymous sites"), (True, "b", "CpG synonymous sites")]
    ):
        g = p[p.cpg == cpg]
        a_line, b_line = ols(g)
        a_curve, b_curve = params[("autosome_or_par", cpg)]
        xs = np.linspace(0, g.mu.max() * 1.05, 300)
        line = a_line + b_line * xs
        if cpg:
            ax[k].fill_between(
                xs * 1e8, 1, np.maximum(line, 1), color=RED, alpha=0.25, lw=0
            )
            ax[k].axhline(1, color=SECONDARY, lw=1, ls=":")
            ax[k].text(
                0.02,
                1.01,
                "every site observed",
                transform=ax[k].get_yaxis_transform(),
                va="bottom",
                fontsize=12,
                color=SECONDARY,
            )
            for m in (0, 1, 2):
                s_ = g[g.methylation_level == m]
                ax[k].plot(
                    s_.mu * 1e8,
                    s_.share,
                    "o",
                    ms=8,
                    color=METH_C[m],
                    mec="white",
                    label=f"methylation {m}",
                    zorder=3,
                )
        else:
            for sel, col, lab in (
                (~ti, BLUE, "transversion"),
                (ti, ORANGE, "transition"),
            ):
                s_ = g[sel.loc[g.index]]
                ax[k].plot(
                    s_.mu * 1e8,
                    s_.share,
                    "o",
                    ms=6,
                    color=col,
                    mec="white",
                    mew=0.5,
                    label=lab,
                    zorder=3,
                )
        ax[k].plot(xs * 1e8, line, color=INK, lw=2.5)
        ax[k].plot(
            xs * 1e8,
            curve(params, "autosome_or_par", cpg, xs),
            color=MUTED,
            lw=2.5,
            ls="--",
        )
        if not cpg:
            # The 2-site context the unweighted line fit still counts like any other.
            tiny = g[g.pos < 10].iloc[0]
            ax[k].annotate(
                f"{tiny.context} {tiny.ref}>{tiny.alt}: {int(tiny.pos)} sites",
                (tiny.mu * 1e8, tiny.share),
                xytext=(10, 4),
                textcoords="offset points",
                fontsize=11,
                color=SECONDARY,
            )
        # Share of the least mutable 5% of these sites' expected count that is the
        # intercept, splitting contexts at the cutoff.
        o = g.sort_values("mu")
        hi = o.pos.cumsum() / o.pos.sum()
        lo = hi - o.pos / o.pos.sum()
        frac = ((np.minimum(hi, 0.05) - lo).clip(lower=0) / (hi - lo)).clip(upper=1)
        share = float((o.pos * frac * a_line).sum() / (o.line * frac).sum())
        top = float(a_line + b_line * g.mu.max())
        num["CpG" if cpg else "non-CpG"] = {
            "line": [round(float(a_line), 4), float(f"{b_line:.4g}")],
            "curve a, b (mu in 1e-8)": [round(a_curve, 5), round(b_curve, 5)],
            "intercept share of the least mutable 5%": round(share, 3),
            "highest line prediction": round(top, 3),
            "highest curve prediction": round(
                float(curve(params, "autosome_or_par", cpg, g.mu.max())), 3
            ),
        }
        txt = (
            f"line: {a_line:.2f} at μ = 0, top {top:.2f}\n"
            f"curve: {1 - np.exp(-a_curve):.2f} at μ = 0, top "
            f"{num['CpG']['highest curve prediction']:.2f}"
            if cpg
            else f"line intercept {a_line:.3f}\n({share:.0%} of the least\n"
            f"mutable 5%'s expected);\ncurve at μ = 0: {1 - np.exp(-a_curve):.3f}"
        )
        note(ax[k], txt, x=0.97, y=0.04)
        ax[k].texts[-1].set_va("bottom")
        ax[k].set_xlim(0, xs.max() * 1e8)
        ax[k].set_ylim(0, None if not cpg else 1.12)
        ax[k].set_xlabel("mutation rate μ (× 10⁻⁸)")
        panel(ax[k], letter, title)
        if cpg:
            ax[k].legend(
                loc="center right",
                bbox_to_anchor=(1, 0.42),
                fontsize=11,
                handletextpad=0.3,
            )
        else:
            ax[k].legend(loc="upper left", fontsize=11, handletextpad=0.3)
        finish(ax[k], grid=None)
    ax[0].set_ylabel("share of possible sites observed")

    # c. CpG O/E by methylation level under each fit, relative to all sites.
    c = ax[2]
    num["CpG O/E by methylation"] = {}
    for j, (col_, lab, colour, marker) in enumerate(
        [("line", "straight line", INK, "s"), ("curve", "saturating curve", MUTED, "D")]
    ):
        tot = p.obs.sum() / p[col_].sum()
        vals = {}
        for m in (0, 1, 2):
            s_ = p[p.cpg & (p.methylation_level == m)]
            oe = s_.obs.sum() / s_[col_].sum() / tot
            lo_, hi_ = poisson_ci(s_.obs.sum(), s_[col_].sum() * tot)
            c.errorbar(
                m + (j - 0.5) * 0.25,
                oe,
                yerr=[[oe - lo_], [hi_ - oe]],
                fmt=marker,
                color=colour,
                ms=8,
                capsize=0,
            )
            vals[m] = round(float(oe), 3)
        num["CpG O/E by methylation"][col_] = vals
    c.axhline(1, color=SECONDARY, lw=1, ls="--")
    c.set_xticks([0, 1, 2])
    c.set_xlim(-0.5, 2.5)
    c.set_xlabel("CpG methylation level")
    c.set_ylabel("synonymous O/E (relative to all)")
    panel(c, "c", "CpG O/E")
    finish(c, grid=None)
    fig.legend(
        handles=[
            plt.Line2D(
                [],
                [],
                color=INK,
                lw=2.5,
                marker="s",
                ms=8,
                label="straight line (released)",
            ),
            plt.Line2D(
                [],
                [],
                color=MUTED,
                lw=2.5,
                ls="--",
                marker="D",
                ms=8,
                label="saturating curve (ridge + curve run)",
            ),
        ],
        loc="lower center",
        ncol=2,
        fontsize=12,
        bbox_to_anchor=(0.5, 0.0),
    )
    save(fig, FIG / "rr" / "fig14_plateau_fits.png")


def main(release_dir: str) -> None:
    """Draw the figure and write the numbers."""
    params = {
        (p["genomic_region"], p["cpg"]): (p["a"], p["b"])
        for p in json.load(open(CURVE))
    }
    d = {r: load_release(release_dir, r) for r in ["baseline", *RUNS]}
    totals(d)
    apply()
    plateau_figure(params)
    fig = plt.figure(figsize=(13, 20.5))
    grid = fig.add_gridspec(4, 2, wspace=0.28, hspace=0.55)
    axes = np.array([[fig.add_subplot(grid[i, j]) for j in range(2)] for i in range(3)])
    subs, least = control_sites(params)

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

    # b. The least mutable sites of the control genes (D(-mu) at 5%).
    ax = axes[0, 1]
    NUM["least_mutable"] = {
        run: {"D(-mu) at 5%": round(d_minus_mu(least, run), 3)} for run in NO_RR
    }
    for run, (label, colour, marker) in RUNS.items():
        tot = least.observed.iloc[-1] / least[f"exp_{run}"].iloc[-1]
        rel = least.observed / least[f"exp_{run}"] / tot
        ci = np.array(
            [
                poisson_ci(o, e * tot)
                for o, e in zip(least.observed, least[f"exp_{run}"])
            ]
        )
        ax.fill_between(
            100 * least.share, ci[:, 0], ci[:, 1], color=colour, alpha=0.15, lw=0
        )
        ax.plot(100 * least.share, rel, "-", color=colour, lw=2, label=label)
        at95 = float(
            (least.observed.iloc[-1] - np.interp(0.95, least.share, least.observed))
            / (
                least[f"exp_{run}"].iloc[-1]
                - np.interp(0.95, least.share, least[f"exp_{run}"])
            )
            / tot
        )
        NUM["least_mutable"][run] = {
            "D(-mu) at 5%": round(d_minus_mu(least, run), 3),
            "D(+mu), most mutable 5%": round(1 - at95, 3),
        }
    ax.axvline(5, color=SECONDARY, lw=1, ls=":")
    ax.axhline(1, color=SECONDARY, lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_xlabel("least mutable sites included (%)")
    ax.set_ylabel("synonymous o/e, relative")
    ax.legend(loc="lower right", fontsize=12)
    d_line = NUM["least_mutable"]["rr_ridge"]["D(-mu) at 5%"]
    d_curve = NUM["least_mutable"]["rr_ridge_sat"]["D(-mu) at 5%"]
    note(
        ax,
        # Adding 0.0 to the rounded value keeps a tiny negative from printing as -0.00.
        f"D(−μ) at 5%: {round(d_line, 2) + 0.0:.2f} → {round(d_curve, 2) + 0.0:.2f}"
        "\n300 control genes",
        x=0.98,
        y=0.96,
    )
    panel(ax, "b", "The least mutable sites")
    finish(ax, grid=None)

    # c. By substitution type in the control genes, ordered by mutation rate.
    ax = axes[1, 0]
    c = subs.sort_values("mu").reset_index(drop=True)
    x = np.arange(len(c))
    NUM["by_substitution"] = {}
    for j, (run, (label, colour, marker)) in enumerate(RUNS.items()):
        tot = c.observed.sum() / c[f"exp_{run}"].sum()
        e = c[f"exp_{run}"] * tot
        oe = c.observed / e
        ci = np.array([poisson_ci(o, ee) for o, ee in zip(c.observed, e)])
        xs = x + (j - 0.5) * 0.25
        ax.vlines(xs, ci[:, 0], ci[:, 1], color=colour, lw=1.5)
        ax.plot(xs, oe, marker, ms=8, color=colour, ls="none", label=label)
        NUM["by_substitution"][run] = dict(zip(c["sub"], oe.round(3).tolist()))
    ax.axhline(1, color=SECONDARY, lw=1, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(
        [
            f"{s_.replace('CpG ', 'CpG' + chr(10))}\n{m * 1e8:.2g}"
            for s_, m in zip(c["sub"], c.mu)
        ]
    )
    ax.set_xlabel("substitution, median mutation rate (× 10⁻⁸)")
    ax.set_ylabel("synonymous o/e, relative")
    ax.legend(loc="lower right", fontsize=12)
    panel(ax, "c", "By substitution type")
    finish(ax, grid=None)

    # d. Synonymous o/e by LOEUF decile.
    ax = axes[1, 1]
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
    panel(ax, "d", "Synonymous o/e by LOEUF decile")
    finish(ax, grid=None)

    # e. Synonymous o/e by s_het decile.
    ax = axes[2, 0]
    shet = read_shet(Path(release_dir))
    base = d["baseline"].reset_index()
    keep = base[base.chromosome.isin(AUTOSOMES) & (base.gene_flags == "")][KEY]
    keep = keep.merge(shet, on="gene_id", validate="many_to_one")
    keep["dec"] = pd.qcut(
        keep.shet.rank(method="first", ascending=False), 10, labels=False
    )
    keep = keep.set_index(KEY)
    NUM["syn_oe_by_shet_decile"] = {"n": int(len(keep))}
    for j, (run, (label, colour, marker)) in enumerate(RUNS.items()):
        r = d[run].join(keep, how="inner")
        g = r.groupby("dec").agg(o=("syn.obs", "sum"), e=("syn.exp", "sum"))
        ci = np.array([poisson_ci(o, e) for o, e in zip(g.o, g.e)])
        xs = g.index.values + (j - 0.5) * 0.2
        ax.vlines(xs, ci[:, 0], ci[:, 1], color=colour, lw=1.5)
        ax.plot(xs, g.o / g.e, marker, ms=7, color=colour, ls="-", lw=1, label=label)
        NUM["syn_oe_by_shet_decile"][run] = (g.o / g.e).round(3).tolist()
    ax.axhline(1, color=SECONDARY, lw=1, ls="--")
    ax.set_xticks(range(10))
    ax.set_xlabel("s_het decile (0 = most constrained)")
    ax.set_ylabel("synonymous o/e")
    ax.legend(loc="upper left", fontsize=12)
    panel(ax, "e", "Synonymous o/e by s_het decile")
    finish(ax, grid=None)

    # f. LOEUF change by decile.
    ax = axes[2, 1]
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
    # LOEUF 0.6, the usual cutoff for a constrained gene.
    before = ridge.loc[dec.index, "lof.oe_ci.upper"]
    below = int(((before >= LOEUF_CUT) & (sat < LOEUF_CUT)).sum())
    above = int(((before < LOEUF_CUT) & (sat >= LOEUF_CUT)).sum())
    note(
        ax,
        f"median {np.median(change.dropna()):+.1f}%\n"
        f"{int(moved.sum()):,} of {len(dec):,} change decile\n"
        f"{below} drop below LOEUF {LOEUF_CUT}, {above} rise above\n"
        "grey: 5-95% of transcripts",
        x=0.02,
        y=0.96,
        ha="left",
    )
    ax.set_ylim(top=3.2)
    ax.set_xticks(range(10))
    ax.set_xlabel("LOEUF decile (ridge)")
    ax.set_ylabel("LOEUF change (%)")
    panel(ax, "f", "LOEUF, ridge + curve vs ridge")
    finish(ax, grid=None)
    NUM["loeuf_change"] = {
        "median by decile": [round(float(m), 2) for m in meds],
        "median": round(float(np.median(change.dropna())), 2),
        "5-95%": [round(float(np.percentile(change.dropna(), q)), 2) for q in (5, 95)],
        "change decile": int(moved.sum()),
        "ranked": int(len(dec)),
        f"drop below LOEUF {LOEUF_CUT}": below,
        f"rise above LOEUF {LOEUF_CUT}": above,
    }
    # g. Expected counts by consequence, per transcript.
    ax = fig.add_subplot(grid[3, :])
    groups = {"syn": "synonymous", "mis": "missense", "lof": "pLoF"}
    ratio = {
        g: (d["rr_ridge_sat"][f"{g}.exp"] / d["rr_ridge"][f"{g}.exp"])
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
        for g in groups
    }
    items = [
        (
            label,
            100 * (ratio[g] - 1),
            100
            * (
                d["rr_ridge_sat"][f"{g}.exp"].sum() / d["rr_ridge"][f"{g}.exp"].sum()
                - 1
            ),
        )
        for g, label in groups.items()
    ] + [
        (
            f"{groups[g]}\n÷ synonymous",
            100 * ((ratio[g] / ratio["syn"]).dropna() - 1),
            None,
        )
        for g in ("mis", "lof")
    ]
    NUM["by_consequence"] = {}
    for k, (label, v, tot) in enumerate(items):
        q = np.percentile(v, [5, 25, 50, 75, 95])
        ax.vlines(k, q[0], q[4], color=MUTED, lw=1.5)
        ax.vlines(k, q[1], q[3], color=INK, lw=7)
        ax.plot(k, q[2], "o", ms=6, color="white", mec=INK, mew=1.5, zorder=3)
        if tot is not None:
            ax.plot(k + 0.15, tot, "D", ms=8, color=AQUA, zorder=3)
        NUM["by_consequence"][label.replace("\n", " ")] = {
            "transcripts": int(len(v)),
            "median": round(float(q[2]), 2),
            "5-95%": [round(float(q[0]), 2), round(float(q[4]), 2)],
        } | ({"total": round(float(tot), 2)} if tot is not None else {})
    ax.axhline(0, color=SECONDARY, lw=1, ls="--")
    ax.axvline(2.5, color=MUTED, lw=1)
    ax.set_xticks(range(len(items)))
    ax.set_xticklabels([label for label, _, _ in items])
    ax.set_xlim(-0.6, len(items) - 0.4)
    ax.set_ylabel("expected count change,\nridge + curve vs ridge (%)")
    note(
        ax,
        "per transcript: white dot median, black 25-75%, grey 5-95%;\n"
        "aqua diamond: all MANE Select transcripts together",
        x=0.01,
        y=0.2,
        ha="left",
    )
    panel(ax, "g", "Expected counts by consequence")
    finish(ax, grid=None)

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
