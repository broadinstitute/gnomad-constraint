"""
Compare the v4.1.2 constraint release with the v4.1.3 full-scale runs.

Reads the slim per-transcript exports in ``data/`` (made by
``export_release_compare.py``), the v4.1.1 and v4.1.3 training sets, and the public
MacArthur lab gene lists, and writes the report's figures to ``figures/`` and its
numbers to ``figures/numbers.json``. The figures use ``report_style``.

Run from the report folder: ``python scripts/analysis.py``.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from report_style import (  # noqa: E402
    AXIS,
    BLUE,
    GROUP_C,
    GROUP_LABEL,
    INK,
    LABEL,
    MARKER,
    MUTED,
    ORANGE,
    RED,
    RR_RUNS,
    RUNS,
    SECONDARY,
    C,
    apply,
    boot_ci,
    finish,
    note,
    panel,
    save,
    wilson,
)

DATA = Path("data")
FIG = Path("figures")
KEY = ["gene", "gene_id", "transcript"]
SHOWN = ["baseline"] + RR_RUNS
"""Runs in the rr report's figures."""
GROUPS = ["syn", "mis", "lof"]
NUM = {}


def load(run: str) -> pd.DataFrame:
    """Load one run's slim release table."""
    df = pd.read_csv(
        DATA / f"{run}.tsv.bgz",
        sep="\t",
        compression="gzip",
        low_memory=False,
        na_values=["NA"],
        keep_default_na=False,
    )
    for c in ["gene_flags", "constraint_flags"]:
        df[c] = df[c].fillna("")
    return df


def mane(df: pd.DataFrame) -> pd.Series:
    """Ensembl MANE Select transcripts."""
    return df.mane_select & df.transcript.str.startswith("ENST")


def ranked(df: pd.DataFrame) -> pd.DataFrame:
    """Ensembl MANE Select transcripts with a LOEUF decile."""
    return df[mane(df) & df["lof.oe_ci.upper_bin_decile"].notna()]


def load_training(version: str) -> pd.DataFrame:
    """Load a training set with the adj observed count."""
    df = pd.read_csv(
        DATA / f"training_{version}.tsv.bgz",
        sep="\t",
        compression="gzip",
        keep_default_na=False,
        na_values=["NA"],
    )
    df["obs"] = df.observed_variants.map(
        lambda s: json.loads(s)[0] if isinstance(s, str) else np.nan
    )
    df["build_model"] = df.build_model.fillna("")
    return df


def plateau_points(df: pd.DataFrame, drop_na: bool) -> pd.DataFrame:
    """Per-context sums of the non-CpG autosomal high-coverage training rows."""
    bm = df.build_model
    g = df[
        bm.str.contains('"high"')
        & bm.str.contains('"cpg":false')
        & bm.str.contains("autosome_or_par")
    ]
    if drop_na:
        g = g[g.obs.notna()]
    return (
        g.groupby(["context", "ref", "alt", "methylation_level"])
        .agg(
            obs=("obs", "sum"), pos=("possible_variants", "sum"), mu=("mu_snp", "first")
        )
        .reset_index()
    )


def ols(p: pd.DataFrame, weighted: bool = False) -> np.ndarray:
    """Least squares of obs/possible on mu, unweighted as gnomad_methods fits it."""
    x = np.column_stack([np.ones(len(p)), p.mu])
    y = (p.obs / p.pos).values
    if weighted:
        w = np.sqrt(p.pos.values)
        return np.linalg.lstsq(x * w[:, None], y * w, rcond=None)[0]
    return np.linalg.lstsq(x, y, rcond=None)[0]


def legend_runs(ax: plt.Axes, runs: list, **kw) -> None:
    """Add a legend of runs with their colour and marker."""
    handles = [
        plt.Line2D(
            [], [], color=C[r], marker=MARKER[r], ls="none", ms=8, label=LABEL[r]
        )
        for r in runs
    ]
    ax.legend(handles=handles, **kw)


# Section 1: the fixes (v4.1.2 -> v4.1.3 baseline).


def section_fixes(d: dict) -> None:
    """Figures 1-5 of the fixes report: what changed from v4.1.2 to v4.1.3 without rr."""
    a, b = d["v4.1.2"], d["baseline"]
    m = a.merge(b, on=KEY, suffixes=("_a", "_b"))
    mm = m[m.mane_select_a & m.transcript.str.startswith("ENST")].copy()
    NUM["n_transcripts"] = len(m)
    NUM["n_mane"] = len(mm)

    newly = mm["lof.oe_ci.upper_a"].isna() & mm["lof.oe_ci.upper_b"].notna()
    poss = mm["lof.possible_a"] != mm["lof.possible_b"]
    both = mm["lof.oe_ci.upper_a"].notna() & mm["lof.oe_ci.upper_b"].notna()
    mm["cat"] = np.select(
        [newly, both & poss, both],
        ["newly defined", "possible changed", "models only"],
        "other",
    )
    NUM["mane_categories"] = mm.cat.value_counts().to_dict()
    rel = 100 * (mm["lof.oe_ci.upper_b"] / mm["lof.oe_ci.upper_a"] - 1)
    for c in ["models only", "possible changed"]:
        r = rel[mm.cat == c]
        NUM[f"loeuf_rel_change_{c}"] = {
            "quantiles": r.quantile([0.01, 0.1, 0.5, 0.9, 0.99]).round(3).to_dict(),
            "median_ci": [round(v, 3) for v in boot_ci(r.values)],
            "n": int(len(r)),
        }

    # Figure 1: LOEUF scatter, LOEUF change, and expected count change by chromosome.
    fig = plt.figure(figsize=(13, 10.5))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.3)
    axs = fig.add_subplot(gs[0, 0])
    ax = [fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    for c, col, where in [
        ("models only", MUTED, ""),
        ("possible changed", ORANGE, "; §4"),
    ]:
        sub = mm[mm.cat == c]
        axs.scatter(
            sub["lof.oe_ci.upper_a"],
            sub["lof.oe_ci.upper_b"],
            s=5,
            color=col,
            alpha=0.5,
            lw=0,
            label=f"{c} (n = {len(sub):,}{where})",
            rasterized=True,
        )
    sub = mm[mm.cat == "newly defined"]
    jit = np.random.default_rng(0).uniform(-0.03, 0.03, len(sub))
    axs.scatter(
        -0.15 + jit,
        sub["lof.oe_ci.upper_b"],
        s=7,
        color=BLUE,
        alpha=0.7,
        lw=0,
        label=f"no LOEUF in v4.1.2 (n = {len(sub):,}; §3)",
        rasterized=True,
    )
    axs.plot([0, 2], [0, 2], color=AXIS, lw=1)
    axs.set_xlim(-0.24, 2)
    axs.set_ylim(0, 2)
    axs.set_xticks([-0.15, 0.5, 1, 1.5, 2])
    axs.set_xticklabels(["none", "0.5", "1", "1.5", "2"])
    axs.set_xlabel("v4.1.2 LOEUF")
    axs.set_ylabel("v4.1.3 LOEUF (no rr)")
    axs.legend(loc="lower right", markerscale=2.5, fontsize=11, handletextpad=0.2)
    panel(axs, "a", "LOEUF, MANE Select")
    finish(axs, grid="both")
    bins = np.linspace(-1.5, 3, 91)
    r = rel[mm.cat == "models only"]
    ax[0].hist(
        r.clip(bins[0], bins[-1]), bins=bins, color=MUTED, alpha=0.85, rwidth=0.9
    )
    med = NUM["loeuf_rel_change_models only"]
    ax[0].axvline(0, color=AXIS, lw=1)
    ax[0].set_ylabel("MANE Select transcripts")
    ax[0].set_xlim(-2.3, 3.2)
    note(
        ax[0],
        f"models only\nn = {len(r):,}\nmedian 95% CI\n{med['median_ci'][0]:+.3f} to\n"
        f"{med['median_ci'][1]:+.3f}%",
        x=0.02,
        y=0.96,
        ha="left",
    )
    ax[0].set_xlabel("LOEUF change from v4.1.2 (%; ends clipped)")
    panel(ax[0], "b", f"LOEUF rises a median {med['quantiles'][0.5]:.2f}%")
    finish(ax[0])

    chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    xs = np.arange(len(chroms))
    for k, g in enumerate(GROUPS):
        ok = (mm[f"{g}.possible_a"] == mm[f"{g}.possible_b"]) & (mm[f"{g}.exp_a"] > 0)
        r = 100 * (mm.loc[ok, f"{g}.exp_b"] / mm.loc[ok, f"{g}.exp_a"] - 1)
        ch = mm.loc[ok, "chromosome_a"]
        meds, lo, hi = [], [], []
        for c in chroms:
            v = r[ch == c].values
            meds.append(np.median(v) if len(v) else np.nan)
            ci = boot_ci(v, n_boot=500, seed=k)
            lo.append(ci[0])
            hi.append(ci[1])
        meds, lo, hi = map(np.array, (meds, lo, hi))
        NUM[f"exp_change_by_chrom_{g}"] = {
            c: [round(x, 3) for x in (m_, l_, h_)]
            for c, m_, l_, h_ in zip(chroms, meds, lo, hi)
        }
        NUM[f"exp_ratio_median_{g}"] = round(float(np.median(r)) / 100 + 1, 5)
        off = (k - 1) * 0.22
        ax[1].errorbar(
            xs + off,
            meds,
            yerr=[meds - lo, hi - meds],
            fmt=MARKER["rr_ridge"] if g == "syn" else ("^" if g == "mis" else "D"),
            color=GROUP_C[g],
            ms=6,
            lw=1.2,
            capsize=0,
            label=GROUP_LABEL[g],
        )
    ax[1].axhline(0, color=AXIS, lw=1)
    ax[1].set_xticks(xs)
    ax[1].set_xticklabels([c[3:] for c in chroms], fontsize=11)
    ax[1].set_xlabel("chromosome")
    ax[1].set_ylabel("expected count change (%)")
    ax[1].legend(loc="lower left", ncol=3)
    note(
        ax[1],
        "median per chromosome, 95% CI\ntranscripts with unchanged possible counts",
        x=0.02,
        y=0.30,
        ha="left",
    )
    panel(ax[1], "c", "Expected counts fall on the autosomes and chrY")
    finish(ax[1])
    save(fig, FIG / "fixes" / "fig1_loeuf_and_expected.png")

    # Figure 2: the plateau model.
    t11, t13 = load_training("v4.1.1"), load_training("v4.1.3")
    p11, p13 = plateau_points(t11, drop_na=True), plateau_points(t13, drop_na=False)
    c11, c13 = ols(p11), ols(p13)
    c100, cw = ols(p13[p13.pos >= 100]), ols(p13, weighted=True)
    extra = p13.merge(
        p11[["context", "ref", "alt", "methylation_level"]], how="left", indicator=True
    )
    extra = extra[extra._merge == "left_only"].iloc[0]
    NUM["plateau_v411_refit"] = c11.tolist()
    NUM["plateau_v413_refit"] = c13.tolist()
    NUM["plateau_v413_weighted"] = cw.tolist()
    NUM["plateau_v413_min_possible_100"] = c100.tolist()
    NUM["plateau_contexts"] = [len(p11), len(p13)]
    NUM["plateau_extra_context"] = {
        k: (int(extra[k]) if k in ("obs", "pos", "methylation_level") else extra[k])
        for k in ["context", "ref", "alt", "methylation_level", "obs", "pos"]
    }

    def implied(c: np.ndarray) -> float:
        """Return the training sites' expected count under fit ``c``, relative to v4.1.1's."""
        pred = lambda cc: (p13.pos * (cc[0] + cc[1] * p13.mu)).sum()  # noqa: E731
        return 100 * (pred(c) / pred(c11) - 1)

    options = [
        ("v4.1.1 (context missing)", c11, MUTED),
        ("v4.1.3 (context at 0)", c13, RED),
        ("v4.1.3, contexts with\n≥ 100 possible sites", c100, BLUE),
        ("v4.1.3, weighted by\npossible count", cw, ORANGE),
    ]
    NUM["plateau_implied_exp_change"] = {
        lab.replace("\n", " "): round(implied(c), 3) for lab, c, _ in options
    }

    lost = {}
    for cpg in ["false", "true"]:
        for reg in ["autosome_or_par", "chrx_nonpar", "chry_nonpar"]:
            bm = t11.build_model
            g = t11[
                bm.str.contains('"high"')
                & bm.str.contains(f'"cpg":{cpg}')
                & bm.str.contains(reg)
            ]
            k = ["context", "ref", "alt", "methylation_level"]
            okk = g[g.obs.notna()].groupby(k).size()
            allk = g.groupby(k).agg(pos=("possible_variants", "sum"))
            lost[f"{reg} cpg={cpg}"] = {
                "contexts": len(allk),
                "lost": [
                    f"{i[0]} {i[1]}>{i[2]} ({int(r.pos)} sites)"
                    for i, r in allk.iterrows()
                    if i not in okk.index
                ],
            }
    NUM["plateau_lost_contexts"] = lost

    fig = plt.figure(figsize=(13, 10.5))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.28, height_ratios=[1.1, 0.9])
    ax = [
        fig.add_subplot(gs[0, 0]),
        fig.add_subplot(gs[1, :]),
        fig.add_subplot(gs[0, 1]),
    ]
    ci = np.array([wilson(o, n) for o, n in zip(p13.obs, p13.pos)]) / 100
    p = (p13.obs / p13.pos).values
    is_extra = (
        (p13.context == extra.context) & (p13.ref == extra.ref) & (p13.alt == extra.alt)
    ).values
    ex = np.where(is_extra)[0][0]
    xs = np.linspace(0, p13.mu.max() * 1.02, 50)
    for axi, zoom in [(ax[0], False), (ax[2], True)]:
        axi.errorbar(
            p13.mu[~is_extra] * 1e8,
            p[~is_extra],
            yerr=[p[~is_extra] - ci[~is_extra, 0], ci[~is_extra, 1] - p[~is_extra]],
            fmt="o",
            color=BLUE,
            ms=5,
            lw=1,
            capsize=0,
            label="context (95% CI)",
        )
        axi.errorbar(
            [p13.mu[ex] * 1e8],
            [p[ex]],
            yerr=[[p[ex] - ci[ex, 0]], [ci[ex, 1] - p[ex]]],
            fmt="o",
            color=RED,
            ms=8,
            lw=2,
            capsize=0,
        )
        axi.plot(xs * 1e8, c11[0] + c11[1] * xs, color=MUTED, lw=2, label="v4.1.1 fit")
        axi.plot(xs * 1e8, c13[0] + c13[1] * xs, color=RED, lw=2, label="v4.1.3 fit")
        axi.set_xlabel("mutation rate (× 10⁻⁸)")
        finish(axi, grid="both")
    ax[0].text(
        p13.mu[ex] * 1e8 + 0.03,
        ci[ex, 1],
        f"{extra.context} {extra.ref}>{extra.alt}:\n0 of {int(extra.pos)} observed",
        fontsize=12,
        color=INK,
        va="top",
        ha="left",
    )
    ax[0].set_ylim(-0.03, 0.72)
    ax[0].set_ylabel("proportion observed")
    ax[0].legend(loc="lower right", fontsize=12)
    panel(ax[0], "a", "One 2-site context enters the fit")
    ax[2].set_xlim(0.05, 0.45)
    ax[2].set_ylim(-0.01, 0.23)
    ax[2].set_ylabel("proportion observed")
    note(ax[2], "the v4.1.3 fit sits\nbelow v4.1.1's", x=0.03, y=0.97, ha="left")
    panel(ax[2], "b", "Low mutation rates")

    y = np.arange(len(options))[::-1]
    vals = [implied(c) for _, c, _ in options]
    for yi, (lab, c, col), v in zip(y, options, vals):
        ax[1].plot([0, v], [yi, yi], color=AXIS, lw=1.5)
        ax[1].plot(v, yi, "o", color=col, ms=11)
        ax[1].text(
            v,
            yi + 0.18,
            "reference" if c is c11 else f"{v:+.2f}%",
            va="bottom",
            ha="center",
            fontsize=12,
            color=INK,
        )
    ax[1].axvline(0, color=AXIS, lw=1)
    ax[1].set_yticks(y)
    ax[1].set_yticklabels([lab for lab, _, _ in options], fontsize=12)
    ax[1].set_xlim(min(vals) - 0.45, max(vals) + 0.45)
    ax[1].set_ylim(-0.5, len(options) - 0.3)
    ax[1].set_xlabel("expected count of the training sites vs the v4.1.1 fit (%)")
    panel(ax[1], "c", "Fit options")
    finish(ax[1], grid="x")
    save(fig, FIG / "fixes" / "fig2_plateau_model.png")

    # Numbers for Figures 3-5.
    r = mm[
        mm["lof.oe_ci.upper_bin_decile_a"].notna()
        & mm["lof.oe_ci.upper_bin_decile_b"].notna()
    ]
    da, db = r["lof.oe_ci.upper_bin_decile_a"].astype(int), r[
        "lof.oe_ci.upper_bin_decile_b"
    ].astype(int)
    down = (db < da).groupby(da).sum()
    up = (db > da).groupby(da).sum()
    tot = da.value_counts().sort_index()
    NUM["decile_changed_mane"] = int((da != db).sum())
    NUM["decile_ranked_both_mane"] = len(r)
    NUM["decile_to_lower"] = int((db < da).sum())
    NUM["decile_to_higher"] = int((db > da).sum())
    NUM["decile_moves_by_v412_decile"] = {
        int(k): [int(down[k]), int(up[k]), int(tot[k])] for k in tot.index
    }
    NUM["decile_transitions"] = pd.crosstab(da, db).to_dict()
    nd = (
        mm[mm.cat == "newly defined"]["lof.oe_ci.upper_bin_decile_b"]
        .dropna()
        .astype(int)
        .value_counts()
        .reindex(range(10), fill_value=0)
    )
    NUM["newly_defined_deciles"] = nd.to_dict()
    flags = [
        "no_exp_lof",
        "no_exp_mis",
        "no_exp_syn",
        "no_variants",
        "outlier_lof",
        "outlier_mis",
        "outlier_syn",
    ]
    fa = [
        int(mm.constraint_flags_a.str.split("|").map(lambda s: f in s).sum())
        for f in flags
    ]
    fb = [
        int(mm.constraint_flags_b.str.split("|").map(lambda s: f in s).sum())
        for f in flags
    ]
    NUM["constraint_flags_mane"] = {f: [x, y_] for f, x, y_ in zip(flags, fa, fb)}
    known = [
        "SCN2A",
        "SYNGAP1",
        "ARID1B",
        "CHD8",
        "DYRK1A",
        "SHANK3",
        "ANKRD11",
        "KMT2D",
        "NSD1",
        "PTEN",
        "NF1",
        "TSC2",
        "SCN1A",
        "STXBP1",
        "FOXP1",
        "MED13L",
        "KMT2A",
        "EHMT1",
    ]
    kg = mm[mm.gene.isin(known)].set_index("gene")
    NUM["known_genes_v412_v413"] = {
        g: [
            round(kg.loc[g, "lof.oe_ci.upper_a"], 3),
            round(kg.loc[g, "lof.oe_ci.upper_b"], 3),
            int(kg.loc[g, "lof.oe_ci.upper_bin_decile_a"]),
            int(kg.loc[g, "lof.oe_ci.upper_bin_decile_b"]),
        ]
        for g in known
        if g in kg.index
    }

    # Figure 3: transcripts with nothing observed (newly ranked, their CI, the flags).
    fig = plt.figure(figsize=(13, 10.5))
    gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.3, height_ratios=[1, 0.85])
    ax1, axd, ax2 = (
        fig.add_subplot(gs[0, 0]),
        fig.add_subplot(gs[0, 1]),
        fig.add_subplot(gs[1, :]),
    )

    ax1.bar(range(10), nd.values, color=BLUE, width=0.7)
    for k in [0, 9]:
        ax1.text(
            k, nd[k] + 4, f"{nd[k]}", ha="center", va="bottom", fontsize=12, color=INK
        )
    ax1.set_xticks(range(10))
    ax1.set_xlabel("v4.1.3 LOEUF decile")
    ax1.set_ylabel("transcripts")
    note(
        ax1,
        f"n = {nd.sum()} MANE Select\ntranscripts ranked for\nthe first time (#2294)",
        x=0.52,
        y=0.96,
        ha="center",
    )
    panel(ax1, "a", "Newly ranked")
    finish(ax1)

    nd_rows = mm[mm.cat == "newly defined"]
    axd.scatter(
        nd_rows["lof.exp_b"],
        nd_rows["lof.oe_ci.upper_b"],
        s=12,
        color=BLUE,
        lw=0,
        alpha=0.8,
    )
    axd.set_xscale("log")
    axd.set_yscale("log")
    axd.set_xlabel("expected pLoF (log scale)")
    axd.set_ylabel("LOEUF, v4.1.3 (log scale)")
    NUM["newly_ranked_lower0"] = [
        int((nd_rows["lof.oe_ci.lower_b"] == 0).sum()),
        int(len(nd_rows)),
    ]
    NUM["newly_ranked_obs0"] = int((nd_rows["lof.obs_b"] == 0).sum())
    note(
        axd,
        f"n = {len(nd_rows)}, all with 0 observed;\no/e CI lower bound 0 for "
        f"{NUM['newly_ranked_lower0'][0]} of {len(nd_rows)}",
        x=0.97,
        y=0.97,
    )
    panel(axd, "b", "Their LOEUF and o/e CI")
    finish(axd, grid="both")

    yf = np.arange(len(flags))[::-1]
    for yi, f, x0, x1 in zip(yf, flags, fa, fb):
        ax2.plot([x0, x1], [yi, yi], color=AXIS, lw=2, zorder=1)
        ax2.plot(x0, yi, "o", color=MUTED, ms=10, zorder=2)
        ax2.plot(x1, yi, "s", color=INK, ms=9, zorder=3)
        if x0 != x1:
            ax2.text(
                max(x0, x1) + 25,
                yi,
                f"{x0:,} → {x1:,}",
                va="center",
                fontsize=11,
                color=INK,
            )
    ax2.set_yticks(yf)
    ax2.set_yticklabels(flags, fontsize=12)
    ax2.set_xlabel("MANE Select transcripts with the flag")
    ax2.set_xlim(-20, 1500)
    legend_runs(ax2, ["v4.1.2", "baseline"], loc="center right", fontsize=11)
    panel(ax2, "c", "Constraint flags")
    finish(ax2, grid="x")
    save(fig, FIG / "fixes" / "fig3_nothing_observed.png")

    # Figure 4: the other fixes.
    fig = plt.figure(figsize=(13, 10.5))
    gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.42)
    axp, axa, axb, axc = (fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2))

    # a. pLoF possible counts that lost filtered variants above max_af.
    pc = mm[mm.cat == "possible changed"]
    dpos = 100 * (pc["lof.possible_b"] / pc["lof.possible_a"] - 1)
    NUM["possible_changed_removed"] = (
        (pc["lof.possible_a"] - pc["lof.possible_b"])
        .value_counts()
        .sort_index()
        .to_dict()
    )
    NUM["possible_changed_pct"] = dpos.quantile([0.01, 0.5, 0.99]).round(3).to_dict()
    axp.scatter(
        dpos,
        rel[mm.cat == "possible changed"].clip(upper=8),
        s=16,
        color=ORANGE,
        lw=0,
        alpha=0.8,
    )
    mo = NUM["loeuf_rel_change_models only"]["quantiles"][0.5]
    axp.axhline(mo, color=MUTED, lw=1.5, ls="--")
    axp.text(
        -4.3,
        mo - 0.2,
        f"models-only median +{mo:.2f}%",
        color=SECONDARY,
        fontsize=11,
        va="top",
    )
    axp.set_xlim(-4.4, 0.2)
    axp.set_ylim(-1.6, 10.5)
    axp.set_xlabel("pLoF possible count change (%)")
    axp.set_ylabel("LOEUF change from v4.1.2\n(%; top clipped at 8)")
    pcm = NUM["loeuf_rel_change_possible changed"]["quantiles"][0.5]
    note(
        axp,
        f"n = {len(pc)}, each losing 1-{int((pc['lof.possible_a'] - pc['lof.possible_b']).max())}\n"
        f"possible variants; median +{pcm:.2f}%",
        x=0.97,
        y=0.97,
    )
    panel(axp, "a", "Filtered variants above max_af")
    finish(axp, grid="both")

    # b. lof_hc_lc pLI against lof pLI.
    ok = mm["lof.pLI_b"].notna() & mm["lof_hc_lc.pLI_b"].notna()
    axa.scatter(
        mm.loc[ok, "lof.pLI_b"],
        mm.loc[ok, "lof_hc_lc.pLI_b"],
        s=5,
        color=INK,
        alpha=0.35,
        lw=0,
        rasterized=True,
    )
    hi_a = int((mm["lof_hc_lc.pLI_a"] >= 0.9).sum())
    hi_b = int((mm["lof_hc_lc.pLI_b"] >= 0.9).sum())
    same_a = int(np.isclose(mm["lof.pLI_a"], mm["lof_hc_lc.pLI_a"]).sum())
    NUM["pli_hc_lc"] = {
        "ge_0.9": [hi_a, hi_b],
        "equal_to_hc_v412": same_a,
        "equal_to_hc_v413": int(
            np.isclose(mm["lof.pLI_b"], mm["lof_hc_lc.pLI_b"]).sum()
        ),
    }
    axa.set_xlabel("pLI, HC pLoF (lof), v4.1.3\n(v4.1.2: every point on the diagonal)")
    axa.set_ylabel("pLI, HC+LC pLoF (lof_hc_lc)")
    panel(axa, "b", "HC+LC pLI no longer a copy")
    finish(axa, grid="both")

    # c. exome_prop_bp_AN90 where it changed.
    c_a, c_b = (
        "gene_quality_metrics.exome_prop_bp_AN90_a",
        "gene_quality_metrics.exome_prop_bp_AN90_b",
    )
    ch = m[m[c_a].notna() & m[c_b].notna() & ~np.isclose(m[c_a], m[c_b])]
    is_mane = ch.mane_select_a & ch.transcript.str.startswith("ENST")
    axb.scatter(
        ch.loc[~is_mane, c_a],
        ch.loc[~is_mane, c_b],
        s=8,
        color=MUTED,
        alpha=0.6,
        lw=0,
        label=f"other transcripts ({(~is_mane).sum():,})",
    )
    axb.scatter(
        ch.loc[is_mane, c_a],
        ch.loc[is_mane, c_b],
        s=30,
        color=BLUE,
        lw=0,
        label=f"MANE Select ({is_mane.sum():,})",
    )
    axb.plot([0, 1], [0, 1], color=AXIS, lw=1)
    axb.axhline(0.1, color=RED, lw=1)
    axb.text(
        0.98,
        0.12,
        "low_exome_coverage below 0.1",
        color=RED,
        fontsize=11,
        ha="right",
        va="bottom",
    )
    NUM["an90_changed"] = {
        "all": int(len(ch)),
        "mane": int(is_mane.sum()),
        "median_change": round(float((ch[c_b] - ch[c_a]).median()), 4),
    }
    axb.set_xlabel("exome_prop_bp_AN90, v4.1.2")
    axb.set_ylabel("exome_prop_bp_AN90, v4.1.3")
    axb.legend(loc="upper left", fontsize=11, markerscale=1.5)
    panel(axb, "c", "Bases with no AN count as uncovered")
    finish(axb, grid="both")

    # d. segdup / LCR for the PAR genes.
    rows = []
    for col, lab in [
        ("gene_quality_metrics.exome_prop_segdup", "segdup"),
        ("gene_quality_metrics.exome_prop_LCR", "LCR"),
    ]:
        x = m[
            m[col + "_a"].notna()
            & m[col + "_b"].notna()
            & ~np.isclose(m[col + "_a"], m[col + "_b"])
        ]
        for _, r_ in x.iterrows():
            rows.append(
                (
                    f"{r_.gene}{' (MANE)' if r_.mane_select_a else ''}, {lab}",
                    r_.transcript,
                    r_[col + "_a"],
                    r_[col + "_b"],
                )
            )
    NUM["par_segdup_lcr"] = [
        [a_, t_, round(b_, 4), round(c_, 4)] for a_, t_, b_, c_ in rows
    ]
    yr = np.arange(len(rows))[::-1]
    for yi, (_, _, v0, v1) in zip(yr, rows):
        axc.plot([v0, v1], [yi, yi], color=AXIS, lw=2, zorder=1)
        axc.plot(v0, yi, "o", color=MUTED, ms=10, zorder=2)
        axc.plot(v1, yi, "s", color=INK, ms=9, zorder=3)
    axc.set_yticks(yr)
    axc.set_yticklabels([r_[0] for r_ in rows], fontsize=11)
    axc.set_xlim(-0.05, 1.1)
    axc.set_ylim(-0.6, len(rows) - 0.4)
    axc.set_xlabel("proportion of CDS")
    legend_runs(axc, ["v4.1.2", "baseline"], loc="lower right", fontsize=11)
    panel(axc, "d", "PAR genes: chrY copies gone")
    finish(axc, grid="x")
    save(fig, FIG / "fixes" / "fig4_other_fixes.png")

    # Figure 5: LOEUF decile moves.
    fig = plt.figure(figsize=(13, 6))
    gs = fig.add_gridspec(1, 2, wspace=0.42)
    axh, ax0 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    t = pd.crosstab(da, db).reindex(index=range(10), columns=range(10), fill_value=0)
    frac = t.div(t.sum(axis=1), axis=0)
    cmap = LinearSegmentedColormap.from_list(
        "blues", ["#ffffff", "#cde2fb", "#86b6ef", "#2a78d6", "#184f95", "#0d366b"]
    )
    axh.imshow(frac.values, cmap=cmap, vmin=0, vmax=1)
    for i in range(10):
        for j in range(10):
            if t.iloc[i, j]:
                axh.text(
                    j,
                    i,
                    f"{t.iloc[i, j]:,}",
                    ha="center",
                    va="center",
                    fontsize=8,
                    color="white" if frac.iloc[i, j] > 0.5 else INK,
                )
    axh.set_xticks(range(10))
    axh.set_yticks(range(10))
    axh.set_xlabel("v4.1.3 LOEUF decile")
    axh.set_ylabel("v4.1.2 LOEUF decile")
    for sp in axh.spines.values():
        sp.set_visible(False)
    axh.tick_params(length=0)
    axh.set_anchor("N")
    panel(axh, "a", "Decile transitions")
    ys = np.arange(10)
    ax0.barh(
        ys,
        -down.reindex(range(10), fill_value=0),
        color=BLUE,
        height=0.7,
        label="to a lower decile",
    )
    ax0.barh(
        ys,
        up.reindex(range(10), fill_value=0),
        color=RED,
        height=0.7,
        label="to a higher decile",
    )
    ax0.axvline(0, color=AXIS, lw=1)
    ax0.set_yticks(ys)
    ax0.invert_yaxis()
    ax0.set_ylabel("v4.1.2 LOEUF decile")
    ax0.set_xlabel("MANE Select transcripts")
    ax0.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{abs(int(v))}"))
    ax0.set_xlim(-195, 125)
    ax0.legend(loc="upper left")
    note(
        ax0,
        f"{NUM['decile_changed_mane']:,} of\n{len(r):,}\nchange decile,\nall by one",
        x=0.99,
        y=0.40,
    )
    panel(ax0, "b", "Decile moves")
    finish(ax0, grid="x")
    save(fig, FIG / "fixes" / "fig5_deciles.png")


# Section 2: the rr variants against the baseline.


def section_rr(d: dict) -> None:
    """Figure 4: how each rr variant moves LOEUF."""
    b = d["baseline"]
    bm = b[mane(b)]
    rels, by_dec, moved = {}, {}, {}
    for run in RR_RUNS:
        r = d[run]
        m = bm.merge(r[mane(r)], on=KEY, suffixes=("_b", "_r"))
        ok = m["lof.oe_ci.upper_b"].notna() & m["lof.oe_ci.upper_r"].notna()
        rel = 100 * (
            m.loc[ok, "lof.oe_ci.upper_r"] / m.loc[ok, "lof.oe_ci.upper_b"] - 1
        )
        rels[run] = rel
        dec = (
            m["lof.oe_ci.upper_bin_decile_b"].notna()
            & m["lof.oe_ci.upper_bin_decile_r"].notna()
        )
        mv = int(
            (
                m.loc[dec, "lof.oe_ci.upper_bin_decile_b"]
                != m.loc[dec, "lof.oe_ci.upper_bin_decile_r"]
            ).sum()
        )
        moved[run] = (mv, int(dec.sum()))
        q = m.loc[ok & dec].copy()
        q["rel"] = rel
        by_dec[run] = q.groupby(q["lof.oe_ci.upper_bin_decile_b"].astype(int))["rel"]
        NUM[f"{run}_loeuf_rel_change"] = (
            rel.quantile([0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]).round(3).to_dict()
        )
        NUM[f"{run}_loeuf_abs_rel_gt5pct"] = int((rel.abs() > 5).sum())
        NUM[f"{run}_decile_moved"] = [
            mv,
            int(dec.sum()),
            [round(v, 2) for v in wilson(mv, int(dec.sum()))],
        ]

    fig = plt.figure(figsize=(13, 10))
    gs = fig.add_gridspec(
        2, 2, height_ratios=[1, 1], hspace=0.42, wspace=0.62, width_ratios=[1.3, 1]
    )
    ax0, ax1, ax2 = (
        fig.add_subplot(gs[0, 0]),
        fig.add_subplot(gs[0, 1]),
        fig.add_subplot(gs[1, :]),
    )
    bins = np.linspace(-25, 15, 81)
    for run in RR_RUNS:
        ax0.hist(
            rels[run].clip(bins[0], bins[-1]),
            bins=bins,
            histtype="step",
            color=C[run],
            lw=2,
            label=LABEL[run],
            density=True,
        )
    ax0.axvline(0, color=AXIS, lw=1)
    ax0.set_xlabel("LOEUF change vs no rr (%; ends clipped)")
    ax0.set_ylabel("density")
    ax0.set_yscale("log")
    ax0.set_ylim(top=8)
    ax0.legend(loc="upper left")
    note(ax0, f"n = {len(rels['rr_ridge']):,}\nMANE Select", x=0.98, y=0.96)
    panel(ax0, "a", "LOEUF change")
    finish(ax0)

    y = np.arange(len(RR_RUNS))[::-1]
    for yi, run in zip(y, RR_RUNS):
        mv, n = moved[run]
        p = 100 * mv / n
        lo, hi = wilson(mv, n)
        ax1.errorbar(
            p,
            yi,
            xerr=[[p - lo], [hi - p]],
            fmt=MARKER[run],
            color=C[run],
            ms=10,
            capsize=0,
            lw=2,
        )
        ax1.text(hi + 1, yi, f"{p:.1f}%", va="center", fontsize=12, color=INK)
    ax1.set_yticks(y)
    ax1.set_yticklabels([LABEL[r] for r in RR_RUNS])
    ax1.set_xlim(0, 32)
    ax1.set_ylim(-0.6, len(RR_RUNS) - 0.4)
    ax1.set_xlabel(
        f"change LOEUF decile (%, 95% CI;\nn = {moved['rr_ridge'][1]:,} ranked MANE Select)"
    )
    panel(ax1, "b", "Decile changes")
    finish(ax1, grid="x")

    lims = []
    for k, run in enumerate(RR_RUNS):
        g = by_dec[run]
        meds = g.median()
        cis = np.array([boot_ci(v.values, n_boot=500, seed=k) for _, v in g])
        x = meds.index.values + (k - (len(RR_RUNS) - 1) / 2) * 0.15
        ax2.errorbar(
            x,
            meds.values,
            yerr=[meds.values - cis[:, 0], cis[:, 1] - meds.values],
            fmt=MARKER[run] + "-",
            color=C[run],
            ms=7,
            lw=1.8,
            capsize=0,
            label=LABEL[run],
        )
        NUM[f"{run}_median_change_by_decile"] = meds.round(3).to_dict()
        lims.append((cis[:, 0].min(), cis[:, 1].max()))
    ax2.axhline(0, color=AXIS, lw=1)
    ax2.set_xticks(range(10))
    ax2.set_xlabel("LOEUF decile without rr")
    ax2.set_ylabel("median LOEUF change\n(%, 95% CI)")
    # Room above the highest CI for the legend.
    ax2.set_ylim(
        min(-1.2, min(lo for lo, _ in lims) - 0.2), max(hi for _, hi in lims) + 1.0
    )
    ax2.legend(loc="upper left", ncol=3)
    panel(ax2, "c", "Where rr acts")
    finish(ax2)
    save(fig, FIG / "rr" / "fig1_loeuf_change.png")

    fig, ax = plt.subplots(1, len(RR_RUNS), figsize=(9.5, 4.9), sharey=True)
    for k, run in enumerate(RR_RUNS):
        r = d[run]
        m = bm.merge(r[mane(r)], on=KEY, suffixes=("_b", "_r"))
        ok = m["lof.oe_ci.upper_b"].notna() & m["lof.oe_ci.upper_r"].notna()
        ax[k].scatter(
            m.loc[ok, "lof.oe_ci.upper_b"],
            m.loc[ok, "lof.oe_ci.upper_r"],
            s=4,
            color=C[run],
            alpha=0.35,
            lw=0,
            rasterized=True,
        )
        ax[k].plot([0, 2], [0, 2], color=INK, lw=1)
        ax[k].set_xlim(0, 2)
        ax[k].set_ylim(0, 2)
        ax[k].set_xlabel("LOEUF, no rr")
        note(
            ax[k],
            f"{moved[run][0]:,} of {moved[run][1]:,}\nchange decile",
            x=0.04,
            y=0.96,
            ha="left",
        )
        panel(ax[k], "abc"[k], LABEL[run])
        finish(ax[k], grid="both")
    ax[0].set_ylabel("LOEUF with rr")
    fig.tight_layout()
    save(fig, FIG / "rr" / "fig2_loeuf_scatter.png")

    movers = {}
    for run in RR_RUNS:
        r = d[run]
        m = bm.merge(r[mane(r)], on=KEY, suffixes=("_b", "_r"))
        m = m[
            m["lof.oe_ci.upper_b"].notna()
            & m["lof.oe_ci.upper_r"].notna()
            & (m["lof.exp_b"] >= 10)
        ]
        m["delta"] = m["lof.oe_ci.upper_r"] - m["lof.oe_ci.upper_b"]
        top = m.reindex(m.delta.abs().sort_values(ascending=False).index).head(12)
        movers[run] = (
            top[
                [
                    "gene",
                    "chromosome_b",
                    "lof.obs_b",
                    "lof.exp_b",
                    "lof.exp_r",
                    "lof.oe_ci.upper_b",
                    "lof.oe_ci.upper_r",
                    "lof.oe_ci.upper_bin_decile_b",
                    "lof.oe_ci.upper_bin_decile_r",
                ]
            ]
            .round(3)
            .to_dict("records")
        )
    NUM["top_movers"] = movers


# Section 3: which rr to ship.


def gene_lists() -> dict:
    """Load the public gene lists used in the gnomAD constraint papers."""

    def read(name: str) -> set:
        return set(
            pd.read_csv(DATA / "gene_lists" / f"{name}.tsv", header=None)[0].str.upper()
        )

    hi = set().union(
        *(
            read(f"haploinsufficiency_{s}_curated_2016")
            for s in ["severe", "moderate", "mild"]
        )
    )
    return {
        "Haploinsufficient": (
            hi | read("clingen_level3_genes_2018_09_13"),
            [0],
            "decile 0",
        ),
        "Autosomal dominant": (read("all_ad"), [0], "decile 0"),
        "Autosomal recessive": (read("all_ar"), [0, 1], "deciles 0-1"),
        "Olfactory receptors": (read("olfactory_receptors"), [9], "decile 9"),
        "Homozygous LoF tolerant": (
            read("homozygous_lof_tolerant_twohit"),
            [9],
            "decile 9",
        ),
    }


HISTONE = r"^(H1-|H2AC|H2BC|H3C|H4C|H2AW|H2BW|H3-|H4-)"
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def syn_frame(d: dict) -> pd.DataFrame:
    """Synonymous obs and expected of every run, joined on MANE Select transcripts."""
    base = d["baseline"][mane(d["baseline"])].set_index(KEY)
    f = base[["chromosome", "gene_flags", "syn.obs", "syn.exp"]].rename(
        columns={"syn.obs": "obs", "syn.exp": "exp_baseline"}
    )
    for run in RUNS:
        if run == "baseline":
            continue
        r = d[run][mane(d[run])].set_index(KEY)
        f[f"exp_{run}"] = r["syn.exp"]
    f = f.dropna(subset=[f"exp_{r}" for r in RUNS] + ["obs"])
    f = f[(f[[f"exp_{r}" for r in RUNS]] > 0).all(axis=1)]
    gene = f.index.get_level_values("gene").to_series(index=f.index).fillna("")
    f["category"] = np.where(
        f.gene_flags.str.contains("low_exome_mapping_quality"),
        "low mapping quality",
        np.where(
            f.gene_flags.str.contains("low_exome_coverage"),
            "low coverage",
            np.where(
                gene.str.match(HISTONE),
                "histone genes",
                np.where(f.gene_flags != "", "other flag", "no flag"),
            ),
        ),
    )
    f["core"] = (
        f.chromosome.isin(AUTOSOMES) & (f.gene_flags == "") & (f.exp_baseline >= 20)
    )
    return f


def syn_z(f: pd.DataFrame, run: str, mask: pd.Series) -> np.ndarray:
    """Level-free synonymous z of a run: expected rescaled to the observed total over ``mask``."""
    o, e = f.loc[mask, "obs"], f.loc[mask, f"exp_{run}"]
    e = e * o.sum() / e.sum()
    return ((o - e) / np.sqrt(e)).values


def syn_z2(d: dict) -> dict:
    """Squared level-free synonymous z per run, on all MANE Select and on the core set."""
    f = syn_frame(d)
    all_mask = pd.Series(True, index=f.index)
    return {
        "all": {r: syn_z(f, r, all_mask) ** 2 for r in RUNS},
        "core": {r: syn_z(f, r, f.core) ** 2 for r in RUNS},
    }


def section_noise(d: dict) -> None:
    """Figure 6: where the synonymous noise comes from, and the outliers."""
    RUNS = SHOWN
    f = syn_frame(d)
    all_mask = pd.Series(True, index=f.index)
    NUM["syn_sets"] = {"all": int(len(f)), "core": int(f.core.sum())}
    fig = plt.figure(figsize=(13, 10.8))
    gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.42, width_ratios=[1, 1.15])
    ax0, ax1, ax2 = (
        fig.add_subplot(gs[0, 0]),
        fig.add_subplot(gs[0, 1]),
        fig.add_subplot(gs[1, :]),
    )

    # a. Mean z^2 by expected-count bin (core set): noise grows with size.
    bins = [20, 50, 100, 200, 400, 800, 1e9]
    core = f[f.core]
    cut = pd.cut(core.exp_baseline, bins, right=False)
    labels = ["20-50", "50-100", "100-200", "200-400", "400-800", "≥800"]
    NUM["noise_by_size"] = {}
    for k, run in enumerate(RUNS):
        z2 = pd.Series(syn_z(f, run, f.core) ** 2, index=core.index)
        g = z2.groupby(cut, observed=True)
        means = g.mean().values
        cis = np.array(
            [boot_ci(v.values, stat=np.mean, n_boot=300, seed=k) for _, v in g]
        )
        x = np.arange(len(means)) + (k - (len(RUNS) - 1) / 2) * 0.1
        ax0.errorbar(
            x,
            means,
            yerr=[means - cis[:, 0], cis[:, 1] - means],
            fmt=MARKER[run] + "-",
            color=C[run],
            ms=6,
            lw=1.6,
            capsize=0,
            label=LABEL[run],
        )
        NUM["noise_by_size"][run] = dict(zip(labels, [round(v, 3) for v in means]))
    NUM["noise_by_size_n"] = dict(
        zip(labels, [int(v) for v in cut.value_counts(sort=False).values])
    )
    ax0.axhline(1, color=AXIS, lw=1)
    ax0.set_xticks(range(len(labels)))
    ax0.set_xticklabels(labels, rotation=30, ha="right")
    ax0.set_xlabel("expected synonymous variants")
    ax0.set_ylabel("noise: mean z² (95% CI)")
    ax0.legend(loc="upper left", fontsize=11)
    panel(ax0, "a", "Noise grows with gene size")
    finish(ax0)

    # b. What the all-transcript noise is made of: outliers and flagged genes.
    parts = {}
    for run in RUNS:
        z = pd.Series(syn_z(f, run, all_mask), index=f.index)
        z2 = z**2
        n = len(z2)
        out = z.abs() > 8
        parts[run] = {
            "|z| > 8 outliers": float(z2[out].sum() / n),
            "other flagged or chrX/Y or < 20 expected": float(
                z2[~out & ~f.core].sum() / n
            ),
            "core set": float(z2[~out & f.core].sum() / n),
        }
    NUM["noise_parts_all"] = {
        r: {k: round(v, 3) for k, v in p.items()} for r, p in parts.items()
    }
    y = np.arange(len(RUNS))[::-1]
    left = np.zeros(len(RUNS))
    short = {
        "core set": "core set",
        "other flagged or chrX/Y or < 20 expected": "other",
        "|z| > 8 outliers": "|z| > 8",
    }
    for part, col in [
        ("core set", BLUE),
        ("other flagged or chrX/Y or < 20 expected", AXIS),
        ("|z| > 8 outliers", RED),
    ]:
        vals = np.array([parts[r][part] for r in RUNS])
        ax1.barh(
            y, vals, left=left, color=col, height=0.6, edgecolor="white", linewidth=2
        )
        ax1.text(
            left[0] + vals[0] / 2,
            y[0] + 0.42,
            short[part],
            ha="center",
            va="bottom",
            fontsize=11,
            color=INK,
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5),
        )
        left += vals
    for yi, tot in zip(y, left):
        ax1.text(tot + 0.08, yi, f"{tot:.2f}", va="center", fontsize=11, color=INK)
    ax1.set_yticks(y)
    ax1.set_yticklabels([LABEL[r] for r in RUNS])
    ax1.set_xlim(0, 6.3)
    ax1.set_ylim(-0.5, len(RUNS) - 0.1)
    ax1.set_xlabel(
        f"all MANE Select noise (n = {len(f):,}),\nsplit by where it comes from"
    )
    panel(ax1, "b", "Where the noise comes from")
    finish(ax1, grid="x")

    # c. Outliers by category and direction.
    combos = [
        ("deficit", "low mapping quality"),
        ("deficit", "no flag"),
        ("excess", "histone genes"),
        ("excess", "low coverage"),
        ("excess", "no flag"),
    ]
    counts = {}
    for run in RUNS:
        z = pd.Series(syn_z(f, run, all_mask), index=f.index)
        out = z.abs() > 8
        dirn = np.where(z > 0, "excess", "deficit")
        tab = (
            pd.Series(1, index=f.index[out])
            .groupby([dirn[out.values], f.category[out].values])
            .sum()
        )
        counts[run] = {f"{a} | {b}": int(tab.get((a, b), 0)) for a, b in combos}
        counts[run]["total"] = int(out.sum())
    NUM["syn_outliers"] = counts
    yc = np.arange(len(combos))[::-1]
    for k, run in enumerate(RUNS):
        vals = [counts[run][f"{a} | {b}"] for a, b in combos]
        ax2.plot(
            vals,
            yc + ((len(RUNS) - 1) / 2 - k) * 0.14,
            MARKER[run],
            color=C[run],
            ms=8,
            ls="none",
            label=LABEL[run],
        )
    ax2.set_yticks(yc)
    ax2.set_yticklabels([f"{a}: {b}" for a, b in combos])
    ax2.set_xlabel("synonymous outliers, |z| > 8 (all MANE Select)")
    ax2.legend(loc="center right", fontsize=11)
    panel(ax2, "c", "Outliers")
    finish(ax2, grid="x")
    save(fig, FIG / "rr" / "fig4_noise_outliers.png")


def read_shet(data: Path = DATA) -> pd.DataFrame:
    """Read gnomAD v4 LoF s_het (Kar et al. 2026, Supplementary Table 3) from ``data``."""
    shet = pd.read_excel(
        data / "shet" / "kar2026_supp_table3.xlsx", sheet_name="LoF_s_het"
    )
    return shet.rename(columns={"Posterior_mean": "shet"})[["gene_id", "shet"]]


def section_shet(d: dict) -> None:
    """Figure 7: synonymous o/e and the rr LOEUF change by s_het decile."""
    RUNS = SHOWN
    shet = read_shet()
    base = d["baseline"]
    keep = base[mane(base) & base.chromosome.isin(AUTOSOMES) & (base.gene_flags == "")][
        KEY
    ]
    keep = keep.merge(shet, on="gene_id")
    keep["dec"] = pd.qcut(
        keep.shet.rank(method="first", ascending=False), 10, labels=False
    )
    NUM["shet_n"] = int(len(keep))
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw={"wspace": 0.3})
    for k, run in enumerate(RUNS):
        r = d[run][mane(d[run])][KEY + ["syn.obs", "syn.exp", "lof.oe_ci.upper"]].merge(
            keep, on=KEY
        )
        g = r.groupby("dec")
        obs, exp = g["syn.obs"].sum(), g["syn.exp"].sum()
        oe = obs / exp
        lo, hi = (obs - 1.96 * np.sqrt(obs)) / exp, (obs + 1.96 * np.sqrt(obs)) / exp
        NUM[f"{run}_syn_oe_by_shet_decile"] = oe.round(4).to_dict()
        NUM[f"{run}_syn_oe_by_shet_range"] = round(float(oe.max() - oe.min()), 4)
        x = oe.index.values + (k - (len(RUNS) - 1) / 2) * 0.1
        ax[0].errorbar(
            x,
            oe.values,
            yerr=[oe.values - lo.values, hi.values - oe.values],
            fmt=MARKER[run] + "-",
            color=C[run],
            ms=6,
            lw=1.8,
            capsize=0,
            label=LABEL[run],
        )
    ax[0].axhline(1, color=AXIS, lw=1)
    ax[0].set_xticks(range(10))
    ax[0].set_xlabel("s_het decile (0 = most constrained)")
    ax[0].set_ylabel("synonymous o/e (95% CI)")
    ax[0].legend(loc="upper left", fontsize=11)
    panel(ax[0], "a", "Synonymous o/e by s_het decile")
    finish(ax[0])

    b = base[mane(base)][KEY + ["lof.oe_ci.upper"]].merge(keep, on=KEY)
    shet_lims = []
    for k, run in enumerate(RR_RUNS):
        r = d[run][mane(d[run])][KEY + ["lof.oe_ci.upper"]]
        m = b.merge(r, on=KEY, suffixes=("_b", "_r")).dropna(
            subset=["lof.oe_ci.upper_b", "lof.oe_ci.upper_r"]
        )
        m["rel"] = 100 * (m["lof.oe_ci.upper_r"] / m["lof.oe_ci.upper_b"] - 1)
        g = m.groupby("dec")["rel"]
        meds = g.median()
        cis = np.array([boot_ci(v.values, n_boot=500, seed=k) for _, v in g])
        x = meds.index.values + (k - (len(RR_RUNS) - 1) / 2) * 0.15
        ax[1].errorbar(
            x,
            meds.values,
            yerr=[meds.values - cis[:, 0], cis[:, 1] - meds.values],
            fmt=MARKER[run] + "-",
            color=C[run],
            ms=7,
            lw=1.8,
            capsize=0,
            label=LABEL[run],
        )
        NUM[f"{run}_median_change_by_shet_decile"] = meds.round(3).to_dict()
        shet_lims.append((cis[:, 0].min(), cis[:, 1].max()))
    ax[1].axhline(0, color=AXIS, lw=1)
    ax[1].set_xticks(range(10))
    ax[1].set_xlabel("s_het decile (0 = most constrained)")
    ax[1].set_ylabel("median LOEUF change vs no rr\n(%, 95% CI)")
    # Room above the highest CI for the three-row legend.
    ax[1].set_ylim(
        min(-0.6, min(lo for lo, _ in shet_lims) - 0.2),
        max(hi for _, hi in shet_lims) + 1.8,
    )
    ax[1].legend(loc="upper left", fontsize=11, ncol=1)
    panel(ax[1], "b", "Where rr acts, by s_het")
    finish(ax[1])
    save(fig, FIG / "rr" / "fig5_shet.png")


def section_ship(d: dict) -> None:
    """Figures 5-6: synonymous checks and gene lists."""
    RUNS = SHOWN
    fig = plt.figure(figsize=(13, 10.5))
    gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.55, width_ratios=[1.3, 1])
    ax = [
        fig.add_subplot(gs[0, 0]),
        fig.add_subplot(gs[0, 1]),
        fig.add_subplot(gs[1, 0]),
        fig.add_subplot(gs[1, 1]),
    ]
    disp = {}
    for k, run in enumerate(RUNS):
        r = ranked(d[run])
        g = r.groupby(r["lof.oe_ci.upper_bin_decile"].astype(int))
        obs, exp = g["syn.obs"].sum(), g["syn.exp"].sum()
        oe = obs / exp
        lo = (obs - 1.96 * np.sqrt(obs)) / exp
        hi = (obs + 1.96 * np.sqrt(obs)) / exp
        NUM[f"{run}_syn_oe_by_decile"] = oe.round(4).to_dict()
        NUM[f"{run}_syn_oe_by_decile_range"] = round(float(oe.max() - oe.min()), 4)
        x = oe.index.values + (k - (len(RUNS) - 1) / 2) * 0.1
        ax[0].errorbar(
            x,
            oe.values,
            yerr=[oe.values - lo.values, hi.values - oe.values],
            fmt=MARKER[run] + "-",
            color=C[run],
            ms=6,
            lw=1.8,
            capsize=0,
            label=LABEL[run],
        )
        med = g["syn.oe"].median()
        mci = np.array(
            [boot_ci(v.dropna().values, n_boot=300, seed=k) for _, v in g["syn.oe"]]
        )
        NUM[f"{run}_syn_oe_median_by_decile"] = med.round(4).to_dict()
        ax[2].errorbar(
            x,
            med.values,
            yerr=[med.values - mci[:, 0], mci[:, 1] - med.values],
            fmt=MARKER[run] + "-",
            color=C[run],
            ms=6,
            lw=1.8,
            capsize=0,
            label=LABEL[run],
        )
        m = d[run][mane(d[run]) & (d[run]["syn.exp"] > 0)]
        NUM[f"{run}_syn_total_oe"] = round(
            float(m["syn.obs"].sum() / m["syn.exp"].sum()), 5
        )
    z2 = syn_z2(d)
    for k, run in enumerate(RUNS):
        for sname in ["all", "core"]:
            v = z2[sname][run]
            disp.setdefault(sname, {})[run] = (
                float(v.mean()),
                *boot_ci(v, stat=np.mean, n_boot=500, seed=k),
                len(v),
            )
    NUM["syn_dispersion"] = {
        sn: {k: [round(x, 4) for x in v[:3]] + [v[3]] for k, v in dd.items()}
        for sn, dd in disp.items()
    }
    # Paired difference from no rr on the core set, bootstrapping transcripts.
    diffs = {}
    for k, run in enumerate(RR_RUNS):
        dchi = z2["core"][run] - z2["core"]["baseline"]
        diffs[run] = [
            round(float(dchi.mean()), 4),
            *[round(x, 4) for x in boot_ci(dchi, stat=np.mean, n_boot=1000, seed=k)],
        ]
    NUM["syn_dispersion_diff_vs_no_rr"] = diffs
    yd = np.arange(len(RR_RUNS))[::-1]
    for yi, run in zip(yd, RR_RUNS):
        v, lo, hi = diffs[run]
        ax[3].errorbar(
            v,
            yi,
            xerr=[[v - lo], [hi - v]],
            fmt=MARKER[run],
            color=C[run],
            ms=10,
            capsize=0,
            lw=2,
        )
        ax[3].text(
            v, yi + 0.22, f"{v:+.2f}", ha="center", va="bottom", fontsize=12, color=INK
        )
    ax[3].axvline(0, color=AXIS, lw=1)
    ax[3].set_yticks(yd)
    ax[3].set_yticklabels([LABEL[r] for r in RR_RUNS])
    ax[3].set_ylim(-0.5, len(RR_RUNS) - 0.2)
    ax[3].set_xlim(min(v[1] for v in diffs.values()) - 0.12, 0.12)
    ax[3].set_xlabel("noise change vs no rr, core set\n(same transcripts, 95% CI)")
    panel(ax[3], "d", "Paired change")
    finish(ax[3], grid="x")
    ax[0].axhline(1, color=AXIS, lw=1)
    ax[0].set_xticks(range(10))
    ax[0].set_xlabel("LOEUF decile (each run's own)")
    ax[0].set_ylabel("synonymous o/e")
    ax[0].legend(loc="upper left")
    panel(ax[0], "a", "Synonymous o/e by LOEUF decile")
    finish(ax[0])
    ax[2].axhline(1, color=AXIS, lw=1)
    ax[2].set_xticks(range(10))
    ax[2].set_xlabel("LOEUF decile (each run's own)")
    ax[2].set_ylabel("median synonymous o/e")
    note(ax[2], "median per decile, 95% CI", x=0.04, y=0.98, ha="left")
    panel(ax[2], "c", "Median synonymous o/e")
    finish(ax[2])

    y = np.arange(len(RUNS))[::-1]
    for yi, run in zip(y, RUNS):
        for sname, off, fill in [("all", 0.17, "none"), ("core", -0.17, C[run])]:
            v, lo, hi, n = disp[sname][run]
            ax[1].errorbar(
                v,
                yi + off,
                xerr=[[v - lo], [hi - v]],
                fmt=MARKER[run],
                color=C[run],
                mfc=fill,
                ms=9,
                capsize=0,
                lw=2,
            )
            ax[1].text(
                hi + 0.08, yi + off, f"{v:.2f}", va="center", fontsize=11, color=INK
            )
    ax[1].set_yticks(y)
    ax[1].set_yticklabels([LABEL[r] for r in RUNS])
    ax[1].set_xlim(0.4, 6.2)
    ax[1].legend(
        handles=[
            plt.Line2D(
                [],
                [],
                color=SECONDARY,
                marker="o",
                mfc="none",
                ls="none",
                ms=9,
                label=f"all ({disp['all']['baseline'][3]:,})",
            ),
            plt.Line2D(
                [],
                [],
                color=SECONDARY,
                marker="o",
                ls="none",
                ms=9,
                label=f"core ({disp['core']['baseline'][3]:,})",
            ),
        ],
        loc="upper left",
        fontsize=11,
        handletextpad=0.1,
        borderaxespad=0.1,
    )
    ax[1].set_xlabel("noise: mean z², 95% CI (1 = Poisson)")
    panel(ax[1], "b", "Synonymous noise")
    finish(ax[1], grid="x")
    save(fig, FIG / "rr" / "fig3_syn_oe_noise.png")

    lists = gene_lists()
    fig, ax = plt.subplots(figsize=(13, 6.2))
    rows = list(lists.items())
    yb = np.arange(len(rows))[::-1] * 1.0
    for (name, (genes, decs, dlabel)), y0 in zip(rows, yb):
        NUM[f"genelist_{name}"] = {}
        for k, run in enumerate(RUNS):
            r = ranked(d[run])
            inl = r.gene.str.upper().isin(genes)
            n = int(inl.sum())
            kk = int(
                r.loc[inl, "lof.oe_ci.upper_bin_decile"].astype(int).isin(decs).sum()
            )
            p = 100 * kk / n
            lo, hi = wilson(kk, n)
            yy = y0 + ((len(RUNS) - 1) / 2 - k) * 0.15
            ax.errorbar(
                p,
                yy,
                xerr=[[p - lo], [hi - p]],
                fmt=MARKER[run],
                color=C[run],
                ms=7,
                capsize=0,
                lw=1.5,
            )
            NUM[f"genelist_{name}"][run] = {
                "n": n,
                "k": kk,
                "pct": round(p, 2),
                "ci": [round(lo, 2), round(hi, 2)],
            }
    ax.set_yticks(yb)
    ax.set_yticklabels(
        [
            f"{name}\n{dl}, n = {NUM[f'genelist_{name}']['baseline']['n']:,}"
            for name, (_, _, dl) in rows
        ],
        fontsize=12,
    )
    ax.set_xlim(0, 100)
    ax.set_xlabel("genes of the list in the decile(s) (%, 95% CI)")
    legend_runs(ax, RUNS, loc="lower right")
    finish(ax, grid="x")
    fig.tight_layout()
    save(fig, FIG / "rr" / "fig6_gene_lists.png")

    fig, axes = plt.subplots(2, 3, figsize=(13, 8.6), sharex=True)
    axes = axes.ravel()
    for j, (name, (genes, _, _)) in enumerate(rows):
        axj = axes[j]
        for run in RUNS:
            r = ranked(d[run])
            inl = r.gene.str.upper().isin(genes)
            fr = (
                100
                * inl.groupby(r["lof.oe_ci.upper_bin_decile"].astype(int)).sum()
                / inl.sum()
            )
            axj.plot(
                fr.index,
                fr.values,
                MARKER[run] + "-",
                color=C[run],
                ms=5,
                lw=1.5,
                label=LABEL[run],
            )
        axj.axhline(10, color=AXIS, lw=1)
        axj.set_xticks(range(10))
        axj.set_title(
            f"{name}\nn = {NUM[f'genelist_{name}']['baseline']['n']:,}",
            loc="left",
            fontsize=13,
        )
        finish(axj)
        if j % 3 == 0:
            axj.set_ylabel("genes in the decile (%)")
        if j >= 2:
            axj.set_xlabel("LOEUF decile")
            axj.tick_params(labelbottom=True)
    axes[-1].axis("off")
    legend_runs(axes[-1], RUNS, loc="center", fontsize=13)
    note(axes[-1], "grey line: 10%, no enrichment", x=0.5, y=0.12, ha="center")
    fig.tight_layout()
    save(fig, FIG / "rr" / "fig6b_gene_lists_by_decile.png")


# Section 4: known genes.


def section_genes(d: dict) -> None:
    """Figure 7: well-known haploinsufficient genes across the runs."""
    RUNS = SHOWN
    known = [
        "SCN2A",
        "SYNGAP1",
        "ARID1B",
        "CHD8",
        "DYRK1A",
        "SHANK3",
        "ANKRD11",
        "KMT2D",
        "NSD1",
        "PTEN",
        "NF1",
        "TSC2",
        "SCN1A",
        "STXBP1",
        "FOXP1",
        "MED13L",
        "KMT2A",
        "EHMT1",
    ]
    rows = []
    for run in RUNS:
        r = d[run][mane(d[run])].set_index("gene")
        for g in known:
            if g in r.index:
                rows.append(
                    {
                        "gene": g,
                        "run": run,
                        "loeuf": r.loc[g, "lof.oe_ci.upper"],
                        "decile": r.loc[g, "lof.oe_ci.upper_bin_decile"],
                        "lower": r.loc[g, "lof.oe_ci.lower"],
                        "oe": r.loc[g, "lof.oe"],
                    }
                )
    df = pd.DataFrame(rows)
    NUM["known_genes_missing"] = [g for g in known if g not in set(df.gene)]
    known = [g for g in known if g in set(df.gene)]
    k = df.pivot(index="gene", columns="run", values="loeuf")[RUNS].loc[known]
    dec = df.pivot(index="gene", columns="run", values="decile")[RUNS].loc[known]
    NUM["known_genes"] = k.round(3).to_dict(orient="index")
    NUM["known_genes_deciles"] = dec.to_dict(orient="index")
    base = df[df.run == "baseline"].set_index("gene").loc[known]
    order = base.sort_values("loeuf").index.tolist()
    fig, ax = plt.subplots(figsize=(11, 8.5))
    y = np.arange(len(order))[::-1]
    yi = dict(zip(order, y))
    ax.hlines(
        [yi[g] for g in order],
        base.loc[order, "lower"],
        base.loc[order, "loeuf"],
        color=AXIS,
        lw=6,
        zorder=1,
        label="o/e 90% CI, no rr",
    )
    for j, run in enumerate(RUNS):
        ax.plot(
            k.loc[order, run],
            [yi[g] + ((len(RUNS) - 1) / 2 - j) * 0.13 for g in order],
            MARKER[run],
            color=C[run],
            ms=7,
            ls="none",
            label=LABEL[run],
            zorder=3,
        )
    ax.set_yticks(y)
    ax.set_yticklabels(order)
    ax.set_xlabel("LOEUF (o/e upper bound)")
    ax.legend(loc="upper right")
    finish(ax, grid="x")
    fig.tight_layout()
    save(fig, FIG / "rr" / "fig7_known_genes.png")


def main() -> None:
    """Make every figure and write the numbers."""
    apply()
    for sub in ["fixes", "rr"]:
        (FIG / sub).mkdir(parents=True, exist_ok=True)
    d = {r: load(r) for r in RUNS}
    section_fixes(d)
    section_rr(d)
    section_ship(d)
    section_noise(d)
    section_shet(d)
    section_genes(d)
    with open(FIG / "numbers.json", "w") as f:
        json.dump(NUM, f, indent=1, default=str)


if __name__ == "__main__":
    main()
