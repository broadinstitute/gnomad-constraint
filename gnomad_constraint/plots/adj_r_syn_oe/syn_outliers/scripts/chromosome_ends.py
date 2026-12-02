"""
Show the synonymous excess near chromosome ends, and how much of it the ridge rr fixes.

Uses the autosomal genes of ``data/v413_rr.tsv.gz`` without a gene flag, segdup share
>= 0.5, exome AN90 < 0.5 or histone name (``analysis.py``'s "none of these"), with their
GRCh38 positions; chrX is left out because rr is 1 there. o/e is relative: the group's
summed observed over summed expected, divided by the same over all these genes.

- **a, b:** o/e along chr8 and chr16 in 2 Mb windows, for v2.1.1, v4.1.3 without rr
  and with ridge (shaded: 95% bootstrap interval without rr).
- **c:** o/e by distance from the nearer chromosome end, outside distal 16q and 8p.
- **d:** for each group, the excess without rr ("needed") against the factor ridge
  applies to its expected counts ("applied": expected with ridge over expected without,
  both relative to all genes), and what is left with ridge.
- **e:** the same for the unflagged outliers near chromosome ends outside those regions.
- **f:** needed against applied for each gene in the two regions or within 10 Mb of an
  end.

Run from this folder: ``python scripts/chromosome_ends.py``.
"""

import json
import sys
from pathlib import Path

# This folder goes first, so that ``analysis`` is this folder's, not v413_comparison's.
sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "v413_comparison" / "scripts")
)
sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from analysis import load  # noqa: E402
from report_style import (  # noqa: E402
    AQUA,
    AXIS,
    BLUE,
    GRID,
    INK,
    MUTED,
    ORANGE,
    SECONDARY,
    apply,
    finish,
    note,
    panel,
    save,
)

FIG = Path("figures")
CHROM_LEN = dict(
    zip(
        [f"chr{i}" for i in range(1, 23)],
        [
            248956422,
            242193529,
            198295559,
            190214555,
            181538259,
            170805979,
            159345973,
            145138636,
            138394717,
            133797422,
            135086622,
            133275309,
            114364328,
            107043718,
            101991189,
            90338345,
            83257441,
            80373285,
            58617616,
            64444167,
            46709983,
            50818468,
        ],
    )
)
"""GRCh38 autosome lengths."""
RUNS = {
    "v2": ("v2.1.1", MUTED),
    "norr": ("v4.1.3 no rr", INK),
    "ridge": ("v4.1.3 ridge", BLUE),
}
REGIONS = {
    "16q": ("chr16 beyond 80 Mb", "chr16", 80e6, None, ORANGE),
    "8p": ("chr8 before 20 Mb", "chr8", None, 20e6, AQUA),
}
"""The two regions with excess left after ridge: label, chromosome, start, end, colour."""
END_BINS = [0, 2, 5, 10, 20, 300]
END_LABELS = ["< 2", "2-5", "5-10", "10-20", "> 20"]
NAMED = [
    "WFS1",
    "KCNV2",
    "KIAA2026",
    "RECQL4",
    "DNAH17",
    "MED16",
    "EP300",
    "ARHGAP8",
    "HSP90AA1",
]
"""Unflagged outliers in all three runs within 10 Mb of an end, outside 16q and 8p."""
NUM = {}


def rel(d: pd.DataFrame, base: pd.DataFrame, run: str) -> float:
    """Synonymous o/e of ``d`` relative to ``base``."""
    k = base[f"obs_{run}"].sum() / base[f"exp_{run}"].sum()
    return float(d[f"obs_{run}"].sum() / d[f"exp_{run}"].sum() / k)


def rel_ci(d: pd.DataFrame, base: pd.DataFrame, run: str, n: int = 1000) -> tuple:
    """95% bootstrap interval of ``rel`` over the genes of ``d``."""
    k = base[f"obs_{run}"].sum() / base[f"exp_{run}"].sum()
    o, e = d[f"obs_{run}"].to_numpy(), d[f"exp_{run}"].to_numpy()
    idx = np.random.default_rng(0).integers(0, len(d), (n, len(d)))
    v = o[idx].sum(axis=1) / e[idx].sum(axis=1) / k
    return tuple(np.percentile(v, [2.5, 97.5]))


def needed(d: pd.DataFrame, base: pd.DataFrame) -> float:
    """Relative o/e without rr: the factor expected would need to fit observed."""
    return rel(d, base, "norr")


def applied(d: pd.DataFrame, base: pd.DataFrame) -> float:
    """Get the factor ridge puts on expected, relative to what it puts on all genes."""
    k = base.exp_ridge.sum() / base.exp_norr.sum()
    return float(d.exp_ridge.sum() / d.exp_norr.sum() / k)


def track(
    ax: plt.Axes, u: pd.DataFrame, chrom: str, region: tuple, letter: str
) -> None:
    """Panels a and b: relative o/e along one chromosome in 2 Mb windows."""
    g = u[u.chromosome == chrom]
    edges = np.arange(0, CHROM_LEN[chrom] + 2e6, 2e6)
    mids, vals, lo, hi = [], {r: [] for r in RUNS}, [], []
    for a, b in zip(edges[:-1], edges[1:]):
        w = g[(g.start_position >= a) & (g.start_position < b)]
        mids.append((a + b) / 2e6)
        ok = len(w) >= 4
        for r in RUNS:
            vals[r].append(rel(w, u, r) if ok else np.nan)
        ci = rel_ci(w, u, "norr", n=300) if ok else (np.nan, np.nan)
        lo.append(ci[0])
        hi.append(ci[1])
    label, _, start, end, col = region
    ax.axvspan(
        (start or 0) / 1e6, (end or CHROM_LEN[chrom]) / 1e6, color=col, alpha=0.12, lw=0
    )
    ax.fill_between(mids, lo, hi, color=INK, alpha=0.12, lw=0)
    for r, (lab, c) in RUNS.items():
        ax.plot(mids, vals[r], "-", color=c, lw=1.8 if r != "v2" else 1.4, label=lab)
    ax.axhline(1, color=AXIS, lw=1)
    ax.set_xlabel(f"{chrom} position (Mb, GRCh38)")
    ax.set_ylabel("synonymous o/e, relative")
    ax.set_ylim(0.6, 1.8)
    NUM[f"track_{chrom}"] = {
        f"{m:.0f}": [
            None if np.isnan(v) else round(v, 3)
            for v in (vals["v2"][i], vals["norr"][i], vals["ridge"][i])
        ]
        for i, m in enumerate(mids)
    }
    panel(ax, letter, chrom)
    note(
        ax,
        f"shaded: {label}",
        x=0.98 if start else 0.02,
        y=0.97,
        ha="right" if start else "left",
    )
    finish(ax, grid=None)


def main() -> None:
    """Draw the chromosome-end figure."""
    m = load("v413_rr")
    u = m[(m.cat == "none of these") & m.chromosome.isin(CHROM_LEN)].copy()
    u["end_dist"] = [
        min(s, CHROM_LEN[c] - e) / 1e6
        for c, s, e in zip(u.chromosome, u.start_position, u.end_position)
    ]
    in_region = {}
    for key, (_, chrom, start, end, _) in REGIONS.items():
        sel = u.chromosome == chrom
        if start:
            sel &= u.start_position > start
        if end:
            sel &= u.start_position < end
        in_region[key] = sel
    other = ~in_region["16q"] & ~in_region["8p"]
    NUM["n_genes"] = len(u)

    apply()
    fig = plt.figure(figsize=(13, 15))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.1], hspace=0.45, wspace=0.3)
    ax = {
        k: fig.add_subplot(gs[i, j])
        for k, (i, j) in zip("abcdef", [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1)])
    }

    track(ax["a"], u, "chr8", REGIONS["8p"], "a")
    track(ax["b"], u, "chr16", REGIONS["16q"], "b")
    ax["a"].legend(loc="upper right", fontsize=12)

    # c. Distance from the nearer end, outside the two regions.
    u["end_bin"] = pd.cut(u.end_dist, END_BINS, labels=END_LABELS, right=False)
    x = np.arange(len(END_LABELS))
    NUM["by_end_distance"] = {}
    for j, (r, (lab, col)) in enumerate(RUNS.items()):
        vals, lo, hi = [], [], []
        for b in END_LABELS:
            g = u[other & (u.end_bin == b)]
            vals.append(rel(g, u, r))
            ci = rel_ci(g, u, r)
            lo.append(ci[0])
            hi.append(ci[1])
        vals, lo, hi = map(np.array, (vals, lo, hi))
        NUM["by_end_distance"][lab] = dict(zip(END_LABELS, vals.round(3).tolist()))
        ax["c"].errorbar(
            x + (j - 1) * 0.15,
            vals,
            yerr=[vals - lo, hi - vals],
            fmt="o-",
            color=col,
            ms=6,
            lw=1.6,
            capsize=0,
            label=lab,
        )
    ns = [int((other & (u.end_bin == b)).sum()) for b in END_LABELS]
    ax["c"].axhline(1, color=AXIS, lw=1)
    ax["c"].set_xticks(x)
    ax["c"].set_xticklabels(END_LABELS)
    ax["c"].set_xlabel("distance from the nearer chromosome end (Mb)")
    ax["c"].set_ylabel("synonymous o/e, relative (95% CI)")
    note(
        ax["c"],
        f"outside 16q and 8p\nn = {min(ns):,}-{max(ns):,} genes per bin",
        x=0.98,
        y=0.97,
    )
    panel(ax["c"], "c", "Near chromosome ends")
    finish(ax["c"], grid=None)

    # d. Needed against applied, per group.
    groups = [
        ("chr16 > 80 Mb", in_region["16q"], ORANGE),
        ("chr8 < 20 Mb", in_region["8p"], AQUA),
        ("other, < 2 Mb from an end", other & (u.end_dist < 2), MUTED),
        ("other, 2-5 Mb", other & (u.end_dist >= 2) & (u.end_dist < 5), MUTED),
        ("other, 5-10 Mb", other & (u.end_dist >= 5) & (u.end_dist < 10), MUTED),
        ("rest, > 10 Mb", other & (u.end_dist >= 10), MUTED),
    ]
    y = np.arange(len(groups))[::-1]
    NUM["needed_applied"] = {}
    for yi, (lab, sel, col) in zip(y, groups):
        g = u[sel]
        nd, ap, lf = needed(g, u), applied(g, u), rel(g, u, "ridge")
        NUM["needed_applied"][lab] = {
            "n": len(g),
            "needed": round(nd, 3),
            "applied": round(ap, 3),
            "left": round(lf, 3),
        }
        ax["d"].plot([ap, nd], [yi, yi], color=AXIS, lw=2, zorder=1)
        ax["d"].plot(nd, yi, "o", color=INK, ms=10, zorder=3)
        ax["d"].plot(ap, yi, "o", color=BLUE, ms=10, zorder=3)
        ax["d"].text(
            max(nd, ap) + 0.02,
            yi,
            f"n = {len(g):,}",
            va="center",
            fontsize=11,
            color=SECONDARY,
        )
    ax["d"].axvline(1, color=AXIS, lw=1)
    ax["d"].set_yticks(y)
    ax["d"].set_yticklabels([g[0] for g in groups], fontsize=12)
    ax["d"].set_xlim(0.95, 1.5)
    ax["d"].set_ylim(-0.6, len(groups) - 0.4)
    ax["d"].set_xlabel("factor on expected, relative")
    ax["d"].plot([], [], "o", color=INK, ms=9, label="needed (o/e without rr)")
    ax["d"].plot([], [], "o", color=BLUE, ms=9, label="applied by ridge")
    ax["d"].legend(loc="lower right", fontsize=12)
    panel(ax["d"], "d", "Needed vs applied")
    finish(ax["d"], grid=None)

    # e. The named unflagged outliers near ends, outside the two regions.
    g = m[m.gene.isin(NAMED)].copy()
    kn = u.obs_norr.sum() / u.exp_norr.sum()
    ka = u.exp_ridge.sum() / u.exp_norr.sum()
    g["needed"] = g.obs_norr / g.exp_norr / kn
    g["applied"] = g.exp_ridge / g.exp_norr / ka
    g = g.sort_values("needed")
    ye = np.arange(len(g))
    for yi, (_, r) in zip(ye, g.iterrows()):
        ax["e"].plot([r.applied, r.needed], [yi, yi], color=AXIS, lw=2, zorder=1)
        ax["e"].plot(r.needed, yi, "o", color=INK, ms=9, zorder=3)
        ax["e"].plot(r.applied, yi, "o", color=BLUE, ms=9, zorder=3)
    NUM["named"] = (
        g.set_index("gene")[["needed", "applied"]].round(3).to_dict(orient="index")
    )
    ax["e"].axvline(1, color=AXIS, lw=1)
    ax["e"].set_yticks(ye)
    ax["e"].set_yticklabels(
        [f"{r.gene} ({r.chromosome[3:]})" for _, r in g.iterrows()], fontsize=12
    )
    ax["e"].set_xlabel("factor on expected, relative")
    panel(ax["e"], "e", "Other outliers near ends")
    finish(ax["e"], grid=None)

    # f. Needed against applied for each gene in the two regions or within 10
    # Mb of an end.
    near = u[(u.end_dist < 10) | in_region["16q"] | in_region["8p"]].copy()
    near["needed"] = near.obs_norr / near.exp_norr / kn
    near["applied"] = near.exp_ridge / near.exp_norr / ka
    for sel, col, lab, s in [
        (other.loc[near.index], MUTED, "other genes < 10 Mb from an end", 8),
        (in_region["8p"].loc[near.index], AQUA, "chr8 < 20 Mb", 16),
        (in_region["16q"].loc[near.index], ORANGE, "chr16 > 80 Mb", 16),
    ]:
        d = near[sel]
        ax["f"].scatter(
            d.applied,
            d.needed.clip(0, 2.5),
            s=s,
            color=col,
            alpha=0.6,
            lw=0,
            label=f"{lab} ({len(d):,})",
            rasterized=True,
        )
    ax["f"].plot([0.8, 1.4], [0.8, 1.4], color=AXIS, lw=1)
    r = near.needed.corr(near.applied, method="spearman")
    NUM["spearman_needed_applied_near_ends"] = round(float(r), 3)
    NUM["applied_quantiles_near_ends"] = (
        near.applied.quantile([0.05, 0.5, 0.95]).round(3).tolist()
    )
    ax["f"].set_xlim(0.85, 1.35)
    ax["f"].set_ylim(0, 2.5)
    ax["f"].set_xlabel("applied by ridge (per gene)")
    ax["f"].set_ylabel("needed: o/e without rr (per gene)")
    ax["f"].legend(loc="upper left", fontsize=11, markerscale=1.5)
    note(ax["f"], f"Spearman ρ = {r:.2f}; line y = x", x=0.98, y=0.06)
    panel(ax["f"], "f", "Per gene")
    finish(ax["f"], grid=None)

    save(fig, FIG / "chromosome_ends.png")
    with open(FIG / "numbers_chromosome_ends.json", "w") as f:
        json.dump(NUM, f, indent=1, default=str)
        f.write("\n")


if __name__ == "__main__":
    main()
