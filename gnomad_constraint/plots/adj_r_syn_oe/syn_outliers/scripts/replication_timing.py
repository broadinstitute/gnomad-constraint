"""
Check whether replication timing could explain synonymous excess that rr leaves behind.

Before adding replication timing as an rr feature, this looks at it gene by gene: the
mean replication timing over each gene body, against synonymous o/e in v2.1.1, v4.1.3
without rr, v4.1.3 with the ridge rr, and v4.1.3 with ridge and the saturating plateau
curve.

Replication timing is the ENCODE UW Repli-seq wavelet-smoothed signal (hg19; higher is
earlier) for GM12878 (lymphoblastoid), BG02ES (embryonic stem cells) and IMR90
(fibroblasts), from
``https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeUwRepliSeq/``
(``wgEncodeUwRepliSeq{Gm12878,Bg02es,Imr90}WaveSignalRep1.bigWig``, about 10 MB each,
not committed; put them in ``data/rt/``). Gene bodies use the GRCh37 coordinates of the
v2.1.1 by-gene file, kept in ``data/v413_rr.tsv.gz`` by ``analysis.py --prepare``.

The genes are the autosomal ones without a gene flag, segdup share >= 0.5, exome AN90
< 0.5 or histone name (``analysis.py``'s "none of these"), so mapping and coverage
problems don't drive the result; chrX is left out because rr is 1 there. o/e is relative:
the group's summed observed over summed expected, divided by the same over all these
genes, with 95% bootstrap intervals over genes.

Run from this folder: ``python scripts/replication_timing.py``. It needs pyBigWig only
when ``data/rt_by_gene.tsv.gz`` has to be rebuilt.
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

try:
    import pyBigWig  # noqa: E402
except ImportError:  # Only needed to rebuild data/rt_by_gene.tsv.gz.
    pyBigWig = None

DATA = Path("data")
FIG = Path("figures")
RT_TABLE = DATA / "rt_by_gene.tsv.gz"
LINES = {"gm12878": "Gm12878", "bg02es": "Bg02es", "imr90": "Imr90"}
LINE_LABEL = {"gm12878": "GM12878", "bg02es": "BG02ES", "imr90": "IMR90"}
RUNS = {
    "v2": ("v2.1.1", MUTED),
    "norr": ("v4.1.3 no rr", INK),
    "ridge": ("v4.1.3 ridge", BLUE),
    "sat": ("v4.1.3 ridge + curve", AQUA),
}
RT_BINS = [0, 25, 35, 45, 55, 65, 75, 100]
"""Replication timing bins (wavelet signal; low is late), finer at the late end."""
SPAN_BINS = [0, 3e5, 1e6, 1e8]
SPAN_LABELS = ["< 300 kb", "300 kb-1 Mb", "> 1 Mb"]
NUM = {}


def gene_rt(m: pd.DataFrame) -> pd.DataFrame:
    """Mean replication timing over each gene body, per cell line."""
    if pyBigWig is None:
        raise ImportError("Rebuilding data/rt_by_gene.tsv.gz needs pyBigWig.")
    out = m[["gene_id", "transcript"]].copy()
    for key, name in LINES.items():
        bw = pyBigWig.open(
            str(DATA / "rt" / f"wgEncodeUwRepliSeq{name}WaveSignalRep1.bigWig")
        )
        sizes = bw.chroms()
        vals = []
        for c, s, e in zip(m.chrom37, m.start37, m.end37):
            chrom = f"chr{c}"
            if chrom not in sizes or pd.isna(s):
                vals.append(np.nan)
                continue
            s, e = int(s), int(min(e, sizes[chrom]))
            v = bw.stats(chrom, s, max(e, s + 1), type="mean")[0]
            vals.append(np.nan if v is None else v)
        out[f"rt_{key}"] = vals
    return out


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


def main() -> None:
    """Rebuild the replication timing table if needed, then draw the figure."""
    m = load("v413_rr")
    if not RT_TABLE.exists():
        gene_rt(m).to_csv(RT_TABLE, sep="\t", index=False)
    m = m.merge(pd.read_csv(RT_TABLE, sep="\t"), on=["gene_id", "transcript"])
    cols = [f"rt_{k}" for k in LINES]
    m["rt"] = m[cols].mean(axis=1)
    u = m[(m.cat == "none of these") & m.rt.notna() & (m.chromosome != "chrX")].copy()
    u["span"] = u.end37 - u.start37
    u["rt_bin"] = pd.cut(u.rt, RT_BINS, right=False)
    u["span_bin"] = pd.cut(u.span, SPAN_BINS, labels=SPAN_LABELS, right=False)
    NUM["n_genes"] = len(u)
    NUM["spearman_between_lines"] = u[cols].corr(method="spearman").round(3).to_dict()
    NUM["median_rt"] = {
        "all": round(float(u.rt.median()), 1),
        "span > 1 Mb": round(float(u.rt[u.span >= 1e6].median()), 1),
    }

    apply()
    fig, ax = plt.subplots(1, 3, figsize=(13, 5.2), gridspec_kw={"wspace": 0.45})
    labels = [f"{b.left:.0f}-{b.right:.0f}" for b in u.rt_bin.cat.categories]
    x = np.arange(len(labels))

    # a. Relative o/e by replication timing bin, per run.
    NUM["by_rt_bin"] = {}
    for j, (run, (lab, col)) in enumerate(RUNS.items()):
        vals, lo, hi = [], [], []
        for b, g in u.groupby("rt_bin", observed=False):
            vals.append(rel(g, u, run))
            ci = rel_ci(g, u, run)
            lo.append(ci[0])
            hi.append(ci[1])
        vals, lo, hi = map(np.array, (vals, lo, hi))
        NUM["by_rt_bin"][lab] = dict(zip(labels, vals.round(3).tolist()))
        ax[0].errorbar(
            x + (j - (len(RUNS) - 1) / 2) * 0.16,
            vals,
            yerr=[vals - lo, hi - vals],
            fmt="o-",
            color=col,
            ms=6,
            lw=1.6,
            capsize=0,
            label=lab,
        )
    ns = u.groupby("rt_bin", observed=False).size().tolist()
    NUM["rt_bin_n"] = dict(zip(labels, ns))
    ax[0].axhline(1, color=AXIS, lw=1)
    ax[0].set_xticks(x)
    ax[0].set_xticklabels(labels, rotation=35, ha="right", fontsize=12)
    ax[0].set_xlabel("replication timing (late → early)")
    ax[0].set_ylabel("synonymous o/e, relative (95% CI)")
    ax[0].legend(loc="upper right", fontsize=12)
    note(ax[0], f"n = {ns[0]} to {max(ns):,} genes per bin", x=0.03, y=0.06, ha="left")
    panel(ax[0], "a", "By replication timing")
    finish(ax[0], grid=None)

    # b. Long genes at matched replication timing (no rr).
    NUM["span_within_rt"] = {}
    groups = [
        ("< 25", u.rt < 25),
        ("25-45", (u.rt >= 25) & (u.rt < 45)),
        ("≥ 45", u.rt >= 45),
    ]
    colors = [ORANGE, SECONDARY, MUTED]
    for j, ((glab, sel), col) in enumerate(zip(groups, colors)):
        vals, lo, hi, nn = [], [], [], []
        for sb in SPAN_LABELS:
            g = u[sel & (u.span_bin == sb)]
            nn.append(len(g))
            if len(g) < 8:
                vals.append(np.nan)
                lo.append(np.nan)
                hi.append(np.nan)
                continue
            vals.append(rel(g, u, "norr"))
            ci = rel_ci(g, u, "norr")
            lo.append(ci[0])
            hi.append(ci[1])
        vals, lo, hi = map(np.array, (vals, lo, hi))
        NUM["span_within_rt"][glab] = {
            s: [None if np.isnan(v) else round(float(v), 3), n]
            for s, v, n in zip(SPAN_LABELS, vals, nn)
        }
        xs = np.arange(3) + (j - 1) * 0.16
        ax[1].errorbar(
            xs,
            vals,
            yerr=[vals - lo, hi - vals],
            fmt="o-",
            color=col,
            ms=6,
            lw=1.6,
            capsize=0,
            label=f"timing {glab}",
        )
    ax[1].axhline(1, color=AXIS, lw=1)
    ax[1].set_xticks(range(3))
    ax[1].set_xticklabels(SPAN_LABELS, fontsize=12)
    ax[1].set_xlabel("gene span")
    ax[1].set_ylabel("synonymous o/e, relative (v4.1.3 no rr)")
    ax[1].legend(loc="upper left", fontsize=12)
    panel(ax[1], "b", "By length")
    finish(ax[1], grid=None)

    # c. The three cell lines separately (no rr).
    NUM["by_rt_bin_per_line"] = {}
    for j, (key, col) in enumerate(zip(LINES, [INK, ORANGE, BLUE])):
        b = pd.cut(u[f"rt_{key}"], RT_BINS, right=False)
        vals = np.array([rel(g, u, "norr") for _, g in u.groupby(b, observed=False)])
        NUM["by_rt_bin_per_line"][key] = dict(zip(labels, vals.round(3).tolist()))
        ax[2].plot(x, vals, "o-", color=col, ms=6, lw=1.6, label=LINE_LABEL[key])
    ax[2].axhline(1, color=AXIS, lw=1)
    ax[2].set_xticks(x)
    ax[2].set_xticklabels(labels, rotation=35, ha="right", fontsize=12)
    ax[2].set_xlabel("replication timing (late → early)")
    ax[2].set_ylabel("synonymous o/e, relative (v4.1.3 no rr)")
    ax[2].legend(loc="center right", fontsize=12)
    r = NUM["spearman_between_lines"]
    note(
        ax[2],
        f"Spearman between lines:\n{min(r['rt_gm12878']['rt_bg02es'], r['rt_gm12878']['rt_imr90'], r['rt_bg02es']['rt_imr90']):.2f}"
        f"-{max(r['rt_gm12878']['rt_bg02es'], r['rt_gm12878']['rt_imr90'], r['rt_bg02es']['rt_imr90']):.2f}",
        x=0.03,
        y=0.97,
        ha="left",
    )
    panel(ax[2], "c", "By cell line")
    finish(ax[2], grid=None)

    lo_y = min(a.get_ylim()[0] for a in ax)
    hi_y = max(a.get_ylim()[1] for a in ax)
    for a in ax:
        a.set_ylim(lo_y, hi_y)
    save(fig, FIG / "replication_timing.png")
    with open(FIG / "numbers_rt.json", "w") as f:
        json.dump(NUM, f, indent=1, default=str)
        f.write("\n")


if __name__ == "__main__":
    main()
