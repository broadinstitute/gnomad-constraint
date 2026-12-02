"""
Look closer at the v4.1.3 synonymous plateau: how much genes vary within a context, and AN%.

Two figures, from the run without rr (the plateau and coverage models are fit before rr):

- ``figures/rr/plateau_gene_spread.png``: Fig. 14a at full width, one column per non-CpG
  context, ordered by mutation rate. For each context, the share of possible synonymous
  sites observed pooled over all genes (dot), and its spread across genes with at least
  ``MIN_SITES`` possible sites of that context (bars: 25-75% thick, 10-90% thin); grey: the
  10-90% spread binomial sampling alone would give those genes. Lines: the straight line
  and the saturating curve at each context's mutation rate. b: the genes' 10-90% spread
  over the spread from sampling alone.
- ``figures/rr/plateau_by_an.png``: the training contexts by exome AN% (the share of
  samples with an allele number at the site). a: share of possible sites by AN%; b: each
  context's share observed, relative to its own share at AN >= 90%, with the released
  coverage correction; c: O/E under the released model (straight line times coverage
  correction) by substitution type.

Inputs: the high-coverage MANE Select cells of ``../mu_calibration``'s per-transcript
export (``--cells``, local only) and the training table in ``data/``. Writes the small
summaries ``data/plateau_gene_spread.tsv`` and ``data/plateau_by_an.tsv`` (used when the
per-transcript export isn't there) and ``figures/numbers_plateau_detail.json``. Run from
the report folder: ``python scripts/plateau_detail.py``.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from analysis import load_training, ols  # noqa: E402
from report_style import (  # noqa: E402
    INK,
    MUTED,
    SECONDARY,
    apply,
    finish,
    note,
    panel,
    save,
)
from ridge_sat import CURVE, curve, poisson_ci  # noqa: E402

DATA = Path("data")
FIG = Path("figures")
SPREAD = DATA / "plateau_gene_spread.tsv"
BY_AN = DATA / "plateau_by_an.tsv"
MIN_SITES = 20
"""Possible sites of a context a gene needs to count in the per-gene spread."""
MIN_GENES = 50
"""Genes below which a context's spread ratio is drawn pale (too few to be stable)."""
SUBST = ["A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "CpG C>T"]
SUBST_C = dict(
    zip(
        SUBST,
        ["#1baf7a", "#2a78d6", "#9d8ee0", "#eb6834", "#c4302b", "#e8a317", "#3a3a3a"],
    )
)
"""Substitution colours, as in the mu calibration report."""
AN_BINS = [20, 30, 40, 50, 60, 70, 80, 85, 90, 95, 100, 101]
AN_LABELS = [
    "20-29",
    "30-39",
    "40-49",
    "50-59",
    "60-69",
    "70-79",
    "80-84",
    "85-89",
    "90-94",
    "95-99",
    "100",
]
COVERAGE_MODEL = (-0.13667433811842974, 0.014712192570365922)
"""The released v4.1.3 coverage model, [intercept, slope] on AN% (models_and_globals.log)."""
COVERAGE_CUTOFF = 90
NUM = {}


def substitution(ref: pd.Series, alt: pd.Series, cpg: pd.Series) -> pd.Series:
    """Name substitutions with an A or C reference, CpG C>T apart (contexts are A/C)."""
    sub = ref.astype(str) + ">" + alt.astype(str)
    return sub.where(~((sub == "C>T") & cpg), "CpG C>T")


def training(params: dict) -> pd.DataFrame:
    """Autosomal training rows with the line's and the curve's predicted share."""
    t = load_training("v4.1.3")
    t = t[t.genomic_region == "autosome_or_par"].copy()
    t["cpg"] = t.cpg.astype(str).str.lower() == "true"
    t["obs"] = t.obs.fillna(0)
    t["sub"] = substitution(t.ref, t.alt, t.cpg)
    hi = t[t.exomes_coverage >= COVERAGE_CUTOFF]
    for cpg in (False, True):
        p = (
            hi[hi.cpg == cpg]
            .groupby(["context", "ref", "alt", "methylation_level"])
            .agg(
                obs=("obs", "sum"),
                pos=("possible_variants", "sum"),
                mu=("mu_snp", "first"),
            )
            .reset_index()
        )
        a, b = ols(p)
        sel = t.cpg == cpg
        t.loc[sel, "line"] = a + b * t.loc[sel, "mu_snp"]
        t.loc[sel, "curve"] = curve(
            params, "autosome_or_par", cpg, t.loc[sel, "mu_snp"]
        )
    return t


def gene_spread(cells: str, t: pd.DataFrame) -> pd.DataFrame:
    """Per non-CpG context: pooled share, its spread across genes, and sampling alone."""
    if not Path(cells).exists():
        return pd.read_csv(SPREAD, sep="\t")
    d = pd.read_parquet(cells)
    d = d[(d.csq == "syn") & d.high & ~d.cpg]
    key = ["context", "ref", "alt"]
    g = (
        d.groupby(["transcript", *key], observed=True)
        .agg(n=("possible", "sum"), k=("observed", "sum"))
        .reset_index()
    )
    rng = np.random.default_rng(0)
    rows = []
    for (ctx, ref, alt), c in g.groupby(key, observed=True):
        p = c.k.sum() / c.n.sum()
        big = c[c.n >= MIN_SITES]
        share = (big.k / big.n).to_numpy()
        # Sampling alone: each gene's count drawn from its n at the pooled share.
        sim = rng.binomial(np.repeat(big.n.to_numpy(), 20), p) / np.repeat(
            big.n.to_numpy(), 20
        )
        q = np.percentile(share, [10, 25, 50, 75, 90]) if len(big) else [np.nan] * 5
        qs = np.percentile(sim, [10, 90]) if len(big) else [np.nan] * 2
        rows.append(
            {
                "context": ctx,
                "ref": ref,
                "alt": alt,
                "sites": int(c.n.sum()),
                "observed": int(c.k.sum()),
                "genes": int(len(big)),
                "p10": q[0],
                "p25": q[1],
                "p50": q[2],
                "p75": q[3],
                "p90": q[4],
                "sampling_p10": qs[0],
                "sampling_p90": qs[1],
            }
        )
    out = pd.DataFrame(rows)
    mu = (
        t[~t.cpg]
        .groupby(key)
        .agg(mu=("mu_snp", "first"), line=("line", "first"), curve=("curve", "first"))
    )
    out = out.merge(mu.reset_index(), on=key, validate="one_to_one")
    out.to_csv(SPREAD, sep="\t", index=False, float_format="%.5g")
    return out


def by_an(t: pd.DataFrame) -> pd.DataFrame:
    """Observed, possible and expected (line x coverage correction) by context and AN%."""
    t = t.copy()
    cov = t.exomes_coverage
    corr = np.where(
        cov < COVERAGE_CUTOFF, COVERAGE_MODEL[0] + COVERAGE_MODEL[1] * cov, 1.0
    )
    t["expected"] = t.possible_variants * t.line * corr
    t["an_bin"] = pd.cut(cov, AN_BINS, labels=AN_LABELS, right=False)
    out = (
        t.groupby(
            ["context", "ref", "alt", "methylation_level", "sub", "an_bin"],
            observed=True,
        )
        .agg(
            observed=("obs", "sum"),
            possible=("possible_variants", "sum"),
            expected=("expected", "sum"),
        )
        .reset_index()
    )
    out.to_csv(BY_AN, sep="\t", index=False, float_format="%.5g")
    return out


def spread_figure(s: pd.DataFrame) -> None:
    """Fig. 14a at full width with the spread across genes."""
    s = s.sort_values("mu").reset_index(drop=True)
    s["sub"] = substitution(s.ref, s.alt, pd.Series(False, index=s.index))
    s["share"] = s.observed / s.sites
    x = np.arange(len(s))
    fig = plt.figure(figsize=(13, 9))
    grid = fig.add_gridspec(2, 1, height_ratios=[3, 1], hspace=0.16)
    ax, bx = fig.add_subplot(grid[0]), fig.add_subplot(grid[1])
    ax.vlines(x, s.sampling_p10, s.sampling_p90, color="#d9d8d2", lw=7, zorder=1)
    for sub, g in s.groupby("sub"):
        col = SUBST_C[sub]
        ax.vlines(g.index, g.p10, g.p90, color=col, lw=1.2, zorder=2)
        ax.vlines(g.index, g.p25, g.p75, color=col, lw=4, zorder=2)
        ax.plot(g.index, g.share, "o", ms=5, color="white", mec=col, mew=1.5, zorder=3)
    ax.plot(x, s.line, color=INK, lw=2, zorder=4, label="straight line (released)")
    ax.plot(
        x,
        s.curve,
        color=MUTED,
        lw=2,
        ls="--",
        zorder=4,
        label="saturating curve (ridge + curve run)",
    )
    handles = [
        plt.Line2D([], [], color=SUBST_C[k], lw=4, label=k) for k in SUBST[:-1]
    ] + [
        plt.Line2D([], [], color="#d9d8d2", lw=7, label="sampling alone, 10-90%"),
        plt.Line2D([], [], color=INK, lw=2, label="straight line (released)"),
        plt.Line2D(
            [],
            [],
            color=MUTED,
            lw=2,
            ls="--",
            label="saturating curve (ridge + curve run)",
        ),
    ]
    ax.legend(handles=handles, loc="upper left", ncol=3, fontsize=11, handlelength=1.6)
    note(
        ax,
        f"dot: all genes pooled; bars: genes with ≥ {MIN_SITES} possible sites\n"
        "of the context (thick 25-75%, thin 10-90%)",
        x=0.99,
        y=0.04,
    )
    ax.texts[-1].set_va("bottom")
    ax.set_ylabel("share of possible sites observed")
    ax.set_xlim(-0.8, len(s) - 0.2)
    ax.set_ylim(0, None)
    ax.set_xticks(x)
    ax.tick_params(axis="x", labelbottom=False)
    top = ax.secondary_xaxis("top")
    ticks = [int(i) for i in np.linspace(0, len(s) - 1, 9)]
    top.set_xticks(ticks)
    top.set_xticklabels([f"{s.mu[i] * 1e8:.2g}" for i in ticks], fontsize=11)
    top.set_xlabel("mutation rate μ (× 10⁻⁸)", fontsize=12)
    panel(ax, "a", "Non-CpG synonymous sites, per context and across genes", pad=48)
    finish(ax, grid=None)

    ratio = (s.p90 - s.p10) / (s.sampling_p90 - s.sampling_p10)
    few = s.genes < MIN_GENES
    bx.bar(
        x[~few],
        ratio[~few],
        width=0.7,
        color=[SUBST_C[k] for k in s["sub"][~few]],
        lw=0,
    )
    bx.bar(
        x[few],
        ratio[few],
        width=0.7,
        color=[SUBST_C[k] for k in s["sub"][few]],
        alpha=0.3,
        lw=0,
    )
    note(bx, f"pale: fewer than {MIN_GENES} genes", x=0.99, y=0.97)
    bx.axhline(1, color=SECONDARY, lw=1, ls="--")
    bx.set_xticks(x)
    bx.set_xticklabels(
        [f"{c[0]}[{r}>{a}]{c[2]}" for c, r, a in zip(s.context, s.ref, s.alt)],
        rotation=90,
        fontsize=8,
    )
    bx.set_xlim(-0.8, len(s) - 0.2)
    bx.set_ylabel("spread across genes\n÷ sampling alone")
    panel(bx, "b", None)
    finish(bx, grid=None)
    NUM["gene_spread"] = {
        "contexts": int(len(s)),
        "genes per context (median)": int(s.genes.median()),
        "spread ratio median": round(float(ratio.median()), 2),
        "spread ratio range": [
            round(float(ratio.min()), 2),
            round(float(ratio.max()), 2),
        ],
    }
    save(fig, FIG / "rr" / "plateau_gene_spread.png")


def an_figure(b: pd.DataFrame) -> None:
    """Draw the training contexts by AN%."""
    fig = plt.figure(figsize=(13, 11))
    grid = fig.add_gridspec(3, 1, height_ratios=[0.7, 2, 1.6], hspace=0.35)
    ax = [fig.add_subplot(grid[i]) for i in range(3)]
    x = np.arange(len(AN_LABELS))
    tot = b.groupby("an_bin", observed=True).possible.sum().reindex(AN_LABELS)
    share = 100 * tot / tot.sum()
    ax[0].bar(x, share, width=0.7, color=MUTED)
    for xi, v in zip(x, share):
        ax[0].text(xi, v, f"{v:.1f}%", ha="center", va="bottom", fontsize=10)
    ax[0].set_xticks(x)
    ax[0].set_xticklabels([])
    ax[0].set_ylabel("share of\npossible sites (%)")
    panel(ax[0], "a", "Where the sites are")
    finish(ax[0], grid=None)

    # b. Each context's share observed relative to its share at AN >= 90%.
    key = ["context", "ref", "alt", "methylation_level"]
    hi = (
        b[b.an_bin.isin(["90-94", "95-99", "100"])]
        .groupby(key)
        .agg(o=("observed", "sum"), n=("possible", "sum"))
    )
    hi_share = (hi.o / hi.n).rename("hi")
    r = b.merge(hi_share.reset_index(), on=key)
    r["rel"] = r.observed / r.possible / r.hi
    for (*_, sub), g in r.groupby([*key, "sub"]):
        g = g.set_index("an_bin").reindex(AN_LABELS)
        ax[1].plot(x, g.rel, "-", color=SUBST_C[sub], lw=0.8, alpha=0.55)
    mids = np.array([25, 35, 45, 55, 65, 75, 82.5, 87.5, 92.5, 97.5, 100])
    model = np.where(
        mids < COVERAGE_CUTOFF, COVERAGE_MODEL[0] + COVERAGE_MODEL[1] * mids, 1
    )
    ax[1].plot(
        x, model, "s-", color=INK, lw=2.5, ms=7, label="released coverage correction"
    )
    ax[1].axhline(1, color=SECONDARY, lw=1, ls="--")
    ax[1].axvline(7.5, color=SECONDARY, lw=1, ls=":")
    ax[1].text(
        7.55,
        0.02,
        "cutoff 90%",
        transform=ax[1].get_xaxis_transform(),
        fontsize=11,
        color=SECONDARY,
    )
    handles = [plt.Line2D([], [], color=SUBST_C[k], lw=2, label=k) for k in SUBST]
    handles.append(
        plt.Line2D(
            [], [], color=INK, lw=2.5, marker="s", label="released coverage correction"
        )
    )
    ax[1].legend(handles=handles, loc="upper left", ncol=4, fontsize=11)
    ax[1].set_xticks(x)
    ax[1].set_xticklabels([])
    ax[1].set_ylim(0, 1.6)
    ax[1].set_ylabel("share observed, relative to\nthe context at AN ≥ 90%")
    panel(ax[1], "b", "Each context (one line each) against AN%")
    finish(ax[1], grid=None)

    # c. O/E under the released model, by substitution type.
    NUM["oe_by_an"] = {}
    tot_oe = b.observed.sum() / b.expected.sum()
    for j, sub in enumerate(SUBST):
        g = (
            b[b["sub"] == sub]
            .groupby("an_bin", observed=True)
            .agg(o=("observed", "sum"), e=("expected", "sum"))
            .reindex(AN_LABELS)
        )
        oe = g.o / g.e / tot_oe
        ci = np.array([poisson_ci(o, e * tot_oe) for o, e in zip(g.o, g.e)])
        xs = x + (j - 3) * 0.09
        ax[2].vlines(xs, ci[:, 0], ci[:, 1], color=SUBST_C[sub], lw=1.2)
        ax[2].plot(xs, oe, "o-", color=SUBST_C[sub], ms=5, lw=1, label=sub)
        NUM["oe_by_an"][sub] = dict(zip(AN_LABELS, oe.round(3).tolist()))
    all_ = b.groupby("an_bin", observed=True).agg(
        o=("observed", "sum"), e=("expected", "sum")
    )
    NUM["oe_by_an"]["all"] = dict(
        zip(AN_LABELS, (all_.o / all_.e / tot_oe).reindex(AN_LABELS).round(3).tolist())
    )
    ax[2].axhline(1, color=SECONDARY, lw=1, ls="--")
    ax[2].axvline(7.5, color=SECONDARY, lw=1, ls=":")
    ax[2].set_xticks(x)
    ax[2].set_xticklabels(AN_LABELS)
    ax[2].set_xlabel("exome AN% (share of samples with an allele number at the site)")
    ax[2].set_ylabel("O/E, released model\n(relative to all)")
    ax[2].set_ylim(0.6, 1.8)
    panel(ax[2], "c", "O/E with the coverage correction, by substitution type")
    finish(ax[2], grid=None)
    NUM["share_of_sites_by_an"] = dict(zip(AN_LABELS, share.round(2).tolist()))
    save(fig, FIG / "rr" / "plateau_by_an.png")


def main(cells: str) -> None:
    """Make both figures."""
    params = {
        (p["genomic_region"], p["cpg"]): (p["a"], p["b"])
        for p in json.load(open(CURVE))
    }
    t = training(params)
    apply()
    spread_figure(gene_spread(cells, t))
    an_figure(by_an(t))
    with open(FIG / "numbers_plateau_detail.json", "w") as f:
        json.dump(NUM, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--cells",
        default="../../mu_calibration/data/cells_by_transcript_v4.1.3.parquet",
        help="The mu calibration report's per-transcript cell export.",
    )
    main(p.parse_args().cells)
