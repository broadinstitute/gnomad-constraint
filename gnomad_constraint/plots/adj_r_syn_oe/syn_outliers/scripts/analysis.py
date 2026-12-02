"""
Compare synonymous z-score outliers across gnomAD releases and the v4.1.3 rr.

Two figures, each with panel a drawn in the style of ``../followup/rr_outliers.png``:

- ``v2_v4``: gnomAD v2.1.1 against v4.1.2, redrawing the February 2026 analysis
  (``~/repos/gnomad_lof``, ``zscore_outlier_analysis_report.md``) from the public
  releases.
- ``v413_rr``: v2.1.1, v4.1.3 without rr and v4.1.3 with the ridge rr.

Panels:

- **a:** synonymous outliers split into deficits and excesses, and by the newest run's
  gene flag (low mapping quality, low coverage, histone gene, none of these);
- **b:** each gene's synonymous z in one run against another, for every pair of runs;
- **c:** the same for synonymous o/e.

``v413_rr_overlap`` shows which v4.1.3 outliers each run calls (UpSet-style, leaving out
those in v2.1.1 only) and, in b-e, what the ones without a flag share: chromosome ends, a
missense excess, late replication (``data/rt_by_gene.tsv.gz``, from
``replication_timing.py``).

Points in b and c are coloured by the same gene flag as a. v2.1.1 genes are matched to
v4 Ensembl MANE Select transcripts on Ensembl gene ID (v2.1.1 ``lof_metrics.by_gene``
holds one canonical transcript per gene), and every panel of a figure uses the genes in
all of its runs.

z is ``(obs - exp) / sqrt(exp)``, so positive means more variants than expected; the
pipelines store the opposite sign as ``z_raw``. Each run's outlier cutoff is its
pipeline's: |z| > 5 in v2 (gnomad_lof ``constraint_basics.py``), |z| > 8 in v4.

Run from this folder. ``--prepare`` rebuilds the matched tables in ``data/`` from the
public v2.1.1 by-gene file
(``gs://gcp-public-data--gnomad/release/2.1.1/constraint/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz``)
and the slim release exports that ``../v413_comparison/scripts/export_release_compare.py``
writes to ``../v413_comparison/data/`` (not committed: about 22 MB each); without it the
script plots from the committed tables.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "v413_comparison" / "scripts")
)
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from report_style import (  # noqa: E402
    AXIS,
    GRID,
    INK,
    MUTED,
    SECONDARY,
    apply,
    finish,
    panel,
    save,
    wilson,
)

DATA = Path("data")
FIG = Path("figures")
HISTONE = r"^(?:H1-|H2AC|H2BC|H3C|H4C|H2AW|H2BW|H3-|H4-)"
PARTIAL_AN90 = 0.5
"""Exome AN90 below which an unflagged gene counts as partly covered (the flag is < 0.1)."""
SEGDUP = 0.5
"""Share of coding bases in segmental duplications above which an unflagged gene counts."""
YELLOW, AQUA_C, VIOLET = "#eda100", "#1baf7a", "#6250d6"
CATS = [
    ("low_exome_mapping_quality flag", YELLOW),
    (f"no flag, but exome segdup ≥ {SEGDUP}", YELLOW),
    ("low_exome_coverage flag", AQUA_C),
    (f"no flag, but exome AN90 < {PARTIAL_AN90}", AQUA_C),
    ("histone genes", VIOLET),
    ("none of these", None),
]
"""
Gene groups in stacking order.

The flag colours are the validated palette's yellow, aqua and violet, which pass every
all-pairs check (``validate_palette.js --pairs all``). Two groups of unflagged genes share
a flag's colour with white dots in the bars and hollow points in the scatters, because a
mapping or coverage problem may still explain them: genes whose coding sequence is mostly
in segmental duplications (exome segdup share >= ``SEGDUP``, next to the mapping-quality
flag, which needs mean AS_MQ < 50) and genes with exome AN90 (the share of coding bases
with AN >= 90%) under ``PARTIAL_AN90`` (next to the coverage flag, set below 0.1). Light
tints of yellow and aqua were too close to each other to tell apart. A gene with both
flags counts as low mapping quality, a histone gene stays a histone gene, and an
unflagged gene in both extra groups counts as segdup. Other unflagged genes are ink bars
and light grey points.
"""
SEGDUP_CAT, PARTIAL = CATS[1][0], CATS[3][0]
SUBS = {SEGDUP_CAT, PARTIAL}
"""The unflagged groups drawn in a flag's colour with dots or hollow points."""
NONE_POINT = AXIS
RUNS = {
    "v2": ("v2.1.1", 5),
    "v412": ("v4.1.2", 8),
    "norr": ("v4.1.3 no rr", 8),
    "ridge": ("v4.1.3 ridge", 8),
}
"""Each run's short name and its pipeline's outlier cutoff."""
CHROM_LEN = dict(
    zip(
        [f"chr{i}" for i in range(1, 23)] + ["chrX"],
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
            156040895,
        ],
    )
)
"""GRCh38 autosome and chrX lengths."""
NEAR_END = 10e6
"""Distance from a chromosome end within which a gene counts as near one."""
MIS_HIGH = 1.2
"""Missense o/e (v4.1.3 without rr) above which a gene has a missense excess too."""
LATE_RT = 25
"""Replication timing below which a gene counts as late (replication_timing.py's latest bin)."""
COMPARISONS = {
    "v2_v4": {
        "runs": ["v2", "v412"],
        "flags": "v4.1.2",
        "rows": [("v2", 5), ("v2", 8), ("v2@v412", 8), ("v412", 8)],
    },
    "v413_rr": {
        "runs": ["v2", "norr", "ridge"],
        "flags": "v4.1.3",
        "rows": [("v2", 5), ("v2@norr", 8), ("norr", 8), ("ridge", 8)],
    },
}
"""Runs (oldest first), whose gene flags to use, and panel a's rows (run, cutoff)."""
NUM = {}


def read_release(path: Path, run: str) -> pd.DataFrame:
    """Read a slim release export's Ensembl MANE Select synonymous counts and flags."""
    df = pd.read_csv(
        path,
        sep="\t",
        compression="gzip",
        low_memory=False,
        na_values=["NA"],
        keep_default_na=False,
    )
    df = df[df.mane_select & df.transcript.str.startswith("ENST")]
    df = df[
        [
            "gene",
            "gene_id",
            "transcript",
            "chromosome",
            "start_position",
            "end_position",
            "gene_flags",
            "gene_quality_metrics.exome_prop_bp_AN90",
            "gene_quality_metrics.exome_prop_segdup",
            "syn.obs",
            "syn.exp",
            "mis.obs",
            "mis.exp",
        ]
    ].rename(
        columns={
            "gene_quality_metrics.exome_prop_bp_AN90": "an90",
            "gene_quality_metrics.exome_prop_segdup": "segdup",
            "syn.obs": f"obs_{run}",
            "syn.exp": f"exp_{run}",
            "mis.obs": f"mis_obs_{run}",
            "mis.exp": f"mis_exp_{run}",
        }
    )
    df["gene_flags"] = df.gene_flags.fillna("")
    return df


def prepare(v2_path: str, release_dir: str) -> None:
    """Write the matched tables of both figures to ``data/``."""
    DATA.mkdir(exist_ok=True)
    rel = Path(release_dir)
    v2 = pd.read_csv(v2_path, sep="\t", low_memory=False)
    # The v2.1.1 file's GRCh37 gene coordinates are kept for replication_timing.py.
    v2 = v2[
        [
            "gene_id",
            "obs_syn",
            "exp_syn",
            "chromosome",
            "start_position",
            "end_position",
        ]
    ].rename(
        columns={
            "obs_syn": "obs_v2",
            "exp_syn": "exp_v2",
            "chromosome": "chrom37",
            "start_position": "start37",
            "end_position": "end37",
        }
    )
    m = read_release(rel / "v4.1.2.tsv.bgz", "v412").merge(v2, on="gene_id")
    m.to_csv(DATA / "v2_v4.tsv.gz", sep="\t", index=False)
    print(f"v2_v4: {len(m):,} genes")

    key = ["gene", "gene_id", "transcript"]
    ridge = read_release(rel / "rr_ridge.tsv.bgz", "ridge")
    norr = read_release(rel / "baseline.tsv.bgz", "norr")[
        key + ["obs_norr", "exp_norr", "mis_obs_norr", "mis_exp_norr"]
    ]
    m = ridge.merge(norr, on=key).merge(v2, on="gene_id")
    m.to_csv(DATA / "v413_rr.tsv.gz", sep="\t", index=False)
    print(f"v413_rr: {len(m):,} transcripts")


def load(comp: str) -> pd.DataFrame:
    """Read a matched table and add z, o/e and flag group for every run."""
    runs = COMPARISONS[comp]["runs"]
    m = pd.read_csv(
        DATA / f"{comp}.tsv.gz", sep="\t", keep_default_na=False, na_values=["NA", ""]
    )
    m["gene_flags"] = m.gene_flags.fillna("")
    m = m[np.logical_and.reduce([m[f"exp_{r}"] > 0 for r in runs])].copy()
    for r in runs:
        m[f"z_{r}"] = (m[f"obs_{r}"] - m[f"exp_{r}"]) / np.sqrt(m[f"exp_{r}"])
        m[f"oe_{r}"] = m[f"obs_{r}"] / m[f"exp_{r}"]
    for r in runs[1:]:
        # v2.1.1's o/e deviation at this run's expected count.
        m[f"z_v2@{r}"] = (m.oe_v2 - 1) * np.sqrt(m[f"exp_{r}"])
    m["cat"] = np.select(
        [
            m.gene_flags.str.contains("low_exome_mapping_quality"),
            m.gene_flags.str.contains("low_exome_coverage"),
            m.gene.fillna("").str.contains(HISTONE),
            m.segdup >= SEGDUP,
            m.an90 < PARTIAL_AN90,
        ],
        [CATS[0][0], CATS[2][0], CATS[4][0], SEGDUP_CAT, PARTIAL],
        CATS[5][0],
    )
    return m


def row_label(run: str, cut: int) -> str:
    """Panel a's label for one row."""
    if "@" in run:
        to = RUNS[run.split("@")[1]][0]
        return f"v2.1.1 o/e scaled to\n{to} counts (|z| > {cut})"
    name, own = RUNS[run]
    return f"{name}\n(|z| > {cut})" if cut == own else f"{name} at |z| > {cut}"


def bars(ax: plt.Axes, m: pd.DataFrame, comp: str) -> None:
    """Panel a: outliers per run and cutoff, deficits left and excesses right."""
    rows = COMPARISONS[comp]["rows"]
    y = np.arange(len(rows))[::-1]
    NUM[comp]["outliers"] = {}
    ends = []
    for yi, (run, cut) in zip(y, rows, strict=True):
        z = m[f"z_{run}"]
        hatch = "///" if "@" in run else None
        counts = {}
        for side, sign in (("deficit", -1), ("excess", 1)):
            sel = (z * sign) > cut
            left = 0.0
            for cat, col in CATS:
                n = int((sel & (m.cat == cat)).sum())
                counts[f"{side} {cat}"] = n
                if not n:
                    continue
                face = col or INK
                ax.barh(
                    yi,
                    sign * n,
                    left=sign * left,
                    height=0.56,
                    color=face,
                    edgecolor="white",
                    linewidth=1.5,
                    hatch=((hatch or "") + ("..." if cat in SUBS else "")) or None,
                )
                if n >= 18:
                    light = col in (YELLOW, AQUA_C)
                    ax.text(
                        sign * (left + n / 2),
                        yi,
                        f"{n}",
                        ha="center",
                        va="center",
                        fontsize=12,
                        color=INK if light else "white",
                        fontweight="bold",
                        bbox=dict(facecolor=face, edgecolor="none", pad=1.2),
                    )
                left += n
            ends.append(sign * left)
            ax.text(
                sign * (left + 6),
                yi,
                f"{left:.0f}",
                ha="right" if sign < 0 else "left",
                va="center",
                fontsize=13,
                color=INK,
            )
        NUM[comp]["outliers"][row_label(run, cut).replace("\n", " ")] = counts
    ax.axvline(0, color=SECONDARY, lw=1)
    ax.set_yticks(y)
    ax.set_yticklabels([row_label(r, c) for r, c in rows], fontsize=13)
    ax.set_ylim(-0.6, len(rows) - 0.2)
    lo, hi = min(ends) - 40, max(ends) + 45
    ax.set_xlim(lo, hi)
    ticks = np.arange(np.ceil(lo / 50) * 50, hi, 50)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{abs(t):.0f}" for t in ticks])
    ax.set_xlabel(f"genes (of {len(m):,} in every run)")
    ax.text(
        -4,
        len(rows) - 0.35,
        "← obs ≪ exp (deficit)",
        ha="right",
        va="center",
        fontsize=13,
        color=SECONDARY,
    )
    ax.text(
        4,
        len(rows) - 0.35,
        "obs ≫ exp (excess) →",
        ha="left",
        va="center",
        fontsize=13,
        color=SECONDARY,
    )
    flags = COMPARISONS[comp]["flags"]
    handles = [
        Patch(
            facecolor=col or INK,
            edgecolor="white",
            hatch="..." if cat in SUBS else None,
            label=f"{cat} ({flags})" if col and "flag" in cat else cat,
        )
        for cat, col in CATS
    ]
    handles.append(
        Patch(
            facecolor="white",
            edgecolor=INK,
            hatch="///",
            label="v2.1.1 o/e at v4 counts",
        )
    )
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=3,
        fontsize=12,
        handlelength=1.6,
        columnspacing=1.6,
    )
    panel(ax, "a", "Synonymous outliers, by gene flag")
    finish(ax, grid=None)


def scatter(
    ax: plt.Axes, m: pd.DataFrame, comp: str, rx: str, ry: str, kind: str, lim: tuple
) -> None:
    """
    One point per gene, run ``rx`` against run ``ry``.

    Genes that are outliers in either run (at each run's own cutoff) are coloured by gene
    flag, unflagged ones in ink; the rest are light grey.
    """
    x, y = f"{kind}_{rx}", f"{kind}_{ry}"
    out = (m[f"z_{rx}"].abs() > RUNS[rx][1]) | (m[f"z_{ry}"].abs() > RUNS[ry][1])
    ax.scatter(
        m.loc[~out, x].clip(*lim),
        m.loc[~out, y].clip(*lim),
        s=3,
        color=NONE_POINT,
        alpha=0.5,
        lw=0,
        rasterized=True,
        zorder=2,
    )
    for cat, col in CATS[::-1]:
        sel = out & (m.cat == cat)
        ax.scatter(
            m.loc[sel, x].clip(*lim),
            m.loc[sel, y].clip(*lim),
            s=16 if cat in SUBS else 12,
            facecolors="white" if cat in SUBS else (col or INK),
            edgecolors=col if cat in SUBS else "none",
            alpha=0.9,
            lw=1.2 if cat in SUBS else 0,
            rasterized=True,
            zorder=3,
        )
    NUM[comp][f"outliers in either {rx} or {ry}"] = (
        m.loc[out, "cat"].value_counts().to_dict()
    )
    ax.plot(lim, lim, color=AXIS, lw=1, zorder=1)
    if kind == "z":
        for c in (-RUNS[rx][1], RUNS[rx][1]):
            ax.axvline(c, color=SECONDARY, lw=1, ls="--", zorder=1)
        for c in (-RUNS[ry][1], RUNS[ry][1]):
            ax.axhline(c, color=SECONDARY, lw=1, ls="--", zorder=1)
        k = float(np.sqrt(np.median(m[f"exp_{ry}"] / m[f"exp_{rx}"])))
        NUM[comp][f"median_sqrt_exp_ratio {ry}/{rx}"] = round(k, 3)
    r = round(float(m[x].corr(m[y], method="spearman")), 3)
    NUM[comp][f"spearman_{kind} {rx} vs {ry}"] = r
    ax.text(
        0.04,
        0.97,
        f"ρ = {r:.2f}\n{out.sum():,} outliers",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=12,
        color=SECONDARY,
        zorder=5,
        bbox=dict(facecolor="white", edgecolor="none", pad=2),
    )
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_aspect("equal")
    label = "z" if kind == "z" else "o/e"
    ax.set_xlabel(f"{RUNS[rx][0]} {label}", fontsize=14)
    ax.set_ylabel(f"{RUNS[ry][0]} {label}", fontsize=14)
    finish(ax, grid=None)


def figure(comp: str) -> None:
    """Draw one figure: the outlier bars and the paired z and o/e scatters."""
    runs = COMPARISONS[comp]["runs"]
    pairs = [(a, b) for i, a in enumerate(runs) for b in runs[i + 1 :]]
    m = load(comp)
    NUM[comp] = {"n": len(m), "flag_groups": m.cat.value_counts().to_dict()}
    COMPARISONS[comp]["n"] = len(m)
    single = len(pairs) == 1
    if single:
        fig = plt.figure(figsize=(13, 13.5))
        gs = fig.add_gridspec(2, 2, height_ratios=[0.85, 1], hspace=0.62, wspace=0.32)
        cells = {("z", 0): gs[1, 0], ("oe", 0): gs[1, 1]}
        top = gs[0, :]
    else:
        fig = plt.figure(figsize=(13, 16))
        outer = fig.add_gridspec(2, 1, height_ratios=[1, 2.05], hspace=0.42)
        gs = outer[1].subgridspec(2, len(pairs), hspace=0.32, wspace=0.38)
        cells = {
            (k, j): gs[i, j]
            for i, k in enumerate(("z", "oe"))
            for j in range(len(pairs))
        }
        top = outer[0]
    bars(fig.add_subplot(top), m, comp)
    for (kind, j), cell in cells.items():
        ax = fig.add_subplot(cell)
        lim = (-25, 30) if kind == "z" else (0, 2.5)
        scatter(ax, m, comp, *pairs[j], kind, lim)
        if j == 0:
            letter = "b" if kind == "z" else "c"
            panel(ax, letter, "Synonymous z" if kind == "z" else "Synonymous o/e")
    names = [
        "low_exome_mapping_quality flag",
        f"no flag, exome segdup ≥ {SEGDUP}",
        "low_exome_coverage flag",
        f"no flag, exome AN90 < {PARTIAL_AN90}",
        "histone gene",
        "no other flag",
    ]
    handles = [
        plt.Line2D(
            [],
            [],
            marker="o",
            ls="none",
            ms=7,
            color=col or INK,
            markerfacecolor="white" if cat in SUBS else (col or INK),
            markeredgewidth=1.5 if cat in SUBS else 1.0,
            label=f"outlier in either run, {name}",
        )
        for (cat, col), name in zip(CATS, names, strict=True)
    ]
    handles.append(
        plt.Line2D(
            [],
            [],
            marker="o",
            ls="none",
            ms=5,
            color=NONE_POINT,
            label="outlier in neither run",
        )
    )
    handles += [
        plt.Line2D(
            [],
            [],
            color=SECONDARY,
            lw=1,
            ls="--",
            label="outlier cutoff (|z| = 5 in v2.1.1, 8 in v4)",
        ),
        plt.Line2D([], [], color=AXIS, lw=1, label="y = x"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.045 if single else 0.055),
        ncol=2,
        fontsize=12,
        handletextpad=0.4,
        columnspacing=2.5,
    )
    save(fig, FIG / f"{comp}.png")


def traits(m: pd.DataFrame) -> pd.DataFrame:
    """
    Add what might explain an unflagged outlier: panels b-e of the overlap figure.

    - ``near``: within ``NEAR_END`` of a chromosome end, or in distal 16q or 8p (the two
      regions of ``chromosome_ends.py``, chr16 beyond 80 Mb and chr8 before 20 Mb);
      ``region`` marks those two regions;
    - ``mis``: missense o/e above ``MIS_HIGH`` without rr;
    - ``late``: gene-body replication timing below ``LATE_RT``
      (``replication_timing.py``) or a span over 1 Mb;
    - ``other``: none of these.
    """
    rt = pd.read_csv(DATA / "rt_by_gene.tsv.gz", sep="\t")
    rt["rt"] = rt[["rt_gm12878", "rt_bg02es", "rt_imr90"]].mean(axis=1)
    m = m.merge(
        rt[["gene_id", "transcript", "rt"]],
        on=["gene_id", "transcript"],
        how="left",
        validate="one_to_one",
    )
    # Genes off chr1-22 and chrX have no length, so they are never near an end; genes
    # without a timing value are never late.
    lens = m.chromosome.map(CHROM_LEN)
    m["region"] = ((m.chromosome == "chr16") & (m.start_position > 80e6)) | (
        (m.chromosome == "chr8") & (m.start_position < 20e6)
    )
    m["near"] = (
        np.minimum(m.start_position, lens - m.end_position) < NEAR_END
    ) | m.region
    m["mis"] = m.mis_obs_norr / m.mis_exp_norr > MIS_HIGH
    m["late"] = (m.rt < LATE_RT) | (m.end37 - m.start37 > 1e6)
    m["other"] = ~(m.near | m.mis | m.late)
    return m


def trait_column(
    ax: plt.Axes,
    m: pd.DataFrame,
    combos: list,
    y: np.ndarray,
    key: str,
    base: pd.DataFrame,
) -> dict:
    """
    One of panels b-e: the share of each row's unflagged outliers with trait ``key``.

    Bars with 95% Wilson intervals and ``k/n``; up to three gene names under the bar;
    a dashed line for ``base``, the unflagged genes that are outliers in no run. In b,
    the part in distal 16q or 8p is ink.
    """
    nums = {}
    for yi, c in zip(y, combos, strict=True):
        g = m[(m.combo == c) & (m.cat == CATS[5][0])]
        n, k = len(g), int(g[key].sum())
        if not n:
            continue
        ax.barh(yi, 100 * k / n, height=0.5, color=MUTED, lw=0)
        if key == "near" and g.region.any():
            ax.barh(yi, 100 * g.region.mean(), height=0.5, color=INK, lw=0)
        lo, hi = wilson(k, n)
        ax.plot([lo, hi], [yi, yi], color=INK, lw=1.5, solid_capstyle="butt")
        for x in (lo, hi):
            ax.plot([x, x], [yi - 0.1, yi + 0.1], color=INK, lw=1.5)
        ax.text(hi + 5, yi, f"{k}/{n}", ha="left", va="center", fontsize=12, color=INK)
        names = g.loc[g[key], "gene"].tolist()
        if 0 < k <= 3:
            ax.text(
                0,
                yi - 0.32,
                ", ".join(names),
                ha="left",
                va="top",
                fontsize=11,
                style="italic",
                color=SECONDARY,
            )
        nums["+".join(c)] = {"n": n, key: k, "genes": names if k <= 3 else None}
        if key == "near":
            nums["+".join(c)]["in 16q or 8p"] = int(g.region.sum())
    share = 100 * base[key].mean()
    ax.vlines(share, y.min() - 0.4, y.max() + 0.55, color=SECONDARY, lw=1, ls="--")
    ax.text(
        share + 2,
        y.max() + 0.55,
        f"{share:.0f}%",
        ha="left",
        va="center",
        fontsize=12,
        color=SECONDARY,
    )
    nums["unflagged genes that are outliers in no run"] = round(share, 1)
    ax.set_xlim(0, 135)
    ax.set_xticks([0, 50, 100])
    ax.set_ylim(-0.6, len(combos) + 0.6)
    ax.set_yticks([])
    finish(ax, grid=None)
    ax.spines["left"].set_visible(False)
    return nums


def header(ax: plt.Axes, letter: str, lines: list) -> None:
    """
    Panel letter and short lines above one of panels b-e.

    Each line is ``(text, square)``: ``square`` is the colour of a key square drawn before
    the text, or None.
    """
    ax.annotate(
        letter,
        (0, 1),
        xycoords="axes fraction",
        xytext=(0, 96),
        textcoords="offset points",
        ha="left",
        va="bottom",
        fontsize=16,
        fontweight="bold",
    )
    for i, (text, square) in enumerate(lines):
        kw = dict(
            xycoords="axes fraction",
            textcoords="offset points",
            ha="left",
            va="top",
            fontsize=12,
        )
        yoff = 90 - 17 * i
        if square:
            ax.annotate("■", (0, 1), xytext=(0, yoff), color=square, **kw)
        ax.annotate(
            text, (0, 1), xytext=(14 if square else 0, yoff), color=SECONDARY, **kw
        )


def overlap(comp: str) -> None:
    """
    Show which v4.1.3 outliers each run calls, and why, as an UpSet-style chart.

    - **a:** each row is one combination of runs (a filled dot for each run that calls
      the gene an outlier at its own cutoff), leaving out the genes that are outliers in
      v2.1.1 only. The bars split the row's genes by gene flag, deficits to the left and
      excesses to the right; genes that are a deficit in one run and an excess in
      another are hatched, at the right end.
    - **b-e:** for each row's genes without a flag ("none of these", ink in a), the share
      near a chromosome end, with a missense excess too, late-replicating or long, and
      with none of those (``traits``).
    """
    runs = COMPARISONS[comp]["runs"]
    m = traits(load(comp))
    out = pd.DataFrame({r: m[f"z_{r}"].abs() > RUNS[r][1] for r in runs})
    sign = pd.DataFrame({r: np.sign(m[f"z_{r}"]).where(out[r]) for r in runs})
    m["combo"] = out.apply(lambda row: tuple(r for r in runs if row[r]), axis=1)
    lo, hi = sign.min(axis=1), sign.max(axis=1)
    m["side"] = np.where(hi < 0, "deficit", np.where(lo > 0, "excess", "opposite"))
    none = CATS[5][0]
    base = m[(m.combo == ()) & (m.cat == none)]
    hidden = m[m.combo == (runs[0],)]
    m = m[(m.combo != ()) & (m.combo != (runs[0],))].copy()
    combos = m.combo.value_counts().index.tolist()
    num = NUM[f"{comp}_overlap"] = {
        "+".join(c): {
            f"{side} {cat}": int(n)
            for (side, cat), n in m[m.combo == c]
            .groupby(["side", "cat"])
            .size()
            .items()
        }
        for c in combos
    }
    num[f"not shown: {runs[0]} only"] = {
        f"{side} {cat}": int(n)
        for (side, cat), n in hidden.groupby(["side", "cat"]).size().items()
    }
    num[f"not shown: {runs[0]} only"]["share of none of these near an end"] = round(
        float(hidden[hidden.cat == none].near.mean()), 3
    )

    fig = plt.figure(figsize=(13, 10))
    fig.subplots_adjust(left=0.01, right=0.97, top=0.8, bottom=0.25)
    gs = fig.add_gridspec(
        1, 6, width_ratios=[2.1, 3.3, 1.55, 1.55, 1.55, 1.55], wspace=0.14
    )
    axm, axb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    # One row per combination, and a last row for the hidden one, with no bars.
    y = np.arange(len(combos))[::-1] + 1
    totals = {r: int(out[r].sum()) for r in runs}
    for yi, c in zip(list(y) + [0], combos + [(runs[0],)], strict=True):
        xs = [j for j, r in enumerate(runs) if r in c]
        axm.plot([min(xs), max(xs)], [yi, yi], color=INK, lw=2, zorder=1)
        for j, r in enumerate(runs):
            axm.plot(j, yi, "o", ms=13, color=INK if r in c else GRID, zorder=2)
    axm.set_xticks(range(len(runs)))
    axm.set_xticklabels(
        [f"{RUNS[r][0].replace(' ', chr(10), 1)}\n({totals[r]})" for r in runs],
        fontsize=13,
    )
    axm.xaxis.tick_top()
    axm.set_xlim(-0.6, len(runs) - 0.4)
    axm.set_ylim(-0.6, len(combos) + 0.6)
    axm.set_yticks([])
    for sp in axm.spines.values():
        sp.set_visible(False)
    axm.tick_params(length=0)
    axm.text(
        0.5,
        -0.03,
        "outlier in\n(n outliers)",
        transform=axm.transAxes,
        ha="center",
        va="top",
        fontsize=12,
        color=SECONDARY,
    )

    ends = []
    for yi, c in zip(y, combos, strict=True):
        g = m[m.combo == c]
        for side, sign_ in (("deficit", -1), ("excess", 1)):
            left = 0.0
            parts = (
                [("deficit", "")]
                if side == "deficit"
                else [("excess", ""), ("opposite", "xx")]
            )
            for s, hatch in parts:
                for cat, col in CATS:
                    n = int(((g.side == s) & (g.cat == cat)).sum())
                    if not n:
                        continue
                    face = col or INK
                    axb.barh(
                        yi,
                        sign_ * n,
                        left=sign_ * left,
                        height=0.58,
                        color=face,
                        edgecolor="white",
                        linewidth=1.5,
                        hatch=((hatch or "") + ("..." if cat in SUBS else "")) or None,
                    )
                    if n >= 13:
                        light = col in (YELLOW, AQUA_C)
                        axb.text(
                            sign_ * (left + n / 2),
                            yi,
                            f"{n}",
                            ha="center",
                            va="center",
                            fontsize=12,
                            fontweight="bold",
                            color=INK if light else "white",
                            bbox=dict(facecolor=face, edgecolor="none", pad=1.2),
                        )
                    left += n
            ends.append(sign_ * left)
            if left:
                axb.text(
                    sign_ * (left + 2),
                    yi,
                    f"{left:.0f}",
                    ha="right" if sign_ < 0 else "left",
                    va="center",
                    fontsize=13,
                    color=INK,
                )
    axb.vlines(0, 0.6, len(combos) + 0.6, color=SECONDARY, lw=1)
    axb.set_ylim(-0.6, len(combos) + 0.6)
    axb.set_yticks([])
    lo_, hi_ = min(ends) - 14, max(ends) + 14
    n_none = int(hidden.cat.eq(none).sum())
    axb.text(
        lo_,
        0,
        f"not shown: {len(hidden)} genes, {(hidden.side == 'excess').sum()} excesses "
        f"and {(hidden.side == 'deficit').sum()} deficits;\n{n_none} of them without "
        f"a flag ({hidden[hidden.cat == none].near.mean():.0%} near a chromosome end)",
        ha="left",
        va="center",
        fontsize=12,
        color=SECONDARY,
        clip_on=False,
    )
    axb.set_xlim(lo_, hi_)
    ticks = np.arange(np.ceil(lo_ / 25) * 25, hi_, 25)
    axb.set_xticks(ticks)
    axb.set_xticklabels([f"{abs(t):.0f}" for t in ticks])
    axb.set_xlabel(f"genes ({len(m):,} shown)")
    axb.text(
        -2,
        len(combos) + 0.55,
        "← deficit",
        ha="right",
        va="center",
        fontsize=13,
        color=SECONDARY,
    )
    axb.text(
        2,
        len(combos) + 0.55,
        "excess →",
        ha="left",
        va="center",
        fontsize=13,
        color=SECONDARY,
    )
    finish(axb, grid=None)
    axb.spines["left"].set_visible(False)

    columns = [
        (
            "near",
            "b",
            [
                ("near an end:", None),
                ("16q24 or 8p23", INK),
                (f"other, < {NEAR_END / 1e6:.0f} Mb", MUTED),
            ],
        ),
        (
            "mis",
            "c",
            [("missense high too", None), (f"(o/e > {MIS_HIGH}, no rr)", None)],
        ),
        (
            "late",
            "d",
            [
                ("late-replicating", None),
                (f"(timing < {LATE_RT})", None),
                ("or > 1 Mb long", None),
            ],
        ),
        ("other", "e", [("none of b-d", None)]),
    ]
    NUM[f"{comp}_unflagged"] = {
        "n unflagged genes that are outliers in no run": len(base)
    }
    for j, (key, letter, lines) in enumerate(columns):
        ax = fig.add_subplot(gs[0, 2 + j])
        # See-through, so that the note on panel a's last row can run under it.
        ax.patch.set_visible(False)
        NUM[f"{comp}_unflagged"][key] = trait_column(ax, m, combos, y, key, base)
        header(ax, letter, lines)
    fig.text(
        0.99,
        0.205,
        "b-e: % of the row's genes without a flag (ink in a), with 95% CI;\n"
        f"dashed: the {len(base):,} genes without a flag that are outliers in no run",
        ha="right",
        va="top",
        fontsize=12,
        color=SECONDARY,
    )
    axm.annotate(
        "a  Outliers in each run, by gene flag",
        (0, 1),
        xycoords="axes fraction",
        xytext=(0, 96),
        textcoords="offset points",
        ha="left",
        va="bottom",
        fontsize=16,
        fontweight="bold",
    )
    handles = [
        Patch(
            facecolor=col or INK,
            edgecolor="white",
            hatch="..." if cat in SUBS else None,
            label=cat,
        )
        for cat, col in CATS
    ]
    handles.append(
        Patch(
            facecolor="white",
            edgecolor=INK,
            hatch="xx",
            label="deficit in one run, excess in another",
        )
    )
    fig.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.145),
        ncol=2,
        fontsize=12,
        handlelength=1.6,
        columnspacing=1.6,
    )
    save(fig, FIG / f"{comp}_overlap.png")


def main() -> None:
    """Rebuild the matched tables if asked, then draw both figures."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--prepare", action="store_true", help="Rebuild the tables in data/."
    )
    p.add_argument("--v2-path", help="gnomad.v2.1.1.lof_metrics.by_gene.txt.gz")
    p.add_argument(
        "--release-dir",
        default="../v413_comparison/data",
        help="Folder with the slim release exports.",
    )
    args = p.parse_args()
    if args.prepare:
        prepare(args.v2_path, args.release_dir)
    apply()
    FIG.mkdir(exist_ok=True)
    for comp in COMPARISONS:
        figure(comp)
    overlap("v413_rr")
    with open(FIG / "numbers.json", "w") as f:
        json.dump(NUM, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    main()
