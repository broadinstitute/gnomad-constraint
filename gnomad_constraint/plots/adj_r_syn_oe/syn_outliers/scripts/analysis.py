"""
Compare synonymous z-score outliers across gnomAD releases and the v4.1.3 rr.

Two figures, each with panel a drawn in the style of ``../followup/rr_outliers.png``:

- ``v2_v4``: gnomAD v2.1.1 against v4.1.2, redrawing the February 2026 analysis
  (``~/repos/gnomad_lof``, ``zscore_outlier_analysis_report.md``) from the public
  releases.
- ``v413_rr``: v2.1.1, v4.1.3 without rr, with the ridge rr, and with the ridge rr and a
  saturating plateau curve (``../v413_comparison/scripts/run_ridge_sat.py``).

Panels:

- **a:** synonymous outliers split into deficits and excesses, and by the newest run's
  gene flag (low mapping quality, low coverage, histone gene, none of these);
- **b:** each gene's synonymous z in one run against another, for every pair of runs;
- **c:** the same for synonymous o/e.

``v413_rr_overlap`` shows which v4.1.3 outliers each run calls (UpSet-style, leaving out
those in v2.1.1 only), splitting the ones without a flag by where they sit: a
maternal C>G region (8p, 16q24, 2p16-22), near another chromosome end, or
late-replicating (``data/rt_by_gene.tsv.gz``, from ``replication_timing.py``).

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
import textwrap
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
    SECONDARY,
    apply,
    finish,
    panel,
    save,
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
    "sat": ("v4.1.3 ridge + curve", 8),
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
CG_REGIONS = {
    "8p, before 20 Mb": ("chr8", 0, 20e6),
    "16q, beyond 80 Mb": ("chr16", 80e6, 1e9),
    "2p16-22 (32-64 Mb)": ("chr2", 32e6, 64e6),
}
"""
Regions with maternal C>G de novo hotspots (Jónsson et al. 2017, Nature 549:519) where
the outliers and their neighbours carry the C>G excess (``per_variant_analysis.py``):
chromosome and the span a gene's start must fall in.
"""
MIS_HIGH = 1.2
"""Missense o/e (v4.1.3 without rr) above which a gene has a missense excess too."""
LATE_RT = 25
"""Replication timing below which a gene counts as late (replication_timing.py's latest bin)."""
GREEN, RED = "#008300", "#e34948"
REGION_CAT = "no flag, C>G region: 8p, 16q24, 2p16-22"
END_CAT = f"no flag, < {NEAR_END / 1e6:.0f} Mb from another chromosome end"
LATE_CAT = "no flag, late-replicating or > 1 Mb long"
OVERLAP_CATS = CATS[:5] + [
    (REGION_CAT, GREEN),
    (END_CAT, GREEN),
    (LATE_CAT, RED),
    (CATS[5][0], None),
]
"""
The overlap figure's groups: ``CATS``, with "none of these" split by where the gene sits.

Green and red are the validated palette's next slots that pass every all-pairs check
next to yellow, aqua and violet (``validate_palette.js --pairs all``). Genes elsewhere
near a chromosome end get green with white dots, like the other unflagged groups that
share a colour. A gene in more than one group takes the first.
"""
DOTTED = SUBS | {END_CAT}
COMPARISONS = {
    "v2_v4": {
        "runs": ["v2", "v412"],
        "flags": "v4.1.2",
        "rows": [("v2", 5), ("v2", 8), ("v2@v412", 8), ("v412", 8)],
    },
    "v413_rr": {
        "runs": ["v2", "norr", "ridge", "sat"],
        "flags": "v4.1.3",
        "rows": [("v2", 5), ("v2@norr", 8), ("norr", 8), ("ridge", 8), ("sat", 8)],
        "pairs": [("v2", "norr"), ("v2", "ridge"), ("norr", "ridge"), ("norr", "sat")],
    },
}
"""
Runs (oldest first), whose gene flags to use, panel a's rows (run, cutoff), and the run
pairs that b and c compare (every pair if not given).
"""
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
    sat = read_release(rel / "rr_ridge_sat.tsv.bgz", "sat")[
        key + ["obs_sat", "exp_sat"]
    ]
    m = ridge.merge(norr, on=key).merge(sat, on=key).merge(v2, on="gene_id")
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
    pairs = COMPARISONS[comp].get(
        "pairs", [(a, b) for i, a in enumerate(runs) for b in runs[i + 1 :]]
    )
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
        gs = outer[1].subgridspec(2, len(pairs), hspace=0.32, wspace=0.62)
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
    Add where an outlier without a flag sits, for the overlap figure's colour groups.

    - ``region``: starting in one of ``CG_REGIONS``;
    - ``end``: elsewhere within ``NEAR_END`` of a chromosome end;
    - ``late``: gene-body replication timing below ``LATE_RT``
      (``replication_timing.py``) or a span over 1 Mb;
    - ``mis``: missense o/e above ``MIS_HIGH`` without rr (counted in ``numbers.json``,
      not drawn).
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
    m["region"] = np.logical_or.reduce(
        [
            (m.chromosome == chrom) & m.start_position.between(start, end)
            for chrom, start, end in CG_REGIONS.values()
        ]
    )
    m["end"] = (
        np.minimum(m.start_position, lens - m.end_position) < NEAR_END
    ) & ~m.region
    m["late"] = (m.rt < LATE_RT) | (m.end37 - m.start37 > 1e6)
    m["mis"] = m.mis_obs_norr / m.mis_exp_norr > MIS_HIGH
    none = CATS[5][0]
    m["group"] = np.select(
        [
            m.cat.ne(none),
            m.region,
            m.end,
            m.late,
        ],
        [m.cat, REGION_CAT, END_CAT, LATE_CAT],
        none,
    )
    return m


def bar_break(totals: list) -> tuple:
    """
    Where to break one side's longest bar in the overlap figure, or None.

    The longest bar is broken when it is more than twice the length it is drawn at: 1.5
    times the next longest bar, and at least 20 genes. It is drawn to scale up to 70% of
    that length and squeezed into the rest.
    """
    t = sorted(totals, reverse=True) + [0]
    end = max(1.5 * t[1], 20)
    return (0.7 * end, end) if t[0] > 2 * end else None


def drawn(t: float, total: float, brk: tuple) -> float:
    """Drawn position of ``t`` genes along a bar of ``total`` genes (``bar_break``)."""
    if brk is None or total <= brk[1]:
        return t
    at, end = brk
    return t if t <= at else at + (t - at) * (end - at) / (total - at)


def overlap(comp: str) -> None:
    """
    Show which v4.1.3 outliers each run calls, and why, as an UpSet-style chart.

    Each row is one combination of runs (a filled dot for each run that calls the gene an
    outlier at its own cutoff), leaving out the genes that are outliers in v2.1.1 only
    (noted under the plot). The bars split the row's genes by ``OVERLAP_CATS``, deficits
    to the left and excesses to the right by their direction in v4.1.3. A side's bar far
    longer than the others is broken (``bar_break``).
    """
    runs = COMPARISONS[comp]["runs"]
    m = traits(load(comp))
    out = pd.DataFrame({r: m[f"z_{r}"].abs() > RUNS[r][1] for r in runs})
    sign = pd.DataFrame({r: np.sign(m[f"z_{r}"]).where(out[r]) for r in runs})
    m["combo"] = out.apply(lambda row: tuple(r for r in runs if row[r]), axis=1)
    # A gene's side is its direction in the v4.1.3 runs that call it an outlier, or in
    # v2.1.1 for the genes only v2.1.1 calls. rr can push a gene into the other tail
    # (PLEC: an excess without rr, a deficit with ridge); such genes take their
    # direction without rr and are listed in numbers.json, as are the genes with the
    # other direction in v2.1.1.
    new = sign[runs[1:]]
    disagree = (new.min(axis=1) < 0) & (new.max(axis=1) > 0)
    direction = new.mean(axis=1).where(~disagree, new[runs[1]]).fillna(sign[runs[0]])
    differs = m.loc[disagree, "gene"].tolist()
    m["side"] = np.where(direction < 0, "deficit", "excess")
    flipped = m.loc[sign[runs[0]] * direction < 0, "gene"].tolist()
    none = CATS[5][0]
    base = m[(m.combo == ()) & (m.cat == none)]
    hidden = m[m.combo == (runs[0],)]
    m = m[(m.combo != ()) & (m.combo != (runs[0],))].copy()
    combos = m.combo.value_counts().index.tolist()

    def counts(d: pd.DataFrame) -> dict:
        return {
            f"{side} {group}": int(n)
            for (side, group), n in d.groupby(["side", "group"]).size().items()
        }

    num = NUM[f"{comp}_overlap"] = {
        "+".join(c): counts(m[m.combo == c]) for c in combos
    }
    num[f"not shown: {runs[0]} only"] = counts(hidden)
    num[f"other direction in {runs[0]}"] = flipped
    num["direction differs between the v4.1.3 runs"] = differs
    unflagged = m[m.cat == none]
    num["without a flag"] = {
        "+".join(c): {
            k: int(unflagged.loc[unflagged.combo == c, k].sum())
            for k in ("region", "end", "late", "mis")
        }
        | {"n": int((unflagged.combo == c).sum())}
        for c in combos
    }
    num["without a flag"]["outliers in no run (% of 16,468)"] = {
        k: round(100 * float(base[k].mean()), 1)
        for k in ("region", "end", "late", "mis")
    } | {"n": len(base)}

    height = 4.6 + 0.45 * len(combos)
    fig = plt.figure(figsize=(13, height))
    # Fixed room in inches for the title, legend and run headers above, and the axis
    # labels below, whatever the number of rows.
    fig.subplots_adjust(
        left=0.01, right=0.96, top=1 - 2.6 / height, bottom=0.9 / height
    )
    gs = fig.add_gridspec(1, 2, width_ratios=[0.85 * len(runs), 10.8], wspace=0.03)
    axm, axb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    y = np.arange(len(combos))[::-1]
    totals = {r: int(out[r].sum()) for r in runs}
    for yi, c in zip(y, combos, strict=True):
        xs = [j for j, r in enumerate(runs) if r in c]
        axm.plot([min(xs), max(xs)], [yi, yi], color=INK, lw=2, zorder=1)
        for j, r in enumerate(runs):
            axm.plot(j, yi, "o", ms=13, color=INK if r in c else GRID, zorder=2)
    axm.set_xticks(range(len(runs)))
    axm.set_xticklabels(
        [
            RUNS[r][0].replace(" ", "\n", 1).replace(" + ", "\n+ ") + f"\n({totals[r]})"
            for r in runs
        ],
        fontsize=13,
    )
    axm.xaxis.tick_top()
    axm.set_xlim(-0.6, len(runs) - 0.4)
    axm.set_ylim(-0.6, len(combos) - 0.4)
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

    totals = {
        side: [int(((m.combo == c) & (m.side == side)).sum()) for c in combos]
        for side in ("deficit", "excess")
    }
    breaks = {side: bar_break(t) for side, t in totals.items()}
    ends = []
    for i, (yi, c) in enumerate(zip(y, combos, strict=True)):
        g = m[m.combo == c]
        for side, sign_ in (("deficit", -1), ("excess", 1)):
            total, brk = totals[side][i], breaks[side]
            left = 0.0
            for cat, col in OVERLAP_CATS:
                n = int(((g.side == side) & (g.group == cat)).sum())
                if not n:
                    continue
                face = col or INK
                x0, x1 = drawn(left, total, brk), drawn(left + n, total, brk)
                axb.barh(
                    yi,
                    sign_ * (x1 - x0),
                    left=sign_ * x0,
                    height=0.6,
                    color=face,
                    edgecolor="white",
                    linewidth=1.5,
                    hatch="..." if cat in DOTTED else None,
                )
                if n >= 4 and x1 - x0 >= 4:
                    light = col in (YELLOW, AQUA_C)
                    axb.text(
                        sign_ * (x0 + x1) / 2,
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
            end = drawn(total, total, brk)
            ends.append(sign_ * end)
            if brk and total > brk[1]:
                # A white slash across the bar where it stops being drawn to scale.
                x, w, k = sign_ * brk[0], 0.5, 1.0
                axb.fill(
                    [x - w - k, x + w - k, x + w + k, x - w + k],
                    [yi - 0.34, yi - 0.34, yi + 0.34, yi + 0.34],
                    color="white",
                    lw=0,
                    zorder=3,
                )
            if total:
                axb.text(
                    sign_ * (end + 1.5),
                    yi,
                    f"{total}",
                    ha="right" if sign_ < 0 else "left",
                    va="center",
                    fontsize=13,
                    color=INK,
                )
            # Name the genes still in ink past the total, wrapped to fit the margin.
            names = sorted(g.loc[(g.side == side) & (g.group == none), "gene"])
            if names:
                axb.annotate(
                    textwrap.fill(", ".join(names), 18),
                    (sign_ * end, yi),
                    xytext=(sign_ * 40, 0),
                    textcoords="offset points",
                    ha="right" if sign_ < 0 else "left",
                    va="center",
                    fontsize=12,
                    style="italic",
                    color=SECONDARY,
                    linespacing=1.1,
                )
    axb.axvline(0, color=SECONDARY, lw=1)
    axb.set_ylim(-0.6, len(combos) - 0.4)
    axb.set_yticks([])
    lo_, hi_ = min(ends) - 8, max(ends) + 20
    axb.set_xlim(lo_, hi_)
    # Ticks only where every bar is drawn to scale.
    scale = {side: brk[0] if brk else np.inf for side, brk in breaks.items()}
    ticks = [
        t
        for t in np.arange(np.ceil(lo_ / 10) * 10, hi_, 10)
        if -scale["deficit"] <= t <= min(scale["excess"], max(ends))
    ]
    axb.spines["bottom"].set_bounds(lo_, max(ends))
    axb.set_xticks(ticks)
    axb.set_xticklabels([f"{abs(t):.0f}" for t in ticks])
    axb.set_xlabel(f"genes ({len(m):,} shown)")
    for x, text, ha in ((-1.5, "← deficit", "right"), (1.5, "excess →", "left")):
        axb.text(
            x,
            len(combos) - 0.45,
            text,
            ha=ha,
            va="center",
            fontsize=13,
            color=SECONDARY,
        )
    finish(axb, grid=None)
    axb.spines["left"].set_visible(False)

    fig.text(
        0.01,
        0.995,
        "Which runs call each gene an outlier, and why",
        ha="left",
        va="top",
        fontsize=16,
        fontweight="bold",
    )
    handles = [
        Patch(
            facecolor=col or INK,
            edgecolor="white",
            hatch="..." if cat in DOTTED else None,
            label=f"{cat} (named)" if cat == none else cat,
        )
        for cat, col in OVERLAP_CATS
    ]
    fig.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.005, 1 - 0.45 / height),
        ncol=3,
        fontsize=12,
        handlelength=1.6,
        columnspacing=1.6,
    )
    fig.text(
        0.01,
        0.0,
        f"Not shown: genes that are outliers in {RUNS[runs[0]][0]} only.",
        ha="left",
        va="top",
        fontsize=12,
        color=SECONDARY,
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
