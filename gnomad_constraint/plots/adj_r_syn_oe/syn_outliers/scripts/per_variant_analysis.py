"""
Break the synonymous excess of outlier genes and regions down variant by variant.

Two gene sets, each exported by ``per_variant_breakdown.py`` on Dataproc:

- ``ink``: the genes that ``analysis.py``'s overlap figure leaves in ink ("none of
  these") and that are outliers with the ridge rr, plus IRF2BP2, which has the same
  profile as IRF2BPL, MAZ and ZFP36L2 but which ridge takes under the cutoff; and the
  controls, 300 random autosomal genes without a flag or an outlier call in any run.
- ``green``: the outliers in the figure's green groups, and every unflagged gene in the
  regions where Jónsson et al. 2017 (Nature 549:519) found maternal C>G de novo
  mutations enriched that overlap ours: 8p before 20 Mb, 16q beyond 80 Mb and 2p16-22
  (``analysis.CG_REGIONS``), with 300 random unflagged genes near other chromosome ends.

``--write-genes`` writes the set's gene list for ``per_variant_breakdown.py``; download
its output to the set's ``VARIANTS`` path. Without it, the script prints, for ``ink``,
each gene's synonymous o/e (with ridge) by mutation class, local GC share, coverage, and
low-complexity or segdup sequence, against the controls; for ``green``, each region's
synonymous o/e by substitution type, relative to the controls' o/e for that type.

``--figure`` draws ``figures/substitution_regions.png`` and writes
``figures/numbers_substitution.json``: synonymous o/e by substitution type for the
regions' genes that aren't outliers (a: without rr; e: with ridge) and the outlier groups
(b); how much ridge (c) and the Gnocchi way (d) raise the regions' expected counts; and
(f) the rr training DNMs in each region over what refit rr models predict
(``dnm_regions``; ``--training`` rebuilds ``data/rr_dnms_by_cg_region.tsv``). It
summarises the per-variant files into the small
``data/per_variant_by_substitution.tsv`` and draws from that when they're absent (they
hold per-variant expected counts and aren't committed).

Run from this folder.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "v413_comparison" / "scripts")
)
sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from analysis import (  # noqa: E402
    CATS,
    CG_REGIONS,
    END_CAT,
    GREEN,
    REGION_CAT,
    RUNS,
    load,
    traits,
)
from report_style import (  # noqa: E402
    AQUA,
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
from rr_replication_timing import held_out  # noqa: E402
from scipy.stats import chi2  # noqa: E402

DATA = Path("data")
GENES = {
    "ink": DATA / "per_variant_genes.tsv",
    "green": DATA / "per_variant_genes_green.tsv",
}
VARIANTS = {
    "ink": DATA / "per_variant_breakdown.tsv.bgz",
    "green": DATA / "per_variant_breakdown_green.tsv.bgz",
}
SUMMARY = DATA / "per_variant_by_substitution.tsv"
DNM_SUMMARY = DATA / "rr_dnms_by_cg_region.tsv"
MODELS = {"context average": None, "ridge 2000": 2000.0, "no penalty": 0.0}
"""rr models refit for the training DNMs (``dnm_regions``): name and ridge penalty."""
MODEL_STYLE = {
    "context average": (MUTED, "^", True),
    "ridge 2000": (INK, "s", True),
    "no penalty": (INK, "s", False),
}
FIG = Path("figures")
SUBS = ["C>G", "C>A", "A>T", "A>C", "C>T", "A>G", "CpG C>T"]
"""Substitutions with an A or C reference: transversions, then transitions."""
RR = {"ridge": "rr", "gnocchi": "rr_gnocchi"}
"""Each rr run and the export's column with its rr for the variant's window and context."""
JONSSON_INK = ["DNAH11", "MAZ", "ZFHX3"]
"""Unexplained ridge outliers in Jónsson et al.'s other C>G regions: 7p, 16p, 16q22."""
GROUPS = {
    "8p, before 20 Mb": ("regions", BLUE, "o", True, "8p, < 20 Mb"),
    "16q, beyond 80 Mb": ("regions", ORANGE, "s", True, "16q, > 80 Mb"),
    "2p16-22 (32-64 Mb)": ("regions", AQUA, "D", True, "2p16-22"),
    "other chromosome ends, < 10 Mb": (
        "regions",
        MUTED,
        "^",
        True,
        "other ends, < 10 Mb",
    ),
    "outliers in a C>G region": ("outliers", GREEN, "o", True, "C>G region"),
    "outliers near other ends": ("outliers", GREEN, "o", False, "other ends"),
    "unexplained, in 7p, 16p or 16q": (
        "outliers",
        INK,
        "s",
        True,
        "ink, 7p/16p/16q",
    ),
    "unexplained, elsewhere": ("outliers", INK, "s", False, "ink, elsewhere"),
}
"""
Figure groups: genes that aren't outliers in each region, or outlier groups; colour,
marker, filled, label. The outliers' colours follow the overlap figure: green for a C>G
region or a chromosome end, ink for the unexplained ones.
"""
EXTRA = ["IRF2BP2"]
"""Not a ridge outlier, but the same short GC-rich profile as IRF2BPL, MAZ and ZFP36L2."""
N_CONTROLS = 300


def region_of(m: pd.DataFrame) -> pd.Series:
    """Name of the ``CG_REGIONS`` entry each gene starts in, or an empty string."""
    out = pd.Series("", index=m.index)
    for name, (chrom, start, end) in CG_REGIONS.items():
        out[(m.chromosome == chrom) & m.start_position.between(start, end)] = name
    return out


def keep_controls(m: pd.DataFrame, eligible: pd.Series, old: pd.Series) -> pd.Series:
    """
    Pick ``N_CONTROLS`` control genes, keeping those already in the gene list.

    A fresh ``sample`` redraws every control when the eligible set changes even
    slightly, which moves the control-gene numbers by sampling noise alone. So the
    controls in the current list that are still eligible are kept, and only the rest
    are drawn.

    :param m: Gene table.
    :param eligible: Which rows of ``m`` can be controls.
    :param old: Which rows of ``m`` are controls in the current gene list.
    :return: Which rows of ``m`` are the controls.
    """
    kept = eligible & old
    n = N_CONTROLS - int(kept.sum())
    if n > 0:
        new = m[eligible & ~kept].sample(n, random_state=0).index
        kept = kept | m.index.isin(new)
    return kept


def write_genes(gene_set: str) -> None:
    """Write the set's genes with their GRCh38 spans; ``target`` rows get missense too."""
    runs = ["v2", "norr", "ridge"]
    previous = (
        pd.read_csv(GENES[gene_set], sep="\t", keep_default_na=False)
        if GENES[gene_set].exists()
        else pd.DataFrame(columns=["transcript", "role", "region"])
    )
    m = traits(load("v413_rr"))
    out = pd.DataFrame({r: m[f"z_{r}"].abs() > RUNS[r][1] for r in runs})
    none = CATS[5][0]
    cols = ["gene", "transcript", "chromosome", "start_position", "end_position"]
    if gene_set == "ink":
        target = (out.ridge & (m.group == none)) | m.gene.isin(EXTRA)
        control = (
            ~out.any(axis=1)
            & (m.cat == none)
            & m.chromosome.isin([f"chr{i}" for i in range(1, 23)])
            & (m.exp_norr > 100)
        )
        old = m.transcript.isin(previous.loc[previous.role == "control", "transcript"])
        control = keep_controls(m, control, old)
        g = pd.concat(
            [
                m.loc[target, cols].assign(role="target"),
                m.loc[control, cols].assign(role="control"),
            ]
        )
    else:
        m["region"] = region_of(m)
        shown = out.norr | out.ridge
        target = shown & m.group.isin([REGION_CAT, END_CAT])
        regional = (m.cat == none) & (m.region != "")
        other_end = (
            (m.cat == none)
            & m.end
            & (m.region == "")
            & ~target
            & m.chromosome.isin([f"chr{i}" for i in range(1, 23)])
        )
        old = m.transcript.isin(
            previous.loc[previous.region == "other end, < 10 Mb", "transcript"]
        )
        other_end = keep_controls(m, other_end, old)
        g = pd.concat(
            [
                m.loc[target, cols + ["region"]].assign(role="target"),
                m.loc[regional & ~target, cols + ["region"]].assign(role="region"),
                m.loc[other_end, cols + ["region"]].assign(
                    role="region", region="other end, < 10 Mb"
                ),
            ]
        )
        g["outlier"] = g.transcript.isin(m.loc[shown, "transcript"])
    g[["start_position", "end_position"]] = g[
        ["start_position", "end_position"]
    ].astype(int)
    g.to_csv(GENES[gene_set], sep="\t", index=False)
    print(f"Wrote {GENES[gene_set]}: " + str(g.role.value_counts().to_dict()))
    if gene_set == "green":
        print(g.region.value_counts().to_dict())


def substitution(v: pd.DataFrame) -> pd.Series:
    """
    Label each variant's substitution with an A or C reference, with CpG C>T apart.

    These are the names the mu calibration report uses (A>C, A>G, A>T, C>A, C>G, C>T).
    """
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    flip = v.ref.isin(["G", "T"])
    ref = v.ref.where(~flip, v.ref.map(comp))
    alt = v.alt.where(~flip, v.alt.map(comp))
    sub = ref + ">" + alt
    return sub.where(~((sub == "C>T") & v.cpg), "CpG C>T")


def poisson_ci(o: float, e: float) -> tuple:
    """95% interval of ``o / e`` for a Poisson count ``o``."""
    lo = chi2.ppf(0.025, 2 * o) / 2 / e if o else 0.0
    return lo, chi2.ppf(0.975, 2 * (o + 1)) / 2 / e


def mut_class(v: pd.DataFrame) -> pd.Series:
    """Label CpG transitions by methylation, other transitions and transversions."""
    ti = (v.ref + v.alt).isin(["CT", "GA", "TC", "AG"])
    return np.select(
        [v.cpg & ti & (v.methylation_level >= 2), v.cpg & ti, ti],
        ["CpG ti, methylated", "CpG ti, low methylation", "non-CpG ti"],
        "transversion",
    )


def oe_by(v: pd.DataFrame, by: str, k: float) -> pd.DataFrame:
    """Observed, expected (with ridge) and relative o/e of ``v`` grouped by ``by``."""
    g = v.groupby(by, observed=True).agg(
        obs=("observed", "sum"), exp=("exp_ridge", "sum"), n=("observed", "size")
    )
    g["oe"] = (g.obs / g.exp / k).round(2)
    g["exp"] = g.exp.round(1)
    return g


def analyse() -> None:
    """Print the ``ink`` set's breakdowns."""
    v = pd.read_csv(VARIANTS["ink"], sep="\t", compression="gzip")
    roles = pd.read_csv(GENES["ink"], sep="\t")[["transcript", "role"]]
    v = v.merge(roles, on="transcript", how="left", validate="many_to_one")
    v["exp_ridge"] = v.expected * v.rr
    v["class"] = mut_class(v)
    v["gc_bin"] = pd.cut(v.gc, [0, 0.4, 0.5, 0.6, 0.7, 1.01], right=False)
    v["cov_bin"] = pd.cut(v.coverage, [0, 50, 80, 90, 95, 101], right=False)
    syn = v[v.annotation == "synonymous_variant"]
    ctrl = syn[syn.role == "control"]
    k = ctrl.observed.sum() / ctrl.exp_ridge.sum()
    print(
        f"Controls: {ctrl.transcript.nunique()} genes, syn o/e {k:.3f} (rescaled to 1)"
    )
    for by in ("class", "gc_bin", "cov_bin", "lcr", "segdup"):
        print(f"\n=== controls by {by}")
        print(oe_by(ctrl, by, k).to_string())
    for gene, d in syn[syn.role == "target"].groupby("gene"):
        print(
            f"\n######## {gene}: syn o/e {d.observed.sum() / d.exp_ridge.sum() / k:.2f}"
        )
        for by in ("class", "gc_bin", "cov_bin", "lcr", "segdup"):
            print(oe_by(d, by, k).to_string())
        mis = v[(v.gene == gene) & (v.annotation == "missense_variant")]
        print("missense by class:")
        print(oe_by(mis, "class", k).to_string())


def analyse_green() -> None:
    """Print each region's synonymous o/e by substitution, relative to the controls."""
    ink = pd.read_csv(VARIANTS["ink"], sep="\t", compression="gzip")
    roles = pd.read_csv(GENES["ink"], sep="\t")[["transcript", "role"]]
    ctrl = ink.merge(roles, on="transcript", validate="many_to_one")
    ctrl = ctrl[(ctrl.role == "control") & (ctrl.annotation == "synonymous_variant")]
    v = pd.read_csv(VARIANTS["green"], sep="\t", compression="gzip")
    genes = pd.read_csv(GENES["green"], sep="\t", keep_default_na=False)
    v = v.merge(
        genes[["transcript", "role", "region", "outlier"]],
        on="transcript",
        validate="many_to_one",
    )
    v = v[v.annotation == "synonymous_variant"]
    for d in (ctrl, v):
        d["sub"] = substitution(d)
        d["exp_ridge"] = d.expected * d.rr
    for exp in ("expected", "exp_ridge"):
        base = ctrl.groupby("sub").apply(lambda x: x.observed.sum() / x[exp].sum())
        v["e"] = v[exp] * v["sub"].map(base)
        print(f"\n===== {exp}: o/e by substitution, relative to the controls")
        groups = [
            (f"{r} ({'outliers' if o else 'other genes'})", d)
            for (r, o), d in v[v.region != ""].groupby(["region", "outlier"])
        ] + [("outliers near other ends", v[(v.region == "") & v.outlier])]
        for name, d in groups:
            row = {}
            for s, x in d.groupby("sub"):
                lo, hi = poisson_ci(x.observed.sum(), x.e.sum())
                row[s] = f"{x.observed.sum() / x.e.sum():.2f} [{lo:.2f}-{hi:.2f}]"
            cg = d["sub"] == "C>G"
            tv = d["sub"].isin(["C>A", "A>T", "A>C"])
            ratio = (d[cg].observed.sum() / d[cg].e.sum()) / (
                d[tv].observed.sum() / d[tv].e.sum()
            )
            print(
                f"\n--- {name}: {d.transcript.nunique()} genes, all {d.observed.sum() / d.e.sum():.2f},"
                f" C>G over other transversions {ratio:.2f}"
            )
            for s in sorted(row):
                print(f"   {s:8s} {row[s]}")


def summarise() -> pd.DataFrame:
    """Sum observed and each run's expected by group and substitution."""
    ink = pd.read_csv(VARIANTS["ink"], sep="\t", compression="gzip")
    ink_genes = pd.read_csv(GENES["ink"], sep="\t")
    ink_genes["region"] = region_of(ink_genes)
    ink = ink.merge(
        ink_genes[["transcript", "role", "region"]],
        on="transcript",
        validate="many_to_one",
    )
    green = pd.read_csv(VARIANTS["green"], sep="\t", compression="gzip")
    genes = pd.read_csv(GENES["green"], sep="\t", keep_default_na=False)
    green = green.merge(
        genes[["transcript", "role", "region", "outlier"]],
        on="transcript",
        validate="many_to_one",
    )
    ink, green = (d[d.annotation == "synonymous_variant"].copy() for d in (ink, green))
    for d in (ink, green):
        d["sub"] = substitution(d)
        for run, col in RR.items():
            d[f"exp_{run}"] = d.expected * d[col]
    # Ink genes in a C>G region are counted with the region's outliers instead.
    ink["group"] = np.select(
        [
            ink.role == "control",
            ink.region != "",
            ink.gene.isin(JONSSON_INK),
        ],
        ["controls", "", "unexplained, in 7p, 16p or 16q"],
        "unexplained, elsewhere",
    )
    in_region = green.region.isin(CG_REGIONS)
    green["group"] = np.select(
        [
            green.outlier & in_region,
            (green.role == "target") & (green.region == ""),
            ~green.outlier & in_region,
            ~green.outlier & (green.region == "other end, < 10 Mb"),
        ],
        [
            "outliers in a C>G region",
            "outliers near other ends",
            green.region,
            "other chromosome ends, < 10 Mb",
        ],
        "",
    )
    v = pd.concat([ink, green])
    v = v[v.group != ""]
    out = (
        v.groupby(["group", "sub"])
        .agg(
            observed=("observed", "sum"),
            expected=("expected", "sum"),
            **{f"exp_{run}": (f"exp_{run}", "sum") for run in RR},
        )
        .reset_index()
    )
    genes = v.groupby("group").transcript.nunique().rename("genes")
    out = out.merge(genes, on="group", validate="many_to_one")
    out.to_csv(SUMMARY, sep="\t", index=False, float_format="%.4f")
    print(f"Wrote {SUMMARY}")
    return out


def draw(ax: plt.Axes, s: pd.DataFrame, groups: list, value: str, num: dict) -> None:
    """
    One panel: a value per substitution for each group, relative to the controls.

    ``value`` is ``"expected"`` or ``"exp_<run>"`` for o/e with 95% Poisson intervals, or
    ``"lift_<run>"`` for how much the run's rr raises the expected count.
    """
    ctrl = s[s.group == "controls"].set_index("sub").reindex(SUBS)
    x = np.arange(len(SUBS))
    for j, g in enumerate(groups):
        _, col, marker, filled, label = GROUPS[g]
        d = s[s.group == g].set_index("sub").reindex(SUBS)
        xs = x + (j - (len(groups) - 1) / 2) * 0.17
        if value.startswith("lift_"):
            exp = f"exp_{value[5:]}"
            y = (d[exp] / d.expected) / (ctrl[exp] / ctrl.expected)
            num[g] = dict(zip(SUBS, y.round(3).tolist()))
        else:
            e = d[value] * (ctrl.observed / ctrl[value])
            y = d.observed / e
            ci = np.array([poisson_ci(o, ee) for o, ee in zip(d.observed, e)])
            ax.vlines(xs, ci[:, 0], ci[:, 1], color=col, lw=1.5, zorder=2)
            tv = ["C>A", "A>T", "A>C"]
            num[g] = {
                "genes": int(d.genes.iloc[0]),
                "oe": dict(zip(SUBS, y.round(3).tolist())),
                "all": round(float(d.observed.sum() / e.sum()), 3),
                "C>G over other transversions": round(
                    float(y["C>G"] / (d.observed[tv].sum() / e[tv].sum())), 3
                ),
            }
        ax.plot(
            xs,
            y,
            marker,
            ms=7,
            ls="none",
            color=col,
            markerfacecolor=col if filled else "white",
            markeredgewidth=1.5,
            zorder=3,
            label=f"{label} ({int(d.genes.iloc[0])})",
        )
    ax.axhline(1, color=SECONDARY, lw=1, ls="--", zorder=1)
    ax.axvline(3.5, color=MUTED, lw=1, zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels(SUBS, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(SUBS) - 0.4)
    for xt, text in ((1.5, "transversions"), (5, "transitions")):
        ax.text(
            xt,
            0.995,
            text,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=12,
            color=SECONDARY,
        )
    finish(ax, grid=None)


def dnm_regions(training: str) -> pd.DataFrame:
    """
    Compare the rr training DNMs in each C>G region with what rr models predict.

    Each context's model is refit as ``rr_replication_timing.py`` does (as gnomad_methods
    does) on one half of the chromosomes and scored on the other, with the pipeline's
    ridge penalty (2000), with no penalty, and with no features (the context's average
    DNM share). The three regions are all on even chromosomes, so their predictions
    come from models fit on the odd ones. Writes ``DNM_SUMMARY``.
    """
    tr = pd.read_csv(training, sep="\t", compression="gzip")
    # The pipeline drops rows with a missing feature.
    tr = tr[~tr.x.str.contains("null") & tr.label.notna()].copy()
    tr["region"] = "rest"
    for name, (chrom, start, end) in CG_REGIONS.items():
        tr.loc[(tr.contig == chrom) & tr.pos.between(start, end), "region"] = name
    for ctx, g in tr.groupby("context"):
        x = np.array([list(map(float, s.split(","))) for s in g.x])
        y = g.label.to_numpy(float)
        for fold in ("odd", "even"):
            test = (g.fold == fold).to_numpy()
            for model, penalty in MODELS.items():
                if penalty is None:
                    pred = np.full(test.sum(), y[~test].mean())
                else:
                    pred = held_out(x, y, ~test, penalty)[1]
                tr.loc[g.index[test], model] = pred
    out = (
        tr.groupby("region")
        .agg(dnms=("label", "sum"), **{m: (m, "sum") for m in MODELS})
        .reset_index()
    )
    out.to_csv(DNM_SUMMARY, sep="\t", index=False, float_format="%.3f")
    print(f"Wrote {DNM_SUMMARY}")
    return out


def draw_dnms(ax: plt.Axes, d: pd.DataFrame, num: dict) -> None:
    """Training DNMs over each model's held-out prediction, per C>G region."""
    d = d.set_index("region").reindex(list(CG_REGIONS))
    x = np.arange(len(d))
    for j, (model, (col, marker, filled)) in enumerate(MODEL_STYLE.items()):
        ci = np.array([poisson_ci(o, e) for o, e in zip(d.dnms, d[model])])
        xs = x + (j - 1) * 0.2
        ax.vlines(xs, ci[:, 0], ci[:, 1], color=col, lw=1.5, zorder=2)
        ax.plot(
            xs,
            d.dnms / d[model],
            marker,
            ms=7,
            ls="none",
            color=col,
            markerfacecolor=col if filled else "white",
            markeredgewidth=1.5,
            zorder=3,
            label=model,
        )
        num[model] = dict(zip(d.index, (d.dnms / d[model]).round(3).tolist()))
    num["DNMs"] = dict(zip(d.index, d.dnms.astype(int).tolist()))
    ax.axhline(1, color=SECONDARY, lw=1, ls="--", zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels(
        [f"{GROUPS[r][4]}\n{int(n)} DNMs" for r, n in zip(d.index, d.dnms)]
    )
    ax.set_xlim(-0.6, len(d) - 0.4)
    ax.set_ylabel("DNMs, observed / predicted")
    ax.legend(loc="upper right", fontsize=12, handletextpad=0.3)
    finish(ax, grid=None)


def figure(training: str = None) -> None:
    """Draw o/e by substitution, what each rr adds, and the training DNMs."""
    s = summarise() if VARIANTS["green"].exists() else pd.read_csv(SUMMARY, sep="\t")
    dnms = dnm_regions(training) if training else pd.read_csv(DNM_SUMMARY, sep="\t")
    regions = [g for g, spec in GROUPS.items() if spec[0] == "regions"]
    outliers = [g for g, spec in GROUPS.items() if spec[0] == "outliers"]
    num = {"controls genes": int(s.loc[s.group == "controls", "genes"].iloc[0])}
    apply()
    fig, axes = plt.subplots(3, 2, figsize=(13, 17))
    fig.subplots_adjust(wspace=0.2, hspace=0.45)
    panels = [
        ("a", "Regions, no rr", regions, "expected"),
        ("b", "Outliers, no rr", outliers, "expected"),
        ("c", "What ridge adds to expected", regions, "lift_ridge"),
        ("d", "What the Gnocchi way adds", regions, "lift_gnocchi"),
        ("e", "Regions, with ridge", regions, "exp_ridge"),
    ]
    for ax, (letter, title, groups, value) in zip(axes.flat, panels):
        num[f"{letter} ({value})"] = {}
        draw(ax, s, groups, value, num[f"{letter} ({value})"])
        panel(ax, letter, title)
        ax.set_ylim(0.75, 2.3)
        if letter == "a":
            ax.legend(
                loc="upper right",
                bbox_to_anchor=(1, 0.93),
                fontsize=12,
                handletextpad=0.3,
            )
        elif letter == "b":
            ax.legend(
                loc="upper right",
                bbox_to_anchor=(1, 0.93),
                fontsize=12,
                handletextpad=0.3,
            )
        else:
            note(ax, "groups as in a", y=0.9)
        if letter in "ace":
            ax.set_ylabel("relative to control genes")
        else:
            ax.tick_params(labelleft=False)
    num["f (training DNMs, held out)"] = {}
    draw_dnms(axes[2, 1], dnms, num["f (training DNMs, held out)"])
    panel(axes[2, 1], "f", "rr training DNMs, by model")
    save(fig, FIG / "substitution_regions.png")
    with open(FIG / "numbers_substitution.json", "w") as f:
        json.dump(num, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--set", choices=["ink", "green"], default="ink")
    p.add_argument("--figure", action="store_true", help="Draw the figure.")
    p.add_argument(
        "--training",
        help="rr training TSV (ridge_training.tsv.bgz) to rebuild the DNM summary.",
    )
    p.add_argument(
        "--write-genes", action="store_true", help="Write the set's gene list."
    )
    a = p.parse_args()
    if a.figure:
        figure(a.training)
    elif a.write_genes:
        write_genes(a.set)
    elif a.set == "ink":
        analyse()
    else:
        analyse_green()
