"""
Does the mutation rate alone predict gnomAD obs/exp? Figures and numbers for report.md.

Checks Jeremy Guez's Genetics Gym finding (ranking missense variants by low mutation
rate alone shows depletion under gnomAD's expected counts) on synonymous sites, where
there is no selection, for the v2.1.1, v4.1.1 and v4.1.3 plateau models. Each model is
applied to the high-coverage synonymous training sites it was fit on (autosomes).

Run from this folder's parent: ``python scripts/analysis.py``.
"""

import json
import pathlib
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2, spearmanr

HERE = pathlib.Path(__file__).resolve().parent.parent
DATA = HERE / "data"
FIG = HERE / "figures"
sys.path.insert(0, str(HERE / "scripts"))
import report_style as rs  # noqa: E402

rs.apply(15)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm, to_rgb  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

VERSIONS = ["v2.1.1", "v4.1.1", "v4.1.3"]
VC = {"v2.1.1": rs.MUTED, "v4.1.1": rs.SECONDARY, "v4.1.3": rs.INK}
VM = {"v2.1.1": "o", "v4.1.1": "s", "v4.1.3": "D"}
CLASSES = ["transversion", "non-CpG transition", "CpG"]
CC = {"transversion": rs.BLUE, "non-CpG transition": rs.ORANGE, "CpG": rs.AQUA}
SETUPS = [
    "gnomAD current",
    "One model (Julia)",
    "One model + context offsets",
    "Missense stratification (any model)",
]
SC = dict(zip(SETUPS, [rs.INK, rs.BLUE, rs.ORANGE, rs.AQUA]))
BINS = [0, 0.05, 0.2, 0.4, 0.6, 0.8, 1.0]
BIN_LABELS = ["0–5", "5–20", "20–40", "40–60", "60–80", "80–100"]
# The stored v2.1.1 plateau model (gs://gnomad/v2.1.1/constraint/models/), used only to
# check that the refit from the public data below reproduces it.
V2_STORED = {
    False: (0.006329250846036688, 21507652.91296915),
    True: (0.22745008988386287, 5117701.385399316),
}


def ols(g: pd.DataFrame) -> tuple:
    """Unweighted least squares of obs/possible on mu, as the plateau models are fit."""
    x = np.column_stack([np.ones(len(g)), g.mu])
    a, b = np.linalg.lstsq(x, (g.obs / g.pos).values, rcond=None)[0]
    return float(a), float(b)


def load_v2() -> tuple:
    """Per-context sums of the v2.1.1 high-coverage (median depth >= 40) training sites."""
    p = pd.read_csv(
        DATA / "v2.1.1_training_autosomes.txt.bgz", sep="\t", compression="gzip"
    )
    h = p[p.exome_coverage >= 40]
    g = (
        h.groupby(["context", "ref", "alt", "methylation_level"])
        .agg(
            obs=("variant_count", "sum"),
            pos=("possible_variants", "sum"),
            mu=("mu_snp", "first"),
            cpg=("cpg", "first"),
            mtype=("variant_type", "first"),
        )
        .reset_index()
    )
    g["cpg"] = g.cpg.astype(str).str.lower().eq("true")
    coefs = {c: ols(g[g.cpg == c]) for c in (False, True)}
    for c in (False, True):
        assert np.allclose(coefs[c], V2_STORED[c], rtol=1e-4), (c, coefs[c])
    return g, coefs


def load_v4(version: str) -> tuple:
    """Per-context sums of a v4 training set's high-coverage autosomal rows, and its model."""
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
    bm = df.build_model.fillna("").astype(str)
    h = df[
        bm.str.contains('"high"') & bm.str.contains("autosome_or_par") & df.obs.notna()
    ]
    g = (
        h.groupby(["context", "ref", "alt", "methylation_level"])
        .agg(
            obs=("obs", "sum"),
            pos=("possible_variants", "sum"),
            mu=("mu_snp", "first"),
            cpg=("cpg", "first"),
            mtype=("mutation_type", "first"),
        )
        .reset_index()
    )
    g["cpg"] = g.cpg.astype(str).str.lower().eq("true")
    line = [
        l
        for l in (DATA / "plateau_models_v4.txt").read_text().splitlines()
        if l.startswith(f"MODEL {version[1:]} plateau:")
    ][0]
    coefs = {}
    for m in re.finditer(
        r"Struct\(cpg=(True|False), genomic_region='(\w+)'\): "
        r"\[\[([-\d.e]+), ([-\d.e]+)\]",
        line,
    ):
        if m.group(2) == "autosome_or_par":
            coefs[m.group(1) == "True"] = (float(m.group(3)), float(m.group(4)))
    for c in (False, True):
        refit = ols(g[g.cpg == c])
        assert np.allclose(refit, coefs[c], rtol=1e-4), (version, c, refit, coefs[c])
    return g, coefs


def fit_saturating(g: pd.DataFrame) -> tuple:
    """Fit share observed = 1 - exp(-(a + b * mu)) by binomial likelihood (mu in 1e-8).

    The same form, fit and two groups as the saturating curve in the rr report's
    plateau comparison (``followup/plateau_models.py``).
    """
    from scipy.optimize import minimize

    x, k, n = g.mu.values * 1e8, g.obs.values, g.pos.values

    def nll(t: np.ndarray) -> float:
        p = np.clip(1 - np.exp(-(np.exp(t[0]) + np.exp(t[1]) * x)), 1e-12, 1 - 1e-12)
        return float(-(k * np.log(p) + (n - k) * np.log(1 - p)).sum())

    r = minimize(
        nll,
        [np.log(0.03), np.log(0.4)],
        method="Nelder-Mead",
        options={"xatol": 1e-10, "fatol": 1e-8, "maxiter": 10000},
    )
    return float(np.exp(r.x[0])), float(np.exp(r.x[1]))


def prepare(g: pd.DataFrame, coefs: dict, saturating: bool = False) -> tuple:
    """Add expected counts, relative O/E and each context's share of sites, sorted by mu.

    ``coefs`` holds the plateau line (intercept, slope) per CpG status, or with
    ``saturating`` the curve's (a, b) per CpG status.
    """
    g = g.copy()
    a = g.cpg.map(lambda c: coefs[c][0])
    b = g.cpg.map(lambda c: coefs[c][1])
    if saturating:
        g["pred"] = 1 - np.exp(-(a + b * g.mu * 1e8))
        g["a"] = 0.0
    else:
        g["pred"] = a + b * g.mu
        g["a"] = a
    g["b"] = b
    g["exp"] = g.pos * g.pred
    g = g.sort_values(["mu", "context", "alt"]).reset_index(drop=True)
    tot = g.obs.sum() / g.exp.sum()
    g["rel"] = g.obs / g.exp / tot
    g["q_hi"] = g.pos.cumsum() / g.pos.sum()
    g["q_lo"] = g.q_hi - g.pos / g.pos.sum()
    return g, tot


def poisson_rel(o: float, e: float, tot: float) -> tuple:
    """Relative O/E with an exact 95% Poisson interval on the observed count."""
    lo = chi2.ppf(0.025, 2 * o) / 2 if o > 0 else 0.0
    hi = chi2.ppf(0.975, 2 * o + 2) / 2
    return o / e / tot, lo / e / tot, hi / e / tot


def window(g: pd.DataFrame, tot: float, lo: float, hi: float) -> dict:
    """Relative O/E of the sites between quantiles lo and hi of mu (contexts split)."""
    frac = (np.minimum(g.q_hi, hi) - np.maximum(g.q_lo, lo)).clip(lower=0) / (
        g.q_hi - g.q_lo
    )
    o, e = float((g.obs * frac).sum()), float((g.exp * frac).sum())
    r, rlo, rhi = poisson_rel(o, e, tot)
    a_share = float((g.pos * g.a * frac).sum() / e)
    sel = g[frac > 0]
    return {
        "rel": r,
        "lo": rlo,
        "hi": rhi,
        "obs": o,
        "exp": e,
        "intercept_share": a_share,
        "n_contexts": int(len(sel)),
        "classes": sel.mtype.value_counts().to_dict(),
    }


def summarize(name: str, g: pd.DataFrame, tot: float, coefs: dict) -> dict:
    """Every number the report quotes for one version."""
    out = {
        "total_oe": tot,
        "plateau": {str(k): v for k, v in coefs.items()},
        "n_contexts": int(len(g)),
        "sites": int(g.pos.sum()),
        "observed": int(g.obs.sum()),
    }
    bins = [window(g, tot, lo, hi) for lo, hi in zip(BINS[:-1], BINS[1:])]
    out["bins"] = dict(zip(BIN_LABELS, bins))
    low, high = bins[0], window(g, tot, 0.95, 1.0)
    out["D_minus_mu"] = {
        "D": 1 - low["rel"],
        "lo": 1 - low["hi"],
        "hi": 1 - low["lo"],
        "contexts": low["n_contexts"],
        "classes": low["classes"],
        "intercept_share": low["intercept_share"],
    }
    out["D_plus_mu"] = {
        "D": 1 - high["rel"],
        "lo": 1 - high["hi"],
        "hi": 1 - high["lo"],
    }
    out["classes"] = {}
    for c in CLASSES:
        s = g[g.mtype == c]
        r, lo, hi = poisson_rel(s.obs.sum(), s.exp.sum(), tot)
        out["classes"][c] = {
            "rel": r,
            "lo": lo,
            "hi": hi,
            "share_sites": s.pos.sum() / g.pos.sum(),
        }
    w = g.exp
    out["sd_contexts"] = float(np.sqrt(np.average((g.rel - 1) ** 2, weights=w)))
    for t in (0.05, 0.10):
        out[f"share_sites_off_{int(t * 100)}pct"] = float(
            g.pos[(g.rel - 1).abs() > t].sum() / g.pos.sum()
        )
    out["continuous"] = continuous(g, tot)
    out["cpg"] = cpg_summary(g, tot)
    print(
        f"{name}: D(-mu) {out['D_minus_mu']['D']:.3f}, SD {out['sd_contexts']:.3f}, "
        f"classes {[round(out['classes'][c]['rel'], 3) for c in CLASSES]}"
    )
    return out


QS = np.round(np.arange(0.01, 0.505, 0.01), 2)


def mu_trend_r2(g: pd.DataFrame, deg: int = 3) -> tuple:
    """Share of the context-level O/E spread that a smooth function of mu explains.

    A cubic in log10(mu), weighted by expected count, across every context: the part of
    each context's O/E that mu alone can predict.
    """
    lx, w, y = np.log10(g.mu.values), g.exp.values, g.rel.values
    x = np.vander(lx, deg + 1)
    beta = np.linalg.lstsq(x * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
    fit = x @ beta
    tot_var = np.average((y - 1) ** 2, weights=w)
    res_var = np.average((y - fit) ** 2, weights=w)
    return (
        float(1 - res_var / tot_var),
        float(np.sqrt(tot_var)),
        float(np.sqrt(res_var)),
        fit,
    )


def continuous(g: pd.DataFrame, tot: float) -> dict:
    """D for every cutoff, the cumulative observed-vs-expected gap, and the mu trend's R^2."""
    d_lo = [1 - window(g, tot, 0, q)["rel"] for q in QS]
    d_hi = [1 - window(g, tot, 1 - q, 1)["rel"] for q in QS]
    gap = (g.obs.cumsum() / g.obs.sum() - g.exp.cumsum() / g.exp.sum()).values
    r2, sd, sd_res, _ = mu_trend_r2(g)
    pois = float(np.sqrt(np.average(1 / g.exp.values, weights=g.exp.values)))
    return {
        "q": QS.tolist(),
        "D_minus": d_lo,
        "D_plus": d_hi,
        "gap_x": g.q_hi.tolist(),
        "gap": gap.tolist(),
        "max_abs_gap": float(np.abs(gap).max()),
        "mu_trend_r2": r2,
        "sd": sd,
        "sd_after_mu_trend": sd_res,
        "poisson_sd": pois,
    }


def cpg_summary(g: pd.DataFrame, tot: float) -> dict:
    """Summarize the CpG contexts: share observed, line prediction, O/E by methylation."""
    c = g[g.cpg].copy()
    out = {
        "share_sites": float(c.pos.sum() / g.pos.sum()),
        "share_observed": float(c.obs.sum() / c.pos.sum()),
        "intercept_share": float((c.pos * c.a).sum() / c.exp.sum()),
        "max_pred": float(c.pred.max()),
        "contexts_pred_over_1": c.loc[c.pred > 1, "context"].tolist(),
        "sites_pred_over_1": float(c.loc[c.pred > 1, "pos"].sum() / c.pos.sum()),
    }
    for m, s in c.groupby("methylation_level"):
        r, lo, hi = poisson_rel(s.obs.sum(), s.exp.sum(), tot)
        out[f"meth{m}"] = {
            "rel": r,
            "lo": lo,
            "hi": hi,
            "share_observed": float(s.obs.sum() / s.pos.sum()),
            "pred_min": float(s.pred.min()),
            "pred_max": float(s.pred.max()),
        }
    return out


def fig_jeremy(j: pd.DataFrame) -> None:
    """Fig. 1: Jeremy's numbers from his Genetics Gym note."""
    fig, ax = plt.subplots(
        1, 3, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.25, 1.25, 0.9]}
    )
    b = j[j.table == "benchmark_missense"]
    for i, s in enumerate(SETUPS):
        for k, (scope, dy, mk) in enumerate([("GW", -0.13, "o"), ("WG", 0.13, "s")]):
            r = b[(b.setup == s) & (b.scope == scope)].iloc[0]
            y = i + dy
            ax[0].plot([r.lo, r.hi], [y, y], color=SC[s], lw=2)
            ax[0].plot(
                r.value,
                y,
                marker=mk,
                color=SC[s],
                ms=8,
                mfc=SC[s] if scope == "GW" else "white",
                mew=2,
            )
    ax[0].axvline(0, color=rs.AXIS, lw=1)
    ax[0].set_yticks(range(len(SETUPS)))
    ax[0].set_yticklabels(
        [
            "gnomAD current",
            "One model\n(Julia)",
            "One model +\ncontext offsets",
            "Missense\nstratification",
        ]
    )
    ax[0].invert_yaxis()
    ax[0].set_xlabel("D(−μ) on missense")
    ax[0].set_xlim(-0.03, 0.23)
    ax[0].plot([], [], "o", color=rs.SECONDARY, label="genome-wide")
    ax[0].plot(
        [], [], "s", color=rs.SECONDARY, mfc="white", mew=2, label="within genes"
    )
    ax[0].legend(loc="lower right")
    rs.panel(ax[0], "a", "The benchmark")
    rs.finish(ax[0], grid="x")

    am = j[j.table == "am_classes"]
    strata = ["All", "AM < 0.1", "AM 0.1-0.34", "AM 0.34-0.564", "AM > 0.564"]
    for i, s in enumerate(SETUPS[:3]):
        v = [am[(am.setup == s) & (am.stratum == st)].value.iloc[0] for st in strata]
        ax[1].plot(range(len(strata)), v, marker="o", color=SC[s])
        ax[1].text(
            4.15,
            v[-1] + (0.012 if i == 2 else -0.004 if i == 1 else 0),
            ["current", "one model", "+ offsets"][i],
            color=SC[s],
            fontsize=12,
            va="center",
        )
    ax[1].axhline(0, color=rs.AXIS, lw=1)
    ax[1].set_xticks(range(len(strata)))
    ax[1].set_xticklabels(
        ["all", "<0.1", "0.1–0.34", "0.34–0.56", ">0.56"], rotation=30, ha="right"
    )
    ax[1].set_xlabel("AlphaMissense score class")
    ax[1].set_ylabel("D(−μ) on missense, genome-wide")
    ax[1].set_ylim(-0.04, 0.22)
    ax[1].set_xlim(-0.3, 5.1)
    rs.panel(ax[1], "b", "By AlphaMissense class")
    rs.finish(ax[1])

    syn = j[j.table == "synonymous_heldout"]
    for i, s in enumerate(SETUPS[:3]):
        for scope, dx, mk in [("GW", -0.12, "o"), ("WG", 0.12, "s")]:
            v = syn[(syn.setup == s) & (syn.scope == scope)].value.iloc[0]
            ax[2].bar(
                i + dx,
                v,
                width=0.22,
                color=SC[s] if scope == "GW" else "white",
                edgecolor=SC[s],
                lw=2,
            )
    ax[2].axhline(0, color=rs.AXIS, lw=1)
    ax[2].set_xticks(range(3))
    ax[2].set_xticklabels(["current", "one\nmodel", "+ context\noffsets"])
    ax[2].set_ylabel("D(−μ) on synonymous (held out)")
    ax[2].set_ylim(-0.04, 0.22)
    rs.note(ax[2], "filled: genome-wide\nopen: within genes")
    rs.panel(ax[2], "c", "Synonymous")
    rs.finish(ax[2])
    fig.tight_layout(w_pad=2.5)
    rs.save(fig, FIG / "fig1_jeremy_benchmark.png")


def fig_contexts(res: dict) -> None:
    """Fig. 2: synonymous O/E of every context against its mutation rate, per version."""
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.8), sharey=True)
    for ax, v, letter in zip(axes, VERSIONS, "abc"):
        g, tot = res[v]
        cut = g.mu[g.q_hi >= 0.05].iloc[0]
        ax.axvspan(g.mu.min() * 0.8, cut, color=rs.GRID, alpha=0.7, lw=0)
        show = g[g.pos >= 1000]
        for c in CLASSES:
            s = show[show.mtype == c]
            ci = np.array([poisson_rel(o, e, tot)[1:] for o, e in zip(s.obs, s.exp)])
            ax.errorbar(
                s.mu,
                s.rel,
                yerr=[s.rel - ci[:, 0], ci[:, 1] - s.rel],
                fmt="none",
                ecolor=CC[c],
                alpha=0.6,
                lw=1,
            )
            ax.scatter(
                s.mu,
                s.rel,
                s=10 + 60 * np.sqrt(s.pos / s.pos.max()),
                color=CC[c],
                edgecolor="white",
                lw=0.5,
                label=c,
                zorder=3,
            )
        ax.axhline(1, color=rs.AXIS, lw=1)
        ax.set_xscale("log")
        d = 1 - window(g, tot, 0, 0.05)["rel"]
        ax.set_xlabel("mutation rate μ (log scale)")
        rs.note(
            ax,
            f"least mutable 5%\n(shaded): O/E {1 - d:.2f}",
            x=0.97,
            y=0.04,
            ha="right",
        )
        ax.texts[-1].set_fontsize(13)
        ax.texts[-1].set_va("bottom")
        rs.panel(ax, letter, v)
        rs.finish(ax)
    axes[0].set_ylabel("synonymous O/E (relative to all)")
    axes[0].set_ylim(0.5, 1.45)
    axes[2].legend(loc="upper right", markerscale=1.2, handletextpad=0.2)
    fig.tight_layout(w_pad=1.5)
    rs.save(fig, FIG / "fig2_contexts_by_mu.png")


def fig_summary(summ: dict, j: pd.DataFrame) -> None:
    """Fig. 3: O/E by mutation-rate bin, D(-mu), and O/E by mutation class, per version."""
    fig, ax = plt.subplots(
        1, 3, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.5, 0.9, 1.1]}
    )
    x = np.arange(len(BIN_LABELS))
    for k, v in enumerate(VERSIONS):
        b = summ[v]["bins"]
        y = [b[l]["rel"] for l in BIN_LABELS]
        lo = [b[l]["rel"] - b[l]["lo"] for l in BIN_LABELS]
        hi = [b[l]["hi"] - b[l]["rel"] for l in BIN_LABELS]
        ax[0].errorbar(
            x + (k - 1) * 0.08,
            y,
            yerr=[lo, hi],
            marker=VM[v],
            color=VC[v],
            label=v,
            capsize=0,
        )
    ax[0].axhline(1, color=rs.AXIS, lw=1)
    ax[0].set_xticks(x)
    ax[0].set_xticklabels(BIN_LABELS)
    ax[0].set_xlabel("sites ranked by μ, least mutable first (%)")
    ax[0].set_ylabel("synonymous O/E (relative to all)")
    ax[0].legend(loc="lower right")
    rs.panel(ax[0], "a", "O/E by mutation rate")
    rs.finish(ax[0])

    for k, v in enumerate(VERSIONS):
        d = summ[v]["D_minus_mu"]
        ax[1].bar(k, d["D"], color=VC[v], width=0.6)
        ax[1].errorbar(
            k,
            d["D"],
            yerr=[[d["D"] - d["lo"]], [d["hi"] - d["D"]]],
            color=rs.INK,
            capsize=3,
            lw=1,
        )
        ax[1].text(
            k, d["hi"] + 0.006, f"{d['D']:.2f}", ha="center", va="bottom", fontsize=13
        )
    jr = j[
        (j.table == "synonymous_heldout")
        & (j.setup == "gnomAD current")
        & (j.scope == "GW")
    ]
    ax[1].plot(
        3, jr.value.iloc[0], marker="*", ms=16, color=rs.INK, mfc="white", mew=1.5
    )
    ax[1].text(
        3,
        jr.value.iloc[0] + 0.012,
        f"{jr.value.iloc[0]:.2f}",
        ha="center",
        va="bottom",
        fontsize=13,
    )
    ax[1].set_xticks(range(4))
    ax[1].set_xticklabels(VERSIONS + ["Jeremy\n(held out)"], fontsize=12)
    ax[1].set_ylabel("D(−μ) on synonymous")
    ax[1].set_ylim(0, 0.25)
    rs.panel(ax[1], "b", "Least mutable 5%")
    rs.finish(ax[1])

    for k, v in enumerate(VERSIONS):
        for i, c in enumerate(CLASSES):
            r = summ[v]["classes"][c]
            ax[2].errorbar(
                i + (k - 1) * 0.18,
                r["rel"],
                yerr=[[r["rel"] - r["lo"]], [r["hi"] - r["rel"]]],
                marker=VM[v],
                color=VC[v],
                ms=8,
                ls="none",
            )
    ax[2].axhline(1, color=rs.AXIS, lw=1)
    ax[2].set_xticks(range(3))
    ax[2].set_xticklabels(["transversion", "non-CpG\ntransition", "CpG"])
    ax[2].set_ylabel("synonymous O/E (relative to all)")
    for i, c in enumerate(CLASSES):
        ax[2].get_xticklabels()[i].set_color(CC[c])
    rs.panel(ax[2], "c", "By mutation class")
    rs.finish(ax[2])
    fig.tight_layout(w_pad=2.0)
    rs.save(fig, FIG / "fig3_summary_by_version.png")


def wilson(k: float, n: float, z: float = 1.96) -> tuple:
    """95% Wilson interval of k / n."""
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def fig_plateau(res: dict, coefs: dict, sat: dict, summ: dict) -> dict:
    """Fig. 4: the non-CpG plateau line against the saturating curve, for v2.1.1 and v4.1.3."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.0))
    out = {}
    for ax, v, letter in zip(axes, ["v2.1.1", "v4.1.3"], "ab"):
        g, _ = res[v]
        s = g[(~g.cpg) & (g.pos >= 1000)]
        p = s.obs / s.pos
        xs = np.linspace(0, s.mu.max() * 1.05, 200)
        for cl in ["transversion", "non-CpG transition"]:
            t = s[s.mtype == cl]
            lo, hi = wilson(t.obs.values, t.pos.values)
            pt = t.obs / t.pos
            ax.errorbar(
                t.mu * 1e8,
                pt,
                yerr=[pt - lo, hi - pt],
                fmt="o",
                color=CC[cl],
                ms=5,
                lw=1,
                label=cl,
                alpha=0.85,
                zorder=3,
            )
        a, b = coefs[v][False]
        sa, sb = sat[v][False]
        ax.plot(
            xs * 1e8,
            a + b * xs,
            color=rs.INK,
            lw=2.5,
            label="plateau model (straight line)",
        )
        ax.plot(
            xs * 1e8,
            1 - np.exp(-(sa + sb * xs * 1e8)),
            color=rs.MUTED,
            lw=2.5,
            ls="--",
            label="saturating curve 1 − exp(−(a + b·μ))",
        )
        share = summ[v]["D_minus_mu"]["intercept_share"]
        rs.note(
            ax,
            f"line intercept {a:.3f}: {share:.0%} of the expected\ncount of the least mutable 5%",
            x=0.97,
            y=0.05,
            ha="right",
        )
        ax.texts[-1].set_va("bottom")
        ax.set_xlabel("mutation rate μ (× 10⁻⁸)")
        ax.set_xlim(0, xs.max() * 1e8)
        ax.set_ylim(0, None)
        rs.panel(ax, letter, f"{v}, non-CpG synonymous sites")
        rs.finish(ax)
        out[v] = {"max_share_observed": float(p.max())}
    axes[0].set_ylabel("share of possible sites observed")
    axes[0].legend(loc="upper left")
    fig.tight_layout(w_pad=2.5)
    rs.save(fig, FIG / "fig4_plateau_lines.png")
    return out


def fig_methods(j: pd.DataFrame) -> dict:
    """Fig. 11: where -mu sits among the 18 methods, and how much his correction moves them."""
    m = j[j.table == "methods"]
    wide = m.pivot_table(index="setup", columns=["scope", "stratum"], values="value")
    wide = wide.sort_values(("GW", "current"))
    mu = "-mu (no biology)"
    fig, ax = plt.subplots(1, 2, figsize=(13, 6.2), sharey=True)
    y = np.arange(len(wide))
    cols = [rs.ORANGE if n == mu else rs.BLUE_LIGHT for n in wide.index]
    ax[0].barh(y, wide[("GW", "current")], color=cols, height=0.7)
    ax[0].set_yticks(y)
    ax[0].set_yticklabels(["−μ (no biology)" if n == mu else n for n in wide.index])
    ax[0].set_xlabel("D, top 5% genome-wide (current expected)")
    below = [
        n
        for n in wide.index
        if n != mu and wide.loc[n, ("GW", "current")] < wide.loc[mu, ("GW", "current")]
    ]
    rs.panel(ax[0], "a", "Where −μ sits")
    rs.finish(ax[0], grid="x")
    for scope, mk, dy in [("GW", "o", -0.15), ("WG", "s", 0.15)]:
        dlt = wide[(scope, "corrected")] - wide[(scope, "current")]
        ax[1].scatter(
            dlt,
            y + dy,
            marker=mk,
            color=[rs.ORANGE if n == mu else rs.BLUE for n in wide.index],
            facecolor=[
                rs.ORANGE if n == mu else (rs.BLUE if scope == "GW" else "white")
                for n in wide.index
            ],
            s=45,
            lw=1.5,
            label="genome-wide" if scope == "GW" else "within genes",
            zorder=3,
        )
    ax[1].axvline(0, color=rs.AXIS, lw=1)
    ax[1].set_xlabel("change in D with the corrected expected counts")
    ax[1].legend(loc="lower left")
    rs.panel(ax[1], "b", "How much each method moves")
    rs.finish(ax[1], grid="x")
    fig.tight_layout(w_pad=2.0)
    rs.save(fig, FIG / "fig11_methods.png")
    meth = wide.drop(index=mu)
    return {
        "spearman_GW": float(
            spearmanr(meth[("GW", "current")], meth[("GW", "corrected")])[0]
        ),
        "spearman_WG": float(
            spearmanr(meth[("WG", "current")], meth[("WG", "corrected")])[0]
        ),
        "methods_below_mu_GW": list(
            meth.index[meth[("GW", "current")] < wide.loc[mu, ("GW", "current")]]
        ),
        "max_abs_change": float(
            max(
                (meth[(s, "corrected")] - meth[(s, "current")]).abs().max()
                for s in ("GW", "WG")
            )
        ),
    }


METH_C = {0: "#9fe0c8", 1: rs.AQUA, 2: "#0f6b4a"}


def fig_cpg(res: dict, coefs: dict, sat: dict, summ: dict) -> None:
    """Fig. 5: the CpG plateau line in v2.1.1 and v4.1.3, and CpG O/E by methylation level."""
    fig, ax = plt.subplots(
        1, 3, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1, 1, 0.8]}
    )
    for a, v, letter in zip(ax[:2], ["v2.1.1", "v4.1.3"], "ab"):
        g, _ = res[v]
        c = g[g.cpg]
        xs = np.linspace(0, c.mu.max() * 1.08, 50)
        ca, cb = coefs[v][True]
        pred = ca + cb * xs
        a.axhline(1, color=rs.MUTED, lw=1.5, ls=":")
        a.text(
            xs.max() * 1e8 * 0.02,
            1.015,
            "every site observed",
            fontsize=12,
            color=rs.SECONDARY,
            va="bottom",
        )
        a.fill_between(xs * 1e8, 1, np.maximum(pred, 1), color=rs.RED, alpha=0.25, lw=0)
        a.plot(xs * 1e8, pred, color=rs.INK, lw=2.5, label="plateau line")
        sa, sb = sat[v][True]
        a.plot(
            xs * 1e8,
            1 - np.exp(-(sa + sb * xs * 1e8)),
            color=rs.MUTED,
            lw=2.5,
            ls="--",
            label="saturating curve",
        )
        for m in (0, 1, 2):
            s = c[c.methylation_level == m]
            lo, hi = wilson(s.obs.values, s.pos.values)
            p = s.obs / s.pos
            a.errorbar(
                s.mu * 1e8,
                p,
                yerr=[p - lo, hi - p],
                fmt="o",
                ms=8,
                color=METH_C[m],
                mec="white",
                mew=0.8,
                lw=1,
                label=f"methylation {m}",
                zorder=3,
            )
        cs = summ[v]["cpg"]
        rs.note(
            a,
            f"line intercept {ca:.2f}\n({cs['intercept_share']:.0%} of CpG expected);\n"
            f"highest prediction {cs['max_pred']:.2f}",
            x=0.97,
            y=0.05,
            ha="right",
        )
        a.texts[-1].set_va("bottom")
        a.set_xlim(0, xs.max() * 1e8)
        a.set_ylim(0, 1.12)
        a.set_xlabel("mutation rate μ (× 10⁻⁸)")
        rs.panel(a, letter, f"{v}, CpG synonymous sites")
        rs.finish(a)
    ax[0].set_ylabel("share of possible sites observed")
    ax[0].legend(
        loc="upper left", bbox_to_anchor=(0.0, 0.92), fontsize=12, handletextpad=0.3
    )
    for k, v in enumerate(["v2.1.1", "v4.1.3"]):
        for m in (0, 1, 2):
            r = summ[v]["cpg"][f"meth{m}"]
            ax[2].errorbar(
                m + (k - 0.5) * 0.25,
                r["rel"],
                yerr=[[r["rel"] - r["lo"]], [r["hi"] - r["rel"]]],
                marker=VM[v],
                color=VC[v],
                ms=9,
                ls="none",
                label=v if m == 0 else None,
            )
    ax[2].axhline(1, color=rs.AXIS, lw=1)
    ax[2].set_xticks([0, 1, 2])
    ax[2].set_xlabel("CpG methylation level")
    ax[2].set_ylabel("synonymous O/E (relative to all)")
    ax[2].legend(loc="lower right")
    rs.panel(ax[2], "c", "CpG O/E")
    rs.finish(ax[2])
    fig.tight_layout(w_pad=2.0)
    rs.save(fig, FIG / "fig5_cpg.png")


def fig_continuous(summ: dict) -> None:
    """Fig. 10: D at every cutoff, the cumulative observed-vs-expected gap, and the mu trend's share."""
    fig, ax = plt.subplots(
        1, 3, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.2, 1.2, 0.8]}
    )
    for v in VERSIONS:
        cc = summ[v]["continuous"]
        q = np.array(cc["q"]) * 100
        ax[0].plot(
            q,
            cc["D_minus"],
            color=VC[v],
            marker=VM[v],
            ms=4,
            markevery=5,
            label=f"{v}, −μ",
        )
        ax[0].plot(q, cc["D_plus"], color=VC[v], ls="--", lw=1.5)
    ax[0].axvline(5, color=rs.ORANGE, lw=1.5)
    ax[0].text(
        3.6,
        0.088,
        "5% cutoff",
        color=rs.ORANGE,
        fontsize=11,
        rotation=90,
        ha="center",
        va="center",
    )
    ax[0].axhline(0, color=rs.AXIS, lw=1)
    ax[0].set_xlabel("first q% of sites ranked by μ")
    ax[0].set_ylabel("D on synonymous sites")
    ax[0].set_xlim(0, 50)
    ax[0].set_ylim(-0.04, 0.25)
    ax[0].plot([], [], color=rs.SECONDARY, label="least mutable first")
    ax[0].plot([], [], color=rs.SECONDARY, ls="--", label="most mutable first")
    h, l = ax[0].get_legend_handles_labels()
    ax[0].legend(h, [x.replace(", −μ", "") for x in l], loc="upper right", fontsize=12)
    rs.panel(ax[0], "a", "D at every cutoff")
    rs.finish(ax[0])

    for v in VERSIONS:
        cc = summ[v]["continuous"]
        ax[1].plot(
            np.array(cc["gap_x"]) * 100, np.array(cc["gap"]) * 100, color=VC[v], label=v
        )
    ax[1].axhline(0, color=rs.AXIS, lw=1)
    ax[1].set_xlabel("share of sites, ranked by μ (%)")
    ax[1].set_ylabel("cumulative observed − expected\n(% of all variants)")
    ax[1].set_ylim(-3, 3)
    ax[1].legend(loc="lower right")
    rs.panel(ax[1], "b", "Across the whole ranking")
    rs.finish(ax[1])

    for k, v in enumerate(VERSIONS):
        cc = summ[v]["continuous"]
        r2 = cc["mu_trend_r2"]
        ax[2].bar(k, 100 * r2, color=VC[v], width=0.6)
        ax[2].text(
            k, 100 * r2 + 1.5, f"{r2:.0%}", ha="center", va="bottom", fontsize=13
        )
    ax[2].set_xticks(range(3))
    ax[2].set_xticklabels(VERSIONS, fontsize=12)
    ax[2].set_ylim(0, 100)
    ax[2].set_ylabel("context O/E spread explained\nby a smooth function of μ (%)")
    rs.panel(ax[2], "c", "How much is μ")
    rs.finish(ax[2])
    fig.tight_layout(w_pad=2.0)
    rs.save(fig, FIG / "fig10_continuous.png")


SUBST = ["A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "CpG C>T"]
"""Substitution types (strand-collapsed), with CpG transitions apart, as in the rr report."""
SUBST_C = dict(
    zip(
        SUBST,
        ["#1baf7a", "#2a78d6", "#9d8ee0", "#eb6834", "#c4302b", "#e8a317", "#3a3a3a"],
    )
)
TREND_C = "#d81b60"
TREND_HALF_WIDTH = 0.05
"""Half-width of the sliding window, in share of sites, for what mu alone predicts."""


def mu_trend_by_rank(g: pd.DataFrame, tot: float, n: int = 201) -> tuple:
    """O/E of the sites within TREND_HALF_WIDTH of each percentile of the ranking by mu."""
    x = np.linspace(0, 1, n)
    y = [
        window(g, tot, max(0.0, q - TREND_HALF_WIDTH), min(1.0, q + TREND_HALF_WIDTH))[
            "rel"
        ]
        for q in x
    ]
    return x, np.array(y)


LOG_HALF_WIDTH = 0.1
"""Half-width of the window in log10(mu) for what mu alone predicts on the log scale."""


def mu_trend_by_log_mu(g: pd.DataFrame, tot: float, n: int = 400) -> tuple:
    """O/E of the sites within LOG_HALF_WIDTH of each log10(mu); missing where none are."""
    lmu = np.log10(g.mu.values)
    x = np.linspace(lmu.min(), lmu.max(), n)
    y = np.full(n, np.nan)
    for i, c in enumerate(x):
        sel = np.abs(lmu - c) <= LOG_HALF_WIDTH
        if sel.any():
            y[i] = g.obs.values[sel].sum() / g.exp.values[sel].sum() / tot
    return np.power(10, x), y


def fig_calibration(raw: dict, coefs: dict, sat: dict) -> dict:
    """Fig. 6: each context's O/E against mu, coloured by substitution type, two x scales.

    Top row: x is the percentile of sites ranked by mu (each context as wide as its share
    of sites). Bottom row: x is mu on a log scale (each tenfold step the same width).
    """
    fits = [
        ("Straight lines (v4.1.3)", prepare(raw["v4.1.3"], coefs["v4.1.3"])),
        (
            "Saturating curves (v4.1.3)",
            prepare(raw["v4.1.3"], sat["v4.1.3"], saturating=True),
        ),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(13, 10.2), sharey=True)
    out = {}
    for col, (title, (g, tot)) in enumerate(fits):
        g = g.assign(
            subst=np.where(g.cpg, "CpG C>T", g.ref + ">" + g.alt),
            mid=100 * (g.q_lo + g.q_hi) / 2,
        )
        for row, xcol in enumerate(["mid", "mu8"]):
            ax = axes[row, col]
            letter = "abcd"[2 * row + col]
            gg = g.assign(mu8=g.mu * 1e8)
            for st in SUBST:
                t = gg[gg.subst == st]
                ax.scatter(
                    t[xcol],
                    t.rel,
                    s=10 + 160 * np.sqrt(t.pos / g.pos.max()),
                    color=SUBST_C[st],
                    edgecolor="white",
                    lw=0.6,
                    alpha=0.9,
                    zorder=3,
                    label=st,
                )
            if row == 0:
                x, y = mu_trend_by_rank(g, tot)
                x = 100 * x
            else:
                x, y = mu_trend_by_log_mu(g, tot)
                x = x * 1e8
            ax.plot(
                x, y, color=TREND_C, lw=3.5, zorder=4, label="what μ alone predicts"
            )
            ax.axhline(1, color=rs.MUTED, lw=1.5, ls=":", zorder=1)
            ax.set_ylim(0.55, 1.45)
            if row == 0:
                ax.set_xlim(0, 100)
                ax.set_xlabel("sites ranked by μ, least to most mutable (percentile)")
                top = ax.twiny()
                ticks = [5, 25, 50, 75, 95]
                mus = [g.mu[g.q_hi >= t / 100].iloc[0] * 1e8 for t in ticks]
                top.set_xlim(0, 100)
                top.set_xticks(ticks)
                top.set_xticklabels(
                    [f"{m:.2g}" for m in mus], fontsize=11, color=rs.SECONDARY
                )
                top.set_xlabel("μ (× 10⁻⁸)", fontsize=12, color=rs.SECONDARY)
                for sp in ("top", "right"):
                    top.spines[sp].set_visible(False)
                top.tick_params(length=3, color=rs.AXIS)
                rs.panel(ax, letter, title, pad=38)
            else:
                ax.set_xscale("log")
                ax.set_xlabel("mutation rate μ (× 10⁻⁸, log scale)")
                rs.panel(ax, letter, title.replace(" (v4.1.3)", ", by μ (v4.1.3)"))
            rs.finish(ax)
            ok = ~np.isnan(y)
            out[letter] = {
                "trend_min": float(np.nanmin(y)),
                "trend_max": float(np.nanmax(y)),
                "trend_x_at_min": float(x[ok][np.nanargmin(y[ok])]),
                "trend_x_at_max": float(x[ok][np.nanargmax(y[ok])]),
                "trend_at_low_end": float(y[ok][0]),
                "trend_at_high_end": float(y[ok][-1]),
            }
    for row in range(2):
        axes[row, 0].set_ylabel("synonymous O/E per context\n(relative to all)")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        h,
        l,
        loc="lower center",
        ncol=8,
        fontsize=12,
        handletextpad=0.3,
        columnspacing=1.0,
        bbox_to_anchor=(0.5, -0.005),
    )
    fig.tight_layout(w_pad=2.0, h_pad=2.5, rect=(0, 0.04, 1, 1))
    rs.save(fig, FIG / "fig6_calibration.png")
    return out


def fig_abstract(summ: dict, j: pd.DataFrame) -> None:
    """Fig. 0: a graphical abstract of the benchmark, the sanity check, the cause and the history."""
    from matplotlib.patches import FancyArrowPatch, Rectangle

    fig = plt.figure(figsize=(13, 5.2))
    xs = [0.0, 0.255, 0.51, 0.765]
    w = 0.225
    axes = [fig.add_axes([x, 0.0, w, 0.9]) for x in xs]
    for ax in axes:
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")
    for x0, x1 in zip(xs[:-1], xs[1:]):
        fig.patches.append(
            FancyArrowPatch(
                (x0 + w + 0.004, 0.47),
                (x1 - 0.006, 0.47),
                transform=fig.transFigure,
                arrowstyle="-|>",
                mutation_scale=18,
                color=rs.AXIS,
                lw=2,
            )
        )
    titles = [
        "a  The benchmark",
        "b  A no-biology check",
        "c  Why it fails",
        "d  Every release; a fix",
    ]
    for ax, t in zip(axes, titles):
        ax.text(
            0.0,
            1.02,
            t,
            fontsize=16,
            weight="bold",
            va="bottom",
            transform=ax.transAxes,
        )

    def strip(ax, y, label, cmap, outline_label, color):
        n = 20
        for i in range(n):
            ax.add_patch(
                Rectangle(
                    (0.02 + i * 0.048, y),
                    0.044,
                    0.09,
                    color=plt.get_cmap(cmap)(0.9 - 0.75 * i / n),
                    lw=0,
                )
            )
        ax.add_patch(
            Rectangle((0.015, y - 0.012), 0.054, 0.114, fill=False, ec=color, lw=2.5)
        )
        ax.text(
            0.015, y + 0.115, outline_label, color=color, fontsize=12, weight="bold"
        )
        ax.text(
            0.98,
            y - 0.035,
            label,
            ha="right",
            va="top",
            fontsize=11,
            color=rs.SECONDARY,
        )

    def bars(ax, y, top_label, top_value, color, d_text):
        for k, (lab, v, c) in enumerate(
            [("all variants", 1.0, rs.MUTED), (top_label, top_value, color)]
        ):
            yy = y - k * 0.1
            ax.add_patch(Rectangle((0.36, yy), 0.6 * v, 0.07, color=c, lw=0))
            ax.text(0.34, yy + 0.035, lab, ha="right", va="center", fontsize=12)
            ax.text(
                0.36 + 0.6 * v + 0.015,
                yy + 0.035,
                f"{v:.2f}",
                va="center",
                fontsize=12,
                color=c if k else rs.INK,
                weight="bold" if k else "normal",
            )
        ax.text(0.36, y + 0.1, "O/E", fontsize=12, color=rs.SECONDARY)
        ax.text(0.0, y - 0.25, d_text, fontsize=13, va="top", linespacing=1.3)

    # a. The benchmark.
    a = axes[0]
    a.text(
        0.0,
        0.92,
        "Rank missense variants by a\npredictor's score",
        fontsize=13,
        va="top",
    )
    strip(a, 0.64, "high score → low score", "Blues", "top 5%", rs.ORANGE)
    bars(
        a,
        0.40,
        "top 5%",
        0.40,
        rs.ORANGE,
        "D = 1 − 0.40 / 1.00 = 0.60\nfewer variants than expected:\na good predictor",
    )

    # b. The check with no biology.
    b = axes[1]
    b.text(
        0.0,
        0.92,
        "Rank by mutation rate alone,\nleast mutable first (−μ)",
        fontsize=13,
        va="top",
    )
    strip(b, 0.64, "low μ → high μ", "Greys", "least mutable 5%", rs.INK)
    syn = summ["v4.1.3"]["bins"]["0–5"]["rel"]
    bars(
        b,
        0.40,
        "least\nmutable 5%",
        syn,
        rs.INK,
        f"Should be D ≈ 0. It is\n{1 - syn:.2f} on synonymous sites (v4.1.3)\nand 0.19 on missense (Jeremy)",
    )

    # c. Why: a straight line through a curve that bends.
    c = axes[2]
    c.text(
        0.0,
        0.92,
        "Expected = one straight line;\nthe truth bends as sites saturate",
        fontsize=13,
        va="top",
    )
    inset = fig.add_axes([xs[2] + 0.025, 0.2, w - 0.03, 0.42])
    mu = np.linspace(0.02, 1, 200)
    truth = 1 - np.exp(-1.6 * mu)
    b_, a_ = np.polyfit(mu, truth, 1)
    inset.plot(mu, truth, color=rs.BLUE, lw=2.5, label="observed")
    inset.plot(mu, a_ + b_ * mu, color=rs.INK, lw=2.5, label="plateau line")
    low = (a_ + b_ * mu > truth) & (mu < 0.5)
    inset.fill_between(
        mu[low], truth[low], a_ + b_ * mu[low], color=rs.ORANGE, alpha=0.5, lw=0
    )
    inset.annotate(
        "least mutable:\nexpected too high,\nO/E < 1",
        xy=(0.06, (truth[low][3] + a_ + b_ * mu[low][3]) / 2),
        xytext=(0.42, 0.04),
        fontsize=11,
        color=rs.ORANGE,
        weight="bold",
        arrowprops=dict(arrowstyle="-|>", color=rs.ORANGE, lw=1.5),
    )
    inset.set_xlabel("mutation rate μ", fontsize=12)
    inset.set_ylabel("share observed", fontsize=12)
    inset.set_xticks([])
    inset.set_yticks([])
    inset.legend(loc="upper left", fontsize=11, handlelength=1.2)
    rs.finish(inset, grid=None)
    c.text(
        0.0,
        0.11,
        "So the least mutable sites (all\ntransversions) look depleted",
        fontsize=13,
        va="top",
    )

    # d. Every release, and a fit that bends removes it.
    d = axes[3]
    d.text(0.0, 0.92, "D(−μ) on synonymous sites", fontsize=13, va="top")
    satd = summ["v4.1.3"]["saturating"]["D_minus_mu"]["D"]
    vals = [(v, summ[v]["D_minus_mu"]["D"], VC[v]) for v in VERSIONS] + [
        ("v4.1.3,\ncurve*", satd, rs.BLUE)
    ]
    ins = fig.add_axes([xs[3] + 0.03, 0.2, w - 0.035, 0.5])
    for k, (lab, v, col) in enumerate(vals):
        ins.bar(k, v, color=col, width=0.65)
        ins.text(
            k,
            max(v, 0) + 0.006,
            f"{v:.2f}" if v > 0.01 else f"{v:.3f}",
            ha="center",
            va="bottom",
            fontsize=12,
        )
    ins.set_xticks(range(len(vals)))
    ins.set_xticklabels([v[0] for v in vals], fontsize=11)
    ins.set_yticks([0, 0.1, 0.2])
    ins.set_ylim(0, 0.24)
    ins.tick_params(axis="y", labelsize=11)
    rs.finish(ins)
    d.text(
        0.0,
        0.08,
        "*same sites and groups, a saturating\ncurve instead of a straight line",
        fontsize=11,
        va="top",
        color=rs.SECONDARY,
    )
    rs.save(fig, FIG / "fig0_abstract.png")


def fig_saturating(summ: dict) -> None:
    """Fig. 13: the straight plateau lines against saturating curves fit to the same sites."""
    fig, ax = plt.subplots(
        1, 3, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.25, 1.2, 1.0]}
    )
    x = np.arange(len(BIN_LABELS))
    for v in ["v2.1.1", "v4.1.3"]:
        for kind, ls in [("line", "-"), ("saturating", "--")]:
            b = summ[v]["bins"] if kind == "line" else summ[v]["saturating"]["bins"]
            y = [b[l]["rel"] for l in BIN_LABELS]
            col = (
                VC[v]
                if kind == "line"
                else (rs.BLUE if v == "v4.1.3" else rs.BLUE_LIGHT)
            )
            ax[0].plot(
                x,
                y,
                marker=VM[v],
                color=col,
                ls=ls,
                label=f"{v}, {'line' if kind == 'line' else 'curve'}",
            )
    ax[0].axhline(1, color=rs.AXIS, lw=1)
    ax[0].set_xticks(x)
    ax[0].set_xticklabels(BIN_LABELS)
    ax[0].set_xlabel("sites ranked by μ, least mutable first (%)")
    ax[0].set_ylabel("synonymous O/E (relative to all)")
    ax[0].legend(
        loc="upper left", fontsize=11, ncol=2, columnspacing=0.8, handlelength=1.6
    )
    ax[0].set_ylim(0.78, 1.17)
    ax[0].tick_params(axis="x", labelsize=11)
    rs.panel(ax[0], "a", "O/E by mutation rate")
    rs.finish(ax[0])

    for kind, col in [("line", rs.INK), ("saturating", rs.BLUE)]:
        cc = (
            summ["v4.1.3"]["continuous"]
            if kind == "line"
            else summ["v4.1.3"]["saturating"]["continuous"]
        )
        q = np.array(cc["q"]) * 100
        ax[1].plot(
            q,
            cc["D_minus"],
            color=col,
            label=f"{'straight line' if kind == 'line' else 'saturating curve'}",
        )
        ax[1].plot(q, cc["D_plus"], color=col, ls="--", lw=1.5)
    ax[1].axvline(5, color=rs.ORANGE, lw=1.5)
    ax[1].axhline(0, color=rs.AXIS, lw=1)
    ax[1].text(6, -0.045, "5% cutoff", color=rs.ORANGE, fontsize=12, va="bottom")
    ax[1].set_xlim(0, 50)
    ax[1].set_ylim(-0.05, 0.25)
    ax[1].set_xlabel("first q% of sites ranked by μ")
    ax[1].set_ylabel("D on synonymous sites (v4.1.3)")
    ax[1].plot([], [], color=rs.SECONDARY, label="least mutable first")
    ax[1].plot([], [], color=rs.SECONDARY, ls="--", label="most mutable first")
    ax[1].legend(loc="upper right", fontsize=12)
    rs.panel(ax[1], "b", "D at every cutoff")
    rs.finish(ax[1])

    metrics = [
        ("D(−μ)", lambda d: d["D_minus_mu"]["D"]),
        ("D(+μ)", lambda d: d["D_plus_mu"]["D"]),
        ("sites\n>10% off", lambda d: d["share_sites_off_10pct"]),
        ("context\nSD", lambda d: d["sd_contexts"]),
    ]
    for i, (lab, fn) in enumerate(metrics):
        for k, (kind, col) in enumerate([("line", rs.INK), ("saturating", rs.BLUE)]):
            d = summ["v4.1.3"] if kind == "line" else summ["v4.1.3"]["saturating"]
            val = fn(d)
            ax[2].bar(
                i + (k - 0.5) * 0.4,
                val,
                width=0.38,
                color=col,
                label=(
                    ("straight line" if kind == "line" else "saturating curve")
                    if i == 0
                    else None
                ),
            )
            ax[2].text(
                i + (k - 0.5) * 0.4,
                val + 0.008,
                f"{val:.2f}",
                ha="center",
                va="bottom",
                fontsize=10,
            )
    ax[2].set_xticks(range(len(metrics)))
    ax[2].set_xticklabels([m[0] for m in metrics], fontsize=11)
    ax[2].set_ylim(0, 0.62)
    ax[2].set_ylabel("v4.1.3 synonymous sites")
    ax[2].legend(loc="upper left", fontsize=11)
    rs.panel(ax[2], "c", "Same sites, same groups")
    rs.finish(ax[2])
    fig.tight_layout(w_pad=2.0)
    rs.save(fig, FIG / "fig13_saturating.png")


def summarize_short(g: pd.DataFrame, tot: float) -> dict:
    """Summarize the numbers the report quotes for the saturating curve."""
    bins = [window(g, tot, lo, hi) for lo, hi in zip(BINS[:-1], BINS[1:])]
    low, high = bins[0], window(g, tot, 0.95, 1.0)
    out = {
        "total_oe": tot,
        "bins": dict(zip(BIN_LABELS, bins)),
        "D_minus_mu": {"D": 1 - low["rel"], "lo": 1 - low["hi"], "hi": 1 - low["lo"]},
        "D_plus_mu": {"D": 1 - high["rel"], "lo": 1 - high["hi"], "hi": 1 - high["lo"]},
        "sd_contexts": float(np.sqrt(np.average((g.rel - 1) ** 2, weights=g.exp))),
        "share_sites_off_10pct": float(
            g.pos[(g.rel - 1).abs() > 0.1].sum() / g.pos.sum()
        ),
        "continuous": continuous(g, tot),
        "classes": {
            c: float(g[g.mtype == c].obs.sum() / g[g.mtype == c].exp.sum() / tot)
            for c in CLASSES
        },
        "cpg_max_pred": float(g[g.cpg].pred.max()),
    }
    return out


CUM_XMIN = 0.1
"""Smallest share of sites (in %) shown on the cumulative figures' log axis."""


def context_label_expr(g: pd.DataFrame) -> pd.Series:
    """Label each context as 5'[ref>alt]3', e.g. C[A>T]A.

    CpG sites also get their methylation level, e.g. A[C>T]G m2.
    """
    lab = g.context.str[0] + "[" + g.ref + ">" + g.alt + "]" + g.context.str[2]
    return lab + np.where(g.cpg, " m" + g.methylation_level.astype(str), "")


def context_colours(g: pd.DataFrame) -> dict:
    """Give each context a shade of its substitution type's colour, alternating along mu."""
    shades = [0.0, 0.45, -0.35, 0.65, -0.55, 0.25, -0.15]
    out, seen = {}, {}
    for _, r in g.iterrows():
        k = seen.get(r.subst, 0)
        seen[r.subst] = k + 1
        base = np.array(to_rgb(SUBST_C[r.subst]))
        t = shades[k % len(shades)]
        c = base + (1 - base) * t if t > 0 else base * (1 + t)
        out[r.lab] = tuple(np.clip(c, 0, 1))
    return out


def cumulative_segments(g: pd.DataFrame, tot: float, n: int = 40) -> list:
    """Cumulative O/E of the first q of sites, sampled inside each context, one segment each."""
    segs, o0, e0 = [], 0.0, 0.0
    for _, r in g.iterrows():
        f = np.linspace(0, 1, n)
        q = r.q_lo + f * (r.q_hi - r.q_lo)
        e = e0 + f * r.exp
        y = np.where(e > 0, (o0 + f * r.obs) / np.where(e > 0, e, 1) / tot, np.nan)
        segs.append((q, y, r))
        o0 += r.obs
        e0 += r.exp
    return segs


SHARE_CMAP = LinearSegmentedColormap.from_list(
    "share", ["#dcdcd8", "#898781", "#0b0b0b"]
)
SHARE_CMAP.set_under("#dcdcd8")
SHARE_CMAP.set_bad("white")


def context_share_heatmap(bx: plt.Axes, g: pd.DataFrame, log: bool) -> None:
    """Fig. 8b: share of the first q% of sites from each context, one row per context.

    Rows are grouped by substitution type (in SUBST order, labels in its colour) and
    ordered by mu within each type; a context's row is blank until it enters the ranking.
    """
    edges = np.geomspace(CUM_XMIN / 100, 1, 401) if log else np.linspace(0, 1, 501)
    mid = np.sqrt(edges[:-1] * edges[1:]) if log else (edges[:-1] + edges[1:]) / 2
    frac = np.clip(
        (np.minimum(g.q_hi.values[:, None], mid[None, :]) - g.q_lo.values[:, None])
        / (g.q_hi - g.q_lo).values[:, None],
        0,
        1,
    )
    w = frac * g.pos.values[:, None]
    share = w / w.sum(axis=0, keepdims=True)
    order = sorted(range(len(g)), key=lambda i: (SUBST.index(g.subst.iloc[i]), i))
    mesh = bx.pcolormesh(
        edges * 100,
        np.arange(len(g) + 1),
        np.ma.masked_equal(share[order], 0),
        cmap=SHARE_CMAP,
        norm=LogNorm(1e-3, 1),
        shading="flat",
    )
    bx.set_ylim(len(g), 0)
    bx.set_yticks(np.arange(len(g)) + 0.5)
    bx.set_yticklabels(g.lab.iloc[order], fontsize=10)
    for t, i in zip(bx.get_yticklabels(), order):
        t.set_color(SUBST_C[g.subst.iloc[i]])
    bx.tick_params(axis="y", length=0, pad=4)
    types = g.subst.iloc[order].values
    for s in SUBST:
        rows = np.flatnonzero(types == s)
        if rows[0] > 0:
            bx.axhline(rows[0], color="white", lw=3)
        bx.text(
            1.01,
            (rows[0] + rows[-1] + 1) / 2,
            s,
            transform=bx.get_yaxis_transform(),
            color=SUBST_C[s],
            fontsize=14,
            fontweight="bold",
            va="center",
            ha="left",
        )
    cax = bx.inset_axes([0.12, 0.05, 0.3, 0.012])
    cb = bx.figure.colorbar(mesh, cax=cax, orientation="horizontal", extend="min")
    cb.set_ticks([1e-3, 1e-2, 1e-1, 1])
    cb.set_ticklabels(["0.1%", "1%", "10%", "100%"])
    cb.ax.tick_params(labelsize=12)
    cb.outline.set_visible(False)
    cax.set_title(
        "share of the first q% from this context\n(blank: not reached yet)",
        fontsize=12,
        loc="left",
    )


def cumulative_oe_panel(
    ax: plt.Axes,
    g: pd.DataFrame,
    tot: float,
    gs: pd.DataFrame,
    tots: float,
    colour: callable,
    log: bool,
) -> None:
    """Figs. 7a and 8a: cumulative O/E under the lines (coloured) and the curves (dashed)."""
    xmin = CUM_XMIN if log else 0.0
    k = 0
    for q, y, r in cumulative_segments(g, tot):
        keep = q * 100 >= xmin
        ax.plot(
            q[keep] * 100,
            y[keep],
            color=colour(r),
            lw=4,
            solid_capstyle="butt",
            zorder=3,
        )
        if log and r.q_lo < 0.05 and r.q_hi - r.q_lo > 0.003:
            xm = 100 * np.sqrt(max(r.q_lo, xmin / 100) * r.q_hi)
            if r.q_hi > 0.05:
                xm = 5.4
            ax.text(
                xm,
                y[-1] - (0.03 if k % 2 == 0 else 0.10),
                r.lab,
                rotation=90,
                ha="center",
                va="top",
                fontsize=10,
                color=SUBST_C[r.subst],
            )
            k += 1
    qs, ys = zip(*[(q, y) for q, y, _ in cumulative_segments(gs, tots)])
    qs, ys = np.concatenate(qs) * 100, np.concatenate(ys)
    keep = qs >= xmin
    ax.plot(qs[keep], ys[keep], color=rs.INK, lw=2, ls="--", zorder=4)
    ax.axhline(1, color=rs.MUTED, lw=1.5, ls=":")
    ax.axvline(5, color=rs.ORANGE, lw=2)
    t5 = window(g, tot, 0, 0.05)["rel"]
    t5s = window(gs, tots, 0, 0.05)["rel"]
    ax.text(
        5.9 if log else 6.5,
        0.64,
        f"Genetics Gym cutoff (5%): O/E {t5:.2f} with "
        f"straight\nlines, {t5s:.2f} with saturating curves (dashed)",
        color=rs.ORANGE,
        fontsize=12,
        va="bottom",
    )
    if log:
        ax.text(0.11, 0.965, "saturating curves", fontsize=12, color=rs.INK, va="top")
        ax.text(
            0.11,
            0.80,
            "straight lines (released model)",
            fontsize=12,
            color=rs.INK,
            va="bottom",
        )
    else:
        ax.text(25, 1.02, "saturating curves", fontsize=12, color=rs.INK, va="bottom")
        ax.text(
            25,
            0.88,
            "straight lines (released model)",
            fontsize=12,
            color=rs.INK,
            va="top",
        )
    if log:
        ax.set_xscale("log")
    ax.set_xlim(xmin, 100)
    ax.set_ylim(0.6, 1.1)
    ax.set_ylabel("O/E of the first q% of sites\n(relative to all; D(−μ) = 1 − this)")
    rs.panel(
        ax,
        "a",
        "Cumulative O/E as sites are added, least mutable first " "(v4.1.3 synonymous)",
    )
    rs.finish(ax)


def fig_cumulative(raw: dict, coefs: dict, sat: dict, by: str, xscale: str) -> dict:
    """Figs. 7 and 8: cumulative O/E of the least mutable sites, and what they are made of.

    ``by`` is ``"substitution"`` (Fig. 7: colours by substitution type) or ``"context"``
    (Fig. 8: one shade per context, within its substitution type's colour). ``xscale``
    is ``"linear"`` (the whole range) or ``"log"`` (spreads out the least mutable sites);
    the report shows Fig. 7 with both and Fig. 8 with the log x only.
    """
    log = xscale == "log"
    g, tot = prepare(raw["v4.1.3"], coefs["v4.1.3"])
    gs, tots = prepare(raw["v4.1.3"], sat["v4.1.3"], saturating=True)
    for d in (g, gs):
        d["subst"] = np.where(d.cpg, "CpG C>T", d.ref + ">" + d.alt)
        d["lab"] = context_label_expr(d)
    cc = context_colours(g)
    colour = (lambda r: cc[r.lab]) if by == "context" else (lambda r: SUBST_C[r.subst])

    fig, (ax, bx) = plt.subplots(
        2,
        1,
        figsize=(13, 26) if by == "context" else (13, 10),
        sharex=True,
        gridspec_kw={"height_ratios": [6, 17.5] if by == "context" else [1.6, 1]},
    )
    cumulative_oe_panel(ax, g, tot, gs, tots, colour, log)

    qgrid = np.geomspace(CUM_XMIN / 100, 1, 300) if log else np.linspace(1e-4, 1, 400)
    frac = np.clip(
        (np.minimum(g.q_hi.values[:, None], qgrid[None, :]) - g.q_lo.values[:, None])
        / (g.q_hi - g.q_lo).values[:, None],
        0,
        1,
    )
    w = frac * g.pos.values[:, None]
    share = w / w.sum(axis=0, keepdims=True)
    if by == "context":
        context_share_heatmap(bx, g, log)
    else:
        bx.stackplot(
            qgrid * 100,
            [share[(g.subst == s).values].sum(axis=0) for s in SUBST],
            colors=[SUBST_C[s] for s in SUBST],
            lw=0,
        )
        bx.set_ylim(0, 1)
        bx.set_yticks([0, 0.25, 0.5, 0.75, 1])
        bx.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
        bx.set_ylabel("share of the first q%\nof possible sites")
    bx.axvline(5, color=rs.ORANGE, lw=2)
    bx.set_xlabel(
        "first q% of synonymous sites, ranked by μ (least mutable first"
        + ("; log scale)" if log else ")")
    )
    if log:
        bx.set_xticks([0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100])
        bx.set_xticklabels(
            ["0.1", "0.2", "0.5", "1", "2", "5", "10", "20", "50", "100"]
        )
    rs.panel(
        bx,
        "b",
        "What the first q% is made of"
        + (", context by context" if by == "context" else "")
        + " (the same under either model)",
    )
    rs.finish(bx, grid=None)
    title = (
        "substitution type; each shade in a is one context, and labels in b are coloured "
        "by type"
        if by == "context"
        else "substitution type of the context being added (a) or making up the share (b)"
    )
    fig.legend(
        handles=[Patch(color=SUBST_C[s], label=s) for s in SUBST],
        loc="lower center",
        ncol=7,
        fontsize=12,
        title=title,
        title_fontsize=12,
        bbox_to_anchor=(0.5, -0.01),
    )
    fig.tight_layout(
        h_pad=2.0, rect=(0, 0.035, 0.93, 1) if by == "context" else (0, 0.08, 1, 1)
    )
    num = 8 if by == "context" else 7
    rs.save(fig, FIG / f"fig{num}_cumulative_{by}_{xscale}.png")
    sh5 = w[:, np.searchsorted(qgrid, 0.05)]
    top = np.argsort(-sh5)
    return {
        "contexts_in_first_5pct": int((g.q_lo < 0.05).sum()),
        "top_context": g.lab.iloc[top[0]],
        "top_context_share": float(sh5[top[0]] / sh5.sum()),
        "top_two_share": float(sh5[top[:2]].sum() / sh5.sum()),
        "first_context_alone_up_to_pct": float(100 * g.q_hi.iloc[0]),
    }


METH_GREY = {0: "#b9b9b4", 1: "#7b7b76", 2: "#262626"}
"""Greys for CpG transitions by methylation level in Fig. 9 (METH_C's greens clash with A>C)."""
METH_NAME = {0: "m0 (unmethylated)", 1: "m1", 2: "m2 (most methylated)"}
INTERVAL_ZOOM = (97.0, 100.0)
"""Range of the ranking, in %, shown on Fig. 9c's linear axis."""


def fig_context_intervals(raw: dict, coefs: dict, sat: dict) -> dict:
    """Fig. 9: where each context sits in the ranking by mu, CpG transitions by methylation.

    a: as Fig. 8a, coloured by substitution type, with CpG transitions in greys by
    methylation level. b: each context as a bar over the stretch of the ranking it
    occupies (log x), grouped by substitution type and ordered by mu within each. c: the
    last 3% of the ranking on a linear x, where the CpG transitions sit.
    """
    g, tot = prepare(raw["v4.1.3"], coefs["v4.1.3"])
    gs, tots = prepare(raw["v4.1.3"], sat["v4.1.3"], saturating=True)
    for d in (g, gs):
        d["subst"] = np.where(d.cpg, "CpG C>T", d.ref + ">" + d.alt)
        d["lab"] = context_label_expr(d)

    def colour(r: pd.Series) -> str:
        return METH_GREY[r.methylation_level] if r.cpg else SUBST_C[r.subst]

    order = sorted(range(len(g)), key=lambda i: (SUBST.index(g.subst.iloc[i]), i))
    n = len(g)
    fig = plt.figure(figsize=(15, 24))
    grid = GridSpec(
        2,
        2,
        figure=fig,
        width_ratios=[4.4, 1.25],
        height_ratios=[6, 16],
        wspace=0.12,
        hspace=0.09,
    )
    ax = fig.add_subplot(grid[0, 0])
    bx = fig.add_subplot(grid[1, 0], sharex=ax)
    bz = fig.add_subplot(grid[1, 1], sharey=bx)
    key = fig.add_subplot(grid[0, 1])
    key.axis("off")

    cumulative_oe_panel(ax, g, tot, gs, tots, colour, True)
    plt.setp(ax.get_xticklabels(), visible=False)

    for axis, lo_lim in ((bx, CUM_XMIN / 100), (bz, INTERVAL_ZOOM[0] / 100)):
        for row, i in enumerate(order):
            r = g.iloc[i]
            if r.q_hi <= lo_lim:
                continue
            lo = max(r.q_lo, lo_lim)
            axis.barh(
                row + 0.5,
                (r.q_hi - lo) * 100,
                left=lo * 100,
                height=0.75,
                color=colour(r),
                lw=0,
                zorder=3,
            )
            axis.plot(
                [lo_lim * 100, lo * 100],
                [row + 0.5] * 2,
                color="#ecece9",
                lw=0.8,
                zorder=1,
            )
    types = g.subst.iloc[order].values
    for s in SUBST:
        rows = np.flatnonzero(types == s)
        for axis in (bx, bz):
            if rows[0] > 0:
                axis.axhline(rows[0], color=rs.MUTED, lw=0.8, zorder=2)
        bz.text(
            1.04,
            (rows[0] + rows[-1] + 1) / 2,
            s,
            transform=bz.get_yaxis_transform(),
            color=SUBST_C[s],
            fontsize=14,
            fontweight="bold",
            va="center",
            ha="left",
        )
    bx.set_ylim(n, 0)
    bx.set_yticks(np.arange(n) + 0.5)
    bx.set_yticklabels(g.lab.iloc[order], fontsize=10)
    for t, i in zip(bx.get_yticklabels(), order):
        r = g.iloc[i]
        if r.cpg:
            t.set_color(
                METH_GREY[r.methylation_level] if r.methylation_level else "#8f8f8a"
            )
        else:
            t.set_color(SUBST_C[r.subst])
    plt.setp(bz.get_yticklabels(), visible=False)
    for axis in (bx, bz):
        axis.axvline(5, color=rs.ORANGE, lw=2)
        rs.finish(axis, grid=None)
        axis.grid(axis="x", color="#e6e6e3", lw=0.8, zorder=0)
        axis.tick_params(axis="y", length=0, pad=4)
    bx.set_xscale("log")
    bx.set_xlim(CUM_XMIN, 100)
    bx.set_xticks([0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100])
    bx.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5", "10", "20", "50", "100"])
    bx.set_xlabel(
        "first q% of synonymous sites, ranked by μ (least mutable first; log scale)"
    )
    bx.axvspan(*INTERVAL_ZOOM, color="#d9d9d5", zorder=0)
    rs.panel(bx, "b", "Where each context sits in the ranking")
    bz.set_xlim(*INTERVAL_ZOOM)
    bz.set_xticks([97, 98, 99, 100])
    bz.set_xlabel("last 3%, linear scale")
    rs.panel(bz, "c", "Zoom: the last 3%")
    handles = [Patch(color=SUBST_C[s], label=s) for s in SUBST[:-1]]
    handles += [
        Patch(color=METH_GREY[m], label=f"CpG C>T {METH_NAME[m]}") for m in (0, 1, 2)
    ]
    key.legend(
        handles=handles,
        loc="center left",
        fontsize=12,
        frameon=False,
        title="substitution type;\nCpG transitions by\nmethylation level",
        title_fontsize=12,
        alignment="left",
    )
    fig.subplots_adjust(left=0.1, right=0.9, top=0.97, bottom=0.04)
    rs.save(fig, FIG / "fig9_context_intervals.png")

    cpg = g[g.cpg]
    out = {
        "most_mutable_non_cpg_mu": float(g[~g.cpg].mu.max()),
        "least_mutable_cpg_transition_mu": float(cpg.mu.min()),
    }
    for m in (0, 1, 2):
        d = cpg[cpg.methylation_level == m]
        out[f"m{m}_pct_of_ranking"] = [100 * d.q_lo.min(), 100 * d.q_hi.max()]
    tv = g[(g.context.str[1:] == "CG") & (g.ref == "C") & ~g.cpg]
    out["cpg_transversions"] = {
        "n": len(tv),
        "pct_of_ranking": [100 * tv.q_lo.min(), 100 * tv.q_hi.max()],
    }
    return out


MU_KEY = ["context", "ref", "alt", "methylation_level"]
MIS_C = "#d81b60"
"""Colour for missense in Fig. 12 (synonymous is grey there)."""


def load_cells_v413(annotation: str) -> pd.DataFrame:
    """Per-context sums of v4.1.3 high-coverage autosomal (and PAR) sites of one annotation.

    From ``export_cells_by_csq.py``: MANE Select sites, the calibration counts the
    plateau model is trained on, and ``apply_model == "high"`` for high coverage.
    """
    df = pd.read_csv(
        DATA / "cells_by_csq_v4.1.3.tsv.bgz",
        sep="\t",
        compression="gzip",
        keep_default_na=False,
        na_values=["NA"],
    )
    h = df[
        (df.annotation == annotation)
        & (df.genomic_region == "autosome_or_par")
        & (df.apply_model == "high")
    ]
    g = (
        h.groupby(MU_KEY)
        .agg(
            obs=("observed", "sum"),
            pos=("possible", "sum"),
            mu=("mu_snp", "first"),
            cpg=("cpg", "first"),
        )
        .reset_index()
    )
    g["cpg"] = g.cpg.astype(str).str.lower().eq("true")
    transition = (g.ref + g.alt).isin(["AG", "CT"])
    g["mtype"] = np.where(
        g.cpg, "CpG", np.where(transition, "non-CpG transition", "transversion")
    )
    return g


def fig_missense(coefs: dict, sat: dict) -> dict:
    """Fig. 12: missense O/E along the ranking by mu, and how much of it is selection.

    a: cumulative O/E of the least mutable missense sites under the released lines, the
    saturating curves, and expected counts taken from synonymous sites of the same
    context (which removes any calibration error by context, leaving selection), with
    synonymous for reference. b: missense O/E relative to synonymous O/E in the same
    context, which needs no model. Synonymous sites come from the same export as missense
    (counted per transcript, like missense); they match the training set to within 0.1%.
    """
    syn = load_cells_v413("synonymous_variant")
    syn_share = syn.set_index(MU_KEY).eval("obs / pos")
    mis = load_cells_v413("missense_variant")
    versions = {}
    versions["lines"] = prepare(mis, coefs["v4.1.3"])
    versions["curves"] = prepare(mis, sat["v4.1.3"], saturating=True)
    # Expected from synonymous sites of the same context. A few contexts have no
    # observed synonymous sites; they keep their place in the ranking but add nothing.
    g = versions["lines"][0].copy()
    share = g.set_index(MU_KEY).index.map(syn_share).values.astype(float)
    has_syn = np.nan_to_num(share) > 0
    g["exp"] = np.where(has_syn, g.pos * np.nan_to_num(share), 0.0)
    g["obs"] = np.where(has_syn, g.obs, 0)
    g["a"] = 0.0
    tot = g.obs.sum() / g.exp.sum()
    g["rel"] = np.where(has_syn, g.obs / np.where(has_syn, g.exp, 1) / tot, np.nan)
    versions["per_context"] = (g, tot)
    no_syn = versions["lines"][0][~has_syn]
    syn_versions = {
        "lines": prepare(syn, coefs["v4.1.3"]),
        "curves": prepare(syn, sat["v4.1.3"], saturating=True),
    }

    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(17, 7.5), gridspec_kw={"width_ratios": [1.25, 1]}
    )
    styles = [
        (syn_versions["lines"], rs.MUTED, "-", 2.0, "synonymous, released lines"),
        (syn_versions["curves"], rs.MUTED, "--", 2.0, "synonymous, saturating curves"),
        (versions["lines"], MIS_C, "-", 3.2, "missense, released lines"),
        (versions["curves"], MIS_C, "--", 3.2, "missense, saturating curves"),
        (
            versions["per_context"],
            rs.INK,
            ":",
            3.2,
            "missense, expected from synonymous\nsites of the same context (selection only)",
        ),
    ]
    for (gg, tt), col, ls, lw, lab in styles:
        qs, ys = zip(*[(q, y) for q, y, _ in cumulative_segments(gg, tt)])
        qs, ys = np.concatenate(qs) * 100, np.concatenate(ys)
        keep = qs >= CUM_XMIN
        ax.plot(qs[keep], ys[keep], color=col, ls=ls, lw=lw, label=lab)
    ax.axhline(1, color=rs.MUTED, lw=1.5, ls=":")
    ax.axvline(5, color=rs.ORANGE, lw=2)
    ax.text(
        5.5, 1.09, "Genetics Gym cutoff (5%)", color=rs.ORANGE, fontsize=12, va="top"
    )
    ax.set_xscale("log")
    ax.set_xlim(CUM_XMIN, 100)
    ax.set_ylim(0.6, 1.1)
    ax.set_xticks([0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100])
    ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5", "10", "20", "50", "100"])
    ax.set_xlabel("first q% of sites, ranked by μ (least mutable first; log scale)")
    ax.set_ylabel("O/E of the first q% of sites\n(relative to all; D(−μ) = 1 − this)")
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.14),
        ncol=2,
        fontsize=12,
        frameon=False,
    )
    rs.panel(ax, "a", "Cumulative O/E, least mutable first (v4.1.3)")
    rs.finish(ax)

    m = versions["lines"][0][has_syn].merge(
        syn[MU_KEY + ["obs", "pos"]], on=MU_KEY, suffixes=("", "_syn")
    )
    m["e"] = m.pos * m.obs_syn / m.pos_syn
    m["subst"] = np.where(m.cpg, "CpG C>T", m.ref + ">" + m.alt)
    big = m.obs.sum() / m.e.sum()
    types = {}
    for k, st in enumerate(SUBST):
        d = m[m.subst == st].sort_values("mu")
        r, lo, hi = poisson_rel(d.obs.sum(), d.e.sum(), big)
        types[st] = {"rel": r, "lo": lo, "hi": hi, "n_contexts": int(len(d))}
        xs = k + np.linspace(-0.3, 0.3, len(d)) if len(d) > 1 else np.array([k])
        rel = d.obs / d.e / big
        bx.scatter(
            xs,
            rel,
            s=15 + 400 * d.pos / m.pos.max(),
            color=SUBST_C[st],
            alpha=0.85,
            edgecolor="white",
            lw=0.8,
            zorder=3,
        )
        bx.hlines(r, k - 0.38, k + 0.38, color=rs.INK, lw=2.5, zorder=4)
        bx.text(k, 1.335, f"{r:.2f}", ha="center", va="top", fontsize=12, color=rs.INK)
    bx.axhline(1, color=rs.MUTED, lw=1.5, ls=":")
    bx.set_xticks(range(len(SUBST)))
    bx.set_xticklabels(SUBST, fontsize=12)
    for t, st in zip(bx.get_xticklabels(), SUBST):
        t.set_color(SUBST_C[st])
    bx.set_ylim(0.7, 1.35)
    bx.set_ylabel(
        "missense O/E ÷ synonymous O/E\nin the same context (relative to all)"
    )
    rs.panel(bx, "b", "Missense against synonymous, no model needed")
    rs.finish(bx)
    fig.tight_layout(w_pad=3)
    rs.save(fig, FIG / "fig12_missense.png")

    out = {
        "n_missense_sites": int(mis.pos.sum()),
        "n_missense_observed": int(mis.obs.sum()),
        "contexts_without_synonymous": no_syn.assign(
            lab=context_label_expr(no_syn)
        ).lab.tolist(),
        "share_of_sites_without_synonymous": float(no_syn.pos.sum() / mis.pos.sum()),
        "by_type_relative_to_synonymous": types,
        "context_range_relative_to_synonymous": [
            float((m.obs / m.e / big).min()),
            float((m.obs / m.e / big).max()),
        ],
    }
    for name, (gg, tt) in list(versions.items()) + [
        ("synonymous_" + k, v) for k, v in syn_versions.items()
    ]:
        out[name] = {
            f"first_{c}pct": window(gg, tt, 0, c / 100)["rel"]
            for c in (1, 5, 10, 20, 50)
        }
        out[name]["last_5pct"] = window(gg, tt, 0.95, 1.0)["rel"]
    return out


def main() -> None:
    """Make every figure and write numbers.json."""
    FIG.mkdir(exist_ok=True)
    raw, res, coefs, sat, summ = {}, {}, {}, {}, {}
    raw["v2.1.1"], coefs["v2.1.1"] = load_v2()
    for v in ("v4.1.1", "v4.1.3"):
        raw[v], coefs[v] = load_v4(v)
    for v in VERSIONS:
        res[v] = prepare(raw[v], coefs[v])
        summ[v] = summarize(v, *res[v], coefs[v])
        sat[v] = {c: fit_saturating(raw[v][raw[v].cpg == c]) for c in (False, True)}
        summ[v]["saturating"] = summarize_short(
            *prepare(raw[v], sat[v], saturating=True)
        )
        summ[v]["saturating"]["coefs"] = {str(k): x for k, x in sat[v].items()}
        one = fit_saturating(raw[v])
        g1, t1 = prepare(raw[v], {False: one, True: one}, saturating=True)
        summ[v]["one_curve"] = summarize_short(g1, t1)
        summ[v]["one_curve"]["coefs"] = one
        summ[v]["one_curve"]["cpg_by_methylation"] = {
            int(m): float(x.obs.sum() / x.exp.sum() / t1)
            for m, x in g1[g1.cpg].groupby("methylation_level")
        }
        print(
            f"  {v} saturating: D(-mu) {summ[v]['saturating']['D_minus_mu']['D']:.3f}"
        )
    j = pd.read_csv(DATA / "jeremy_note_numbers.tsv", sep="\t")
    fig_abstract(summ, j)
    fig_jeremy(j)
    fig_contexts(res)
    fig_summary(summ, j)
    summ["curves"] = fig_plateau(res, coefs, sat, summ)
    summ["methods"] = fig_methods(j)
    fig_cpg(res, coefs, sat, summ)
    fig_continuous(summ)
    fig_saturating(summ)
    summ["calibration"] = fig_calibration(raw, coefs, sat)
    summ["cumulative"] = fig_cumulative(raw, coefs, sat, "substitution", "log")
    fig_cumulative(raw, coefs, sat, "substitution", "linear")
    fig_cumulative(raw, coefs, sat, "context", "log")
    summ["methylation_ranking"] = fig_context_intervals(raw, coefs, sat)
    summ["missense"] = fig_missense(coefs, sat)
    (FIG / "numbers.json").write_text(json.dumps(summ, indent=1, default=float) + "\n")
    print("wrote", FIG / "numbers.json")


if __name__ == "__main__":
    main()
