"""Figs. 15 and 16: gene-level O/E under the lines and the curves, and the spread within contexts.

Reads ``data/cells_by_transcript_v4.1.3.parquet`` (from ``export_cells_by_transcript.py``)
and ``data/release_v4.1.3_mane.tsv.bgz`` (the MANE Select rows of the v4.1.3 release:
flags, chromosome and released counts, to check the export), and writes
``figures/fig15_gene_level.png``, ``figures/fig16_variance.png`` and
``figures/numbers_gene_level.json``. It also runs the split-half replication and the
held-out model comparison in the report. Run from this folder.
"""

import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "scripts"))
import analysis as A  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import report_style as rs  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.stats import gamma  # noqa: E402

CSQ = {"syn": "synonymous", "mis": "missense", "lof": "pLoF (HC)"}
rng = np.random.default_rng(1)

rel = pd.read_csv(A.DATA / "release_v4.1.3_mane.tsv.bgz", sep="\t", compression="gzip")
rel["tx"] = rel.transcript.str.split(".").str[0]
cells = pd.read_csv(
    A.DATA / "cells_by_csq_v4.1.3.tsv.bgz",
    sep="\t",
    compression="gzip",
    keep_default_na=False,
    na_values=["NA"],
)
mu_of = cells.groupby(A.MU_KEY).mu_snp.first()
df = pd.read_parquet(A.DATA / "cells_by_transcript_v4.1.3.parquet")
for c in ("transcript", "csq", "context", "ref", "alt"):
    df[c] = df[c].astype(str)
df["mu_snp"] = df.set_index(A.MU_KEY).index.map(mu_of).values
df["gene"] = df.transcript.str.split(".").str[0].map(rel.set_index("tx").gene)
raw, coefs = A.load_v4("v4.1.3")
sat = {k: A.fit_saturating(raw[raw.cpg == k]) for k in (False, True)}
a = df.cpg.map(lambda c: coefs[c][0])
b = df.cpg.map(lambda c: coefs[c][1])
sa = df.cpg.map(lambda c: sat[c][0])
sb = df.cpg.map(lambda c: sat[c][1])
df["r"] = (1 - np.exp(-(sa + sb * df.mu_snp * 1e8))) / (a + b * df.mu_snp)
df["exp_sat"] = df.expected * df.r
df["subst"] = np.where(df.cpg, "CpG C>T", df.ref + ">" + df.alt)
df["lab"] = A.context_label_expr(df)
summary = {}

# ---------------------------------------------------------------- gene level, all coverage
genes = (
    df.groupby(["transcript", "csq"])
    .agg(
        gene=("gene", "first"),
        obs=("observed", "sum"),
        exp_lin=("expected", "sum"),
        exp_sat=("exp_sat", "sum"),
    )
    .reset_index()
)
for m in ("lin", "sat"):
    genes[f"oe_{m}"] = genes.obs / genes[f"exp_{m}"]
    genes[f"up_{m}"] = gamma.ppf(0.95, genes.obs + 1, scale=1 / genes[f"exp_{m}"])
genes["ratio"] = genes.exp_sat / genes.exp_lin

genes["tx"] = genes.transcript.str.split(".").str[0]
chk = genes[genes.csq == "lof"].merge(rel, on="tx", suffixes=("", "_rel"))
summary["validation_lof"] = {
    "n": len(chk),
    "obs_equal": float((chk.obs == chk["lof.obs"]).mean()),
    "exp_max_rel_diff": float((chk.exp_lin / chk["lof.exp"] - 1).abs().max()),
    "upper_max_abs_diff": float((chk.up_lin - chk["lof.oe_ci.upper"]).abs().max()),
}
for c in ("syn", "mis"):
    k = genes[genes.csq == c].merge(rel.drop(columns="gene"), on="tx")
    summary[f"validation_{c}"] = {
        "n": len(k),
        "obs_equal": float((k.obs == k[f"{c}.obs"]).mean()),
        "exp_max_rel_diff": float((k.exp_lin / k[f"{c}.exp"] - 1).abs().max()),
        "n_exp_rel_diff_gt_1e-3": int(
            ((k.exp_lin / k[f"{c}.exp"] - 1).abs() > 1e-3).sum()
        ),
        "genes_exp_rel_diff_gt_1e-3": k[
            (k.exp_lin / k[f"{c}.exp"] - 1).abs() > 1e-3
        ].gene.tolist(),
    }
flags = rel.set_index("tx").constraint_flags.fillna("")
genes["flagged"] = genes.tx.map(flags).fillna("missing").ne("")
print(json.dumps(summary, indent=1))

# Counts on the gene-level change
gl = {}
for c in CSQ:
    g = genes[(genes.csq == c) & ~genes.flagged & (genes.exp_lin >= 10)]
    q = g.ratio.quantile([0.01, 0.5, 0.99])
    gl[c] = {
        "n_genes": len(g),
        "ratio_p01_p50_p99": [float(x) for x in q],
        "oe_change_p01_p99": [
            float(x)
            for x in (1 / g.ratio / (g.exp_sat.sum() / g.exp_lin.sum())).quantile(
                [0.01, 0.99]
            )
        ],
    }
lof = genes[(genes.csq == "lof") & ~genes.flagged].copy()
lof["dec_lin"] = pd.qcut(lof.up_lin.rank(method="first"), 10, labels=False)
lof["dec_sat"] = pd.qcut(lof.up_sat.rank(method="first"), 10, labels=False)
gl["lof"].update(
    {
        "n_unflagged": len(lof),
        "loeuf_lt_0.6_lines": int((lof.up_lin < 0.6).sum()),
        "loeuf_lt_0.6_curves": int((lof.up_sat < 0.6).sum()),
        "enter_lt_0.6": int(((lof.up_sat < 0.6) & (lof.up_lin >= 0.6)).sum()),
        "leave_lt_0.6": int(((lof.up_sat >= 0.6) & (lof.up_lin < 0.6)).sum()),
        "decile_changed": int((lof.dec_lin != lof.dec_sat).sum()),
        "decile_changed_by_2plus": int(((lof.dec_lin - lof.dec_sat).abs() >= 2).sum()),
        "rank_spearman": float(lof.up_lin.rank().corr(lof.up_sat.rank())),
    }
)
summary["gene_level"] = gl
# Which genes move most, and why: their share of expected in contexts the
# curve lowers most
mix = (
    df[df.csq == "lof"]
    .groupby(["transcript"])[["expected", "r", "cpg"]]
    .apply(
        lambda d: pd.Series(
            {
                "share_low_mu": d.expected[d.r < 0.9].sum() / d.expected.sum(),
                "share_cpg": d.expected[d.cpg].sum() / d.expected.sum(),
            }
        )
    )
    .reset_index()
)
lof = lof.merge(mix, on="transcript")
big = lof[lof.exp_lin >= 10].assign(change=lambda d: d.up_sat / d.up_lin)
cols = [
    "gene",
    "obs",
    "exp_lin",
    "exp_sat",
    "up_lin",
    "up_sat",
    "change",
    "share_low_mu",
    "share_cpg",
]
top_up = big.sort_values("change", ascending=False).head(12)[cols]
top_down = big.sort_values("change").head(12)[cols]
cross = lof[(lof.up_lin < 0.6) != (lof.up_sat < 0.6)].sort_values("up_lin")[
    cols[:-3] + ["share_low_mu", "share_cpg"]
]
# v4.1.3 is not released, so per-gene values are printed, not saved; only
# summaries are kept.
print(top_up.round(3).to_string(), top_down.round(3).to_string(), sep="\n")
summary["lof_most_moved"] = {
    "loeuf_change_range": [float(big.change.min()), float(big.change.max())],
    "share_low_mu_range_12_most_down": [
        float(top_down.share_low_mu.min()),
        float(top_down.share_low_mu.max()),
    ],
    "share_low_mu_range_12_most_up": [
        float(top_up.share_low_mu.min()),
        float(top_up.share_low_mu.max()),
    ],
    "crossing_0.6_n": len(cross),
    "crossing_0.6_loeuf_lines_range": [
        float(cross.up_lin.min()),
        float(cross.up_lin.max()),
    ],
}

# ------------------------------------------------------------- figure: gene-level lines vs curves
fig, axes = plt.subplots(2, 3, figsize=(19, 12.5))
for j, c in enumerate(CSQ):
    g = genes[(genes.csq == c) & ~genes.flagged & (genes.exp_lin >= 10)]
    for i, (m, lab, lim) in enumerate(
        (("oe", "O/E", 2.0), ("up", "O/E upper 95% CI", 2.2))
    ):
        ax = axes[i, j]
        x, y = g[f"{m}_lin"], g[f"{m}_sat"]
        cross_k = (c == "lof") & (m == "up") & ((x < 0.6) != (y < 0.6))
        ax.scatter(
            x[~cross_k], y[~cross_k], s=5, color=rs.MUTED, alpha=0.35, lw=0, zorder=2
        )
        if np.any(cross_k):
            ax.scatter(
                x[cross_k],
                y[cross_k],
                s=16,
                color=rs.ORANGE,
                zorder=3,
                label=f"{int(cross_k.sum())} genes cross 0.6",
            )
            ax.axvline(0.6, color=rs.ORANGE, lw=1, ls=":")
            ax.axhline(0.6, color=rs.ORANGE, lw=1, ls=":")
            ax.legend(loc="lower right", frameon=False, fontsize=12)
        ax.plot([0, lim], [0, lim], color=rs.INK, lw=1, ls=":")
        ax.set_xlim(0, lim)
        ax.set_ylim(0, lim)
        ax.set_xlabel(f"{lab}, released lines")
        ax.set_ylabel(f"{lab}, saturating curves" if j == 0 else "")
        rr = y / x
        ax.text(
            0.03,
            0.97,
            f"{len(g):,} genes (unflagged, ≥ 10 expected)\n"
            f"curves ÷ lines: median {rr.median():.3f}, 1–99%: {rr.quantile(0.01):.3f}–{rr.quantile(0.99):.3f}",
            transform=ax.transAxes,
            va="top",
            fontsize=12,
            color=rs.SECONDARY,
        )
        rs.panel(ax, "abcdef"[3 * i + j], f"{CSQ[c]}: {lab}")
        rs.finish(ax, grid=None)
fig.tight_layout(h_pad=2.5, w_pad=2.5)
rs.save(fig, A.FIG / "fig15_gene_level.png")

# --------------------------------------------- figure: spread within contexts (high coverage)
hi = df[df.high]
fig, axes = plt.subplots(3, 3, figsize=(19, 17))
var_summary = {}
for j, c in enumerate(CSQ):
    d = hi[hi.csq == c]
    ctx = (
        d.groupby(A.MU_KEY)
        .agg(
            obs=("observed", "sum"),
            exp=("expected", "sum"),
            mu=("mu_snp", "first"),
            subst=("subst", "first"),
            lab=("lab", "first"),
        )
        .reset_index()
    )
    tot = ctx.obs.sum() / ctx.exp.sum()
    ctx["oe"] = ctx.obs / ctx.exp / tot
    # gene bootstrap: resample transcripts, recompute each context's relative O/E
    txs = d.transcript.unique()
    t_index = {t: i for i, t in enumerate(txs)}
    c_index = {k: i for i, k in enumerate(map(tuple, ctx[A.MU_KEY].values))}
    ti = d.transcript.map(t_index).values
    ci = np.array([c_index[k] for k in map(tuple, d[A.MU_KEY].values)])
    O = np.zeros((len(ctx), len(txs)))
    E = np.zeros((len(ctx), len(txs)))
    P = np.zeros((len(ctx), len(txs)), dtype=np.int64)
    np.add.at(O, (ci, ti), d.observed.values)
    np.add.at(E, (ci, ti), d.expected.values)
    np.add.at(P, (ci, ti), d.possible.values)
    W = rng.multinomial(len(txs), np.full(len(txs), 1 / len(txs)), size=300).T  # tx x B
    Ob, Eb = O @ W, E @ W
    rb = (Ob / Eb) / (Ob.sum(0) / Eb.sum(0))
    lo_b, hi_b = np.nanpercentile(rb, [2.5, 97.5], axis=1)
    ctx["boot_lo"], ctx["boot_hi"] = lo_b, hi_b
    s_c = O.sum(1) / P.sum(1)  # each context's share observed
    binom_sd = np.sqrt(P.sum(1) * s_c * (1 - s_c)) / ctx.obs.values * ctx.oe.values
    width_ratio = pd.Series((ctx.boot_hi - ctx.boot_lo).values / (2 * 1.96 * binom_sd))
    # per-gene spread within each context, genes with >= 5 expected there
    oe_c = (ctx.obs / ctx.exp).values  # context's own O/E (absolute)
    mu_ge = P * s_c[:, None]  # what each gene would show if it matched its context
    var_ge = mu_ge * (1 - s_c[:, None])  # binomial variance
    keep = E >= 5
    with np.errstate(divide="ignore", invalid="ignore"):
        g_oe = (O / E) / tot
    p10 = np.array(
        [
            np.nanpercentile(g_oe[k][keep[k]], 10) if keep[k].sum() >= 20 else np.nan
            for k in range(len(ctx))
        ]
    )
    p90 = np.array(
        [
            np.nanpercentile(g_oe[k][keep[k]], 90) if keep[k].sum() >= 20 else np.nan
            for k in range(len(ctx))
        ]
    )
    sim = rng.binomial(P, s_c[:, None]) / np.where(E > 0, E, np.nan) / tot
    s10 = np.array(
        [
            np.nanpercentile(sim[k][keep[k]], 10) if keep[k].sum() >= 20 else np.nan
            for k in range(len(ctx))
        ]
    )
    s90 = np.array(
        [
            np.nanpercentile(sim[k][keep[k]], 90) if keep[k].sum() >= 20 else np.nan
            for k in range(len(ctx))
        ]
    )
    # Pearson dispersion across genes within each context (1 = Poisson)
    disp = np.array(
        [
            ((O[k] - mu_ge[k]) ** 2 / np.where(var_ge[k] > 0, var_ge[k], np.nan))[
                var_ge[k] > 0
            ].sum()
            / max((var_ge[k] > 0).sum() - 1, 1)
            for k in range(len(ctx))
        ]
    )
    n_genes = keep.sum(1)
    disp = np.where(n_genes >= 20, disp, np.nan)
    ctx["disp"] = disp
    var_summary[c] = {
        "boot_over_binomial_width_median": float(np.nanmedian(width_ratio)),
        "dispersion_median": float(np.nanmedian(disp)),
        "dispersion_range": [float(np.nanmin(disp)), float(np.nanmax(disp))],
        "most_overdispersed": ctx.assign(n=n_genes)
        .sort_values("disp", ascending=False)
        .head(5)[["lab", "disp", "oe", "n"]]
        .round(2)
        .to_dict("records"),
        "contexts_shown_spread": int((n_genes >= 20).sum()),
        "dispersion_by_type_median": {
            st: float(np.nanmedian(disp[(ctx.subst == st).values])) for st in A.SUBST
        },
    }
    col = ctx.subst.map(A.SUBST_C).values
    # row 1: context O/E with gene-bootstrap intervals (thick) and Poisson (thin, black)
    ax = axes[0, j]
    for st in A.SUBST:
        k = (ctx.subst == st).values
        ax.vlines(
            ctx.mu[k],
            ctx.boot_lo[k],
            ctx.boot_hi[k],
            color=A.SUBST_C[st],
            lw=3,
            alpha=0.7,
            zorder=2,
        )
    ax.scatter(ctx.mu, ctx.oe, s=30, c=col, edgecolor="white", lw=0.6, zorder=3)
    ax.axhline(1, color=rs.MUTED, ls=":", lw=1.5)
    ax.set_xscale("log")
    ax.set_ylim(0.4, 1.6)
    ax.set_xlabel("μ")
    ax.set_ylabel(
        "context O/E (relative to all)\nwith gene-bootstrap 95% interval"
        if j == 0
        else ""
    )
    ax.text(
        0.03,
        0.97,
        f"intervals {np.nanmedian(width_ratio):.2f}× the binomial width (median)",
        transform=ax.transAxes,
        va="top",
        fontsize=12,
        color=rs.SECONDARY,
    )
    rs.panel(ax, "abc"[j], f"{CSQ[c]}: context O/E, gene bootstrap")
    rs.finish(ax, grid=None)
    # row 2: spread of per-gene O/E within each context
    ax = axes[1, j]
    dx = 1.06
    for st in A.SUBST:
        k = (ctx.subst == st).values
        ax.vlines(
            ctx.mu[k] / dx,
            p10[k],
            p90[k],
            color=A.SUBST_C[st],
            lw=3,
            alpha=0.8,
            zorder=3,
        )
        ax.vlines(
            ctx.mu[k] * dx, s10[k], s90[k], color=rs.MUTED, lw=3, alpha=0.6, zorder=2
        )
    ax.scatter(ctx.mu, ctx.oe, s=14, color=rs.INK, zorder=4)
    ax.axhline(1, color=rs.MUTED, ls=":", lw=1.5)
    ax.set_xscale("log")
    ax.set_ylim(0, 2.6)
    ax.set_xlabel("μ")
    ax.set_ylabel(
        "per-gene O/E within the context\n(10th–90th percentile)" if j == 0 else ""
    )
    ax.text(
        0.03,
        0.97,
        "coloured: genes; grey: sampling noise alone\n(genes with ≥ 5 expected in the context)",
        transform=ax.transAxes,
        va="top",
        fontsize=12,
        color=rs.SECONDARY,
    )
    rs.panel(ax, "def"[j], f"{CSQ[c]}: spread between genes")
    rs.finish(ax, grid=None)
    # row 3: dispersion
    ax = axes[2, j]
    ax.scatter(ctx.mu, ctx.disp, s=30, c=col, edgecolor="white", lw=0.6, zorder=3)
    ax.axhline(1, color=rs.MUTED, ls=":", lw=1.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(0.8, 4.2)
    ax.set_yticks([1, 1.5, 2, 3, 4])
    ax.set_yticklabels(["1", "1.5", "2", "3", "4"])
    ax.minorticks_off()
    ax.set_xlabel("μ")
    ax.set_ylabel(
        "between-gene variance ÷ binomial\n(1 = sampling noise alone)" if j == 0 else ""
    )
    ax.text(
        0.03,
        0.97,
        f"median {np.nanmedian(disp):.2f}",
        transform=ax.transAxes,
        va="top",
        fontsize=12,
        color=rs.SECONDARY,
    )
    rs.panel(ax, "ghi"[j], f"{CSQ[c]}: overdispersion by context")
    rs.finish(ax, grid=None)
fig.legend(
    handles=[Patch(color=A.SUBST_C[s], label=s) for s in A.SUBST],
    loc="lower center",
    ncol=7,
    fontsize=12,
    bbox_to_anchor=(0.5, 0.0),
)
fig.tight_layout(h_pad=2.5, w_pad=2.5, rect=(0, 0.03, 1, 1))
rs.save(fig, A.FIG / "fig16_variance.png")
summary["variance"] = var_summary

# ------------------------------------------- split-half replication and held-out model fits
chrom = rel.set_index("tx").chromosome
df["tx"] = df.transcript.str.split(".").str[0]
df["chrom"] = df.tx.map(chrom)
num = pd.to_numeric(df.chrom.str.replace("chr", ""), errors="coerce")
df["odd_chrom"] = np.where(num.notna(), num % 2 == 1, np.nan)
txs_all = df.transcript.unique()
half = dict(zip(txs_all, rng.permutation(len(txs_all)) % 2 == 0))
df["gene_half"] = df.transcript.map(half)
hi = df[df.high]


def ctx_table(d: pd.DataFrame) -> pd.DataFrame:
    """Per-context sums of high-coverage rows."""
    g = (
        d.groupby(A.MU_KEY)
        .agg(
            obs=("observed", "sum"),
            pos=("possible", "sum"),
            mu=("mu_snp", "first"),
            cpg=("cpg", "first"),
            subst=("subst", "first"),
        )
        .reset_index()
    )
    return g[g.pos > 0]


def curve(mu, cpg, par):
    """Predicted share observed under saturating curves with parameters ``par``."""
    return np.array(
        [1 - np.exp(-(par[c][0] + par[c][1] * m * 1e8)) for m, c in zip(mu, cpg)]
    )


def fit_models(tr: pd.DataFrame) -> dict:
    """Fit each model's predicted share per context on a synonymous training table."""
    out = {
        "lines (released)": lambda t: t.cpg.map(lambda c: coefs[c][0]).values
        + t.cpg.map(lambda c: coefs[c][1]).values * t.mu.values
    }
    refit = {}
    for c in (False, True):
        k = tr[tr.cpg == c]
        refit[c] = np.polyfit(k.mu, k.obs / k.pos, 1)[::-1]
    out["lines (refit)"] = lambda t: np.array(
        [refit[c][0] + refit[c][1] * m for m, c in zip(t.mu, t.cpg)]
    )
    par = {c: A.fit_saturating(tr[tr.cpg == c]) for c in (False, True)}
    out["curves"] = lambda t: curve(t.mu, t.cpg, par)
    typ = {}
    for st, k in tr.groupby("subst"):
        typ[st] = np.polyfit(k.mu, k.obs / k.pos, 1, w=np.sqrt(k.pos))[::-1]
    out["one line per type"] = lambda t: np.array(
        [typ[s][0] + typ[s][1] * m for m, s in zip(t.mu, t.subst)]
    )
    tr_c = tr.assign(p=curve(tr.mu, tr.cpg, par)).set_index(A.MU_KEY)
    for a in (0, 30, 300, 3000):
        m = (tr_c.obs + a) / (tr_c.pos * tr_c.p + a)
        out[f"per-context levels, shrunk a={a}"] = (
            lambda t, m=m: curve(t.mu, t.cpg, par)
            * t.set_index(A.MU_KEY).index.map(m).fillna(1.0).values
        )
    return out


def evaluate(te: pd.DataFrame, p: np.ndarray) -> dict:
    """Held-out metrics for predicted shares p on a test context table."""
    e = te.pos.values * p
    tot = te.obs.sum() / e.sum()
    rel_oe = te.obs.values / e / tot
    w = e / e.sum()
    es = e * tot  # level-matched
    o = te.obs.values
    dev = 2 * np.sum(
        np.where(o > 0, o * np.log(np.where(o > 0, o, 1) / es), 0) - (o - es)
    )
    g = (
        te.assign(exp=e, a=0.0, mtype="x")
        .sort_values(["mu", "context", "alt"])
        .reset_index(drop=True)
    )
    g["q_hi"] = g.pos.cumsum() / g.pos.sum()
    g["q_lo"] = g.q_hi - g.pos / g.pos.sum()
    return {
        "total_oe": float(tot),
        "context_sd": float(np.sqrt((w * (rel_oe - 1) ** 2).sum())),
        "deviance_per_context": float(dev / len(te)),
        "D_minus_mu_5pct": float(1 - A.window(g, tot, 0, 0.05)["rel"]),
    }


held = {}
rep = {}
for split in ("gene_half", "odd_chrom"):
    d_split = hi[hi[split].isin([True, False])] if split == "odd_chrom" else hi
    if d_split[split].nunique() < 2:
        continue
    res = {}
    for train_side in (True, False):
        tr = ctx_table(d_split[(d_split.csq == "syn") & (d_split[split] == train_side)])
        models = fit_models(tr)
        for c in CSQ:
            te = ctx_table(d_split[(d_split.csq == c) & (d_split[split] != train_side)])
            for name, f in models.items():
                r = evaluate(te, f(te))
                for k, v in r.items():
                    res.setdefault((c, name, k), []).append(v)
    held[split] = {
        f"{c} | {name} | {k}": float(np.mean(v)) for (c, name, k), v in res.items()
    }
    # replication of context offsets (under the full-data curves) between the two halves
    rep[split] = {}
    for c in CSQ:
        tabs = []
        for side in (True, False):
            t = ctx_table(d_split[(d_split.csq == c) & (d_split[split] == side)])
            t["e"] = t.pos * curve(t.mu, t.cpg, sat)
            t["off"] = t.obs / t.e / (t.obs.sum() / t.e.sum())
            tabs.append(t.set_index(A.MU_KEY)[["off", "e", "obs"]])
        m = tabs[0].join(tabs[1], lsuffix="_a", rsuffix="_b", how="inner")
        m = m[(m.obs_a >= 100) & (m.obs_b >= 100)]
        w = (m.e_a + m.e_b) / (m.e_a + m.e_b).sum()
        x, y = m.off_a - 1, m.off_b - 1
        cov = (w * (x - (w * x).sum()) * (y - (w * y).sum())).sum()
        corr = cov / np.sqrt(
            (w * (x - (w * x).sum()) ** 2).sum() * (w * (y - (w * y).sum()) ** 2).sum()
        )
        rep[split][c] = {
            "n_contexts": len(m),
            "weighted_corr": float(corr),
            "offset_sd": float(np.sqrt((w * ((x + y) / 2) ** 2).sum())),
            "half_difference_sd": float(np.sqrt((w * ((x - y) / 2) ** 2).sum())),
        }
summary["held_out"] = held
summary["replication"] = rep

# ------------------------- how far per-context levels would move each gene, against the curve
full_syn = ctx_table(hi[hi.csq == "syn"]).assign(p=lambda t: curve(t.mu, t.cpg, sat))
m300 = ((full_syn.obs + 300) / (full_syn.pos * full_syn.p + 300)).values
mult = pd.Series(m300, index=pd.MultiIndex.from_frame(full_syn[A.MU_KEY]))
df["m_ctx"] = df.set_index(A.MU_KEY).index.map(mult).fillna(1.0).values
df["exp_ctx"] = df.exp_sat * df.m_ctx
gg = (
    df.groupby(["transcript", "csq"])
    .agg(
        exp_lin=("expected", "sum"),
        exp_sat=("exp_sat", "sum"),
        exp_ctx=("exp_ctx", "sum"),
    )
    .reset_index()
)
gene_move = {}
for c in CSQ:
    k = gg[(gg.csq == c) & (gg.exp_lin >= 10)]
    f_curve = (k.exp_sat / k.exp_lin) / (k.exp_sat.sum() / k.exp_lin.sum())
    f_ctx = (k.exp_ctx / k.exp_sat) / (k.exp_ctx.sum() / k.exp_sat.sum())
    gene_move[c] = {
        "n_genes": len(k),
        "curve_vs_lines_sd": float(np.log(f_curve).std()),
        "per_context_vs_curves_sd": float(np.log(f_ctx).std()),
        "poisson_sd_median": float((1 / np.sqrt(k.exp_lin)).median()),
        "share_moved_gt_5pct_by_curve": float((np.abs(f_curve - 1) > 0.05).mean()),
        "share_moved_gt_5pct_by_per_context": float((np.abs(f_ctx - 1) > 0.05).mean()),
    }
summary["gene_move"] = gene_move

# ---------------- between-gene spread of synonymous O/E, after context levels and binomial noise
d = df[(df.csq == "syn") & df.high].copy()
d = d[~d.tx.map(rel.set_index("tx").constraint_flags.fillna("").ne("")).fillna(True)]
share = (
    d.groupby(A.MU_KEY)[["observed", "possible"]]
    .sum()
    .pipe(lambda t: t.observed / t.possible)
)
d = d.join(share.rename("s"), on=A.MU_KEY)
d["e"] = d.possible * d.s
d["v"] = d.e * (1 - d.s)
gs = d.groupby("transcript")[["observed", "e", "v"]].sum()
gs = gs[gs.e >= 50]
z2 = (gs.observed - gs.e) ** 2 / gs.v
samp = gs.v / gs.e**2
r_g = gs.observed / gs.e
between = {}
for trim in (0.0, 0.01):
    k = z2 <= z2.quantile(1 - trim) if trim else z2 == z2
    between[f"trim_{trim}"] = {
        "genes": int(k.sum()),
        "variance_over_binomial": float(z2[k].mean()),
        "between_gene_sd": float(np.sqrt(((r_g[k] - 1) ** 2 - samp[k]).mean())),
        "median_binomial_sd": float(np.sqrt(samp[k]).median()),
        "median_expected": float(gs.e[k].median()),
    }
summary["between_gene_synonymous"] = between


def tidy(x):
    """Round floats for the JSON output."""
    if isinstance(x, float):
        return round(x, 5)
    if isinstance(x, dict):
        return {k: tidy(v) for k, v in x.items()}
    if isinstance(x, list):
        return [tidy(v) for v in x]
    return x


(A.FIG / "numbers_gene_level.json").write_text(
    json.dumps(tidy(summary), indent=1, default=float) + "\n"
)
print(
    json.dumps(
        {
            k: v
            for k, v in tidy(summary).items()
            if k
            in (
                "validation_lof",
                "validation_syn",
                "validation_mis",
                "between_gene_synonymous",
            )
        },
        indent=1,
    )
)
