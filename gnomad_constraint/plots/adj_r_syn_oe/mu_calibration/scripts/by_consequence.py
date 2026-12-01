"""Fig. 14: the released lines and the saturating curves by consequence, one point per context.

Reads ``data/cells_by_csq_v4.1.3.tsv.bgz`` (from ``export_cells_by_csq.py``) and writes
``figures/fig14_by_consequence.png`` and ``figures/numbers_by_consequence.json``. Run
from this folder, after ``analysis.py`` (it uses the same models).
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

PLOF = ["stop_gained", "splice_donor_variant", "splice_acceptor_variant"]


def per_context(d: pd.DataFrame, coefs: dict, sat: dict) -> pd.DataFrame:
    """Per-context sums with expected counts under the lines and under the curves."""
    g = (
        d.groupby(A.MU_KEY)
        .agg(
            obs=("observed", "sum"),
            pos=("possible", "sum"),
            exp_rel=("expected", "sum"),
            mu=("mu_snp", "first"),
            cpg=("cpg", "first"),
        )
        .reset_index()
    )
    g["cpg"] = g.cpg.astype(str).str.lower().eq("true")
    g["subst"] = np.where(g.cpg, "CpG C>T", g.ref + ">" + g.alt)
    a = g.cpg.map(lambda c: coefs[c][0])
    b = g.cpg.map(lambda c: coefs[c][1])
    g["exp_lin"] = g.pos * (a + b * g.mu)
    sa = g.cpg.map(lambda c: sat[c][0])
    sb = g.cpg.map(lambda c: sat[c][1])
    g["exp_sat"] = g.pos * (1 - np.exp(-(sa + sb * g.mu * 1e8)))
    return g


def spread(g: pd.DataFrame, exp_col: str) -> dict:
    """Split the expected-weighted spread of context O/E around 1 into its parts, as SDs.

    ``trend``: a cubic in log10 mu; ``between``: substitution-type means; ``within``:
    contexts around their type's mean (between + within = total); ``binomial``: sampling
    noise of each context's O/E. Contexts with at least 100 possible sites.
    """
    g = g[g.pos >= 100]
    e = g[exp_col]
    rel = g.obs / e / (g.obs.sum() / e.sum())
    w = (e / e.sum()).values
    x = (rel - 1).values
    lm = np.log10(g.mu.values)
    X = np.vander(lm, 4)
    coef = np.linalg.lstsq(X * np.sqrt(w)[:, None], x * np.sqrt(w), rcond=None)[0]
    tm = (
        pd.Series(rel.values, index=g.index)
        .groupby(g.subst)
        .apply(lambda t: np.average(t, weights=e.loc[t.index]))
    )
    type_mean = g.subst.map(tm).values
    share = g.obs / g.pos
    return {
        "total": float(np.sqrt((w * x**2).sum())),
        "trend": float(np.sqrt((w * (X @ coef) ** 2).sum())),
        "between": float(np.sqrt((w * (type_mean - 1) ** 2).sum())),
        "within": float(np.sqrt((w * (rel.values - type_mean) ** 2).sum())),
        "binomial": float(
            np.sqrt((w * ((1 - share) / g.obs.clip(lower=1)).values).sum())
        ),
    }


def main() -> None:
    """Draw Fig. 14 and write its numbers."""
    df = pd.read_csv(
        A.DATA / "cells_by_csq_v4.1.3.tsv.bgz",
        sep="\t",
        compression="gzip",
        keep_default_na=False,
        na_values=["NA"],
    )
    df = df[(df.genomic_region == "autosome_or_par") & (df.apply_model == "high")]
    sets = {
        "synonymous": df[df.annotation == "synonymous_variant"],
        "missense": df[df.annotation == "missense_variant"],
        "pLoF (HC)": df[df.annotation.isin(PLOF) & (df.modifier == "HC")],
    }
    raw, coefs = A.load_v4("v4.1.3")
    sat = {k: A.fit_saturating(raw[raw.cpg == k]) for k in (False, True)}
    numbers = {}

    fig, axes = plt.subplots(3, 3, figsize=(19, 18))
    mu_grid = np.geomspace(1e-9, 1.6e-7, 300)
    for j, (name, d) in enumerate(sets.items()):
        g = per_context(d, coefs, sat)
        r = g.exp_sat / g.exp_lin
        r_rel = r / (g.exp_sat.sum() / g.exp_lin.sum())
        w = g.exp_lin / g.exp_lin.sum()
        numbers[name] = {
            "contexts": len(g),
            "possible": int(g.pos.sum()),
            "observed": int(g.obs.sum()),
            "released_expected_over_line_expected": float(
                g.exp_rel.sum() / g.exp_lin.sum()
            ),
            "oe_lines": float(g.obs.sum() / g.exp_lin.sum()),
            "oe_curves": float(g.obs.sum() / g.exp_sat.sum()),
            "curves_over_lines_total": float(g.exp_sat.sum() / g.exp_lin.sum()),
            "curves_over_lines_range": [float(r.min()), float(r.max())],
            "share_of_expected_moved_gt_5pct": float(w[(r_rel - 1).abs() > 0.05].sum()),
            "share_of_expected_moved_gt_10pct": float(
                w[(r_rel - 1).abs() > 0.10].sum()
            ),
            "spread_lines": spread(g, "exp_lin"),
            "spread_curves": spread(g, "exp_sat"),
        }
        col = g.subst.map(A.SUBST_C)
        o_lo = np.where(g.obs > 0, A.chi2.ppf(0.025, 2 * g.obs) / 2, 0.0)
        o_hi = A.chi2.ppf(0.975, 2 * g.obs + 2) / 2

        def bars(
            ax: plt.Axes, x: np.ndarray, y: np.ndarray, lo: np.ndarray, hi: np.ndarray
        ) -> None:
            for st in A.SUBST:
                k = (g.subst == st).values
                ax.errorbar(
                    x[k],
                    y[k],
                    yerr=[y[k] - lo[k], hi[k] - y[k]],
                    fmt="none",
                    ecolor=A.SUBST_C[st],
                    elinewidth=1.4,
                    capsize=2.5,
                    zorder=2,
                )

        # a-c: share observed against mu, with the expected share under each model
        ax = axes[0, j]
        ax.scatter(
            g.mu,
            g.obs / g.pos,
            s=55,
            c=col,
            alpha=0.85,
            edgecolor="white",
            lw=0.6,
            zorder=3,
        )
        for cpg, m in (
            (False, mu_grid[mu_grid < 1.3e-8]),
            (True, mu_grid[mu_grid > 1.3e-8]),
        ):
            ax.plot(m, coefs[cpg][0] + coefs[cpg][1] * m, color=rs.INK, lw=2, zorder=2)
            ax.plot(
                m,
                1 - np.exp(-(sat[cpg][0] + sat[cpg][1] * m * 1e8)),
                color=rs.INK,
                lw=2,
                ls="--",
                zorder=2,
            )
        ax.set_xscale("log")
        ax.set_ylim(0, 1.1)
        ax.set_xlabel("μ (per site per generation)")
        ax.set_ylabel("share of possible SNVs observed" if j == 0 else "")
        rs.panel(ax, "abc"[j], f"{name}: share observed against μ")
        rs.finish(ax, grid=None)

        # d-i on linear axes (thousands), each with an inset on the bottom-left corner
        tot = g.obs.sum() / g.exp_lin.sum()
        x = (g.exp_lin / 1e3).values
        rows = [
            dict(
                ax=axes[1, j],
                y=(g.obs / 1e3).values,
                lo=o_lo / 1e3,
                hi=o_hi / 1e3,
                slope=tot,
                letter="def"[j],
                title=f"{name}: observed against expected",
                ylab="observed SNVs per context, thousands",
                note=f"total O/E {tot:.2f} (solid line)\nO/E = 1 dotted",
            ),
            dict(
                ax=axes[2, j],
                y=(g.exp_sat / 1e3).values,
                lo=None,
                hi=None,
                slope=g.exp_sat.sum() / g.exp_lin.sum(),
                letter="ghi"[j],
                title=f"{name}: curves against lines",
                ylab="expected SNVs per context, thousands\n(saturating curves)",
                note=f"curves ÷ lines per context: {r.min():.2f}–{r.max():.2f}\n"
                f"total {g.exp_sat.sum() / g.exp_lin.sum():.3f} (solid line); equal dotted",
            ),
        ]
        for row in rows:
            ax = row["ax"]
            top = max(x.max(), row["y"].max()) * 1.08
            zoom = 0.16 * top
            axins = ax.inset_axes([0.07, 0.57, 0.34, 0.34])
            for a, lim in ((ax, top), (axins, zoom)):
                if row["lo"] is not None:
                    bars(a, x, row["y"], row["lo"], row["hi"])
                a.scatter(
                    x,
                    row["y"],
                    s=55 if a is ax else 35,
                    c=col,
                    alpha=0.85,
                    edgecolor="white",
                    lw=0.6,
                    zorder=3,
                )
                a.plot([0, lim], [0, lim], color=rs.MUTED, ls=":", lw=1.5)
                a.plot([0, lim], [0, lim * row["slope"]], color=rs.INK, lw=1.5)
                a.set_xlim(0, lim)
                a.set_ylim(0, lim)
            axins.tick_params(labelsize=10)
            axins.set_facecolor("white")
            for sp in axins.spines.values():
                sp.set_color(rs.MUTED)
            ax.indicate_inset_zoom(axins, edgecolor=rs.MUTED)
            ax.text(
                0.97,
                0.03,
                row["note"],
                transform=ax.transAxes,
                ha="right",
                va="bottom",
                fontsize=12,
                color=rs.SECONDARY,
            )
            ax.set_xlabel("expected SNVs per context, thousands\n(released lines)")
            ax.set_ylabel(row["ylab"] if j == 0 else "")
            rs.panel(ax, row["letter"], row["title"])
            rs.finish(ax, grid=None)
    fig.legend(
        handles=[Patch(color=A.SUBST_C[s], label=s) for s in A.SUBST]
        + [
            plt.Line2D([], [], color=rs.INK, lw=2, label="released line"),
            plt.Line2D([], [], color=rs.INK, lw=2, ls="--", label="saturating curve"),
        ],
        loc="lower center",
        ncol=9,
        fontsize=12,
        bbox_to_anchor=(0.5, 0.0),
        title="substitution type; one point per context, with 95% Poisson intervals on "
        "observed counts (d–f); insets zoom on the bottom-left corner",
        title_fontsize=12,
    )
    fig.tight_layout(h_pad=2.5, w_pad=2.5, rect=(0, 0.05, 1, 1))
    rs.save(fig, A.FIG / "fig14_by_consequence.png")
    (A.FIG / "numbers_by_consequence.json").write_text(
        json.dumps(numbers, indent=1) + "\n"
    )


if __name__ == "__main__":
    main()
