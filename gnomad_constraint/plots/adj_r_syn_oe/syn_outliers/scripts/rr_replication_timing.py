"""
Test whether replication timing improves the rr models' held-out log loss.

The rr model of each context is a logistic regression of where synonymous de novo
mutations fall (label 1) against background synonymous sites (label 0) on regional
genomic features. This refits it as gnomad_methods does (features standardized on the
training rows, objective = summed log loss + penalty / 2 * sum(coef ** 2) with the
intercept unpenalized, Newton steps) and scores it the way
``tune_regional_mutation_rate_penalty`` does: fit on one fold of chromosomes, sum the
log loss on the other. It compares the 13 features x 4 scales the pipeline uses with the
same plus replication timing, over the pipeline's penalty grid.

Inputs (not committed):

- ``--training``: the v4.1.3 rr training rows (contig, pos, label, context, fold, x),
  exported from ``gnomad.v4.1.3.rr_training.ht`` by ``export_rr_inputs.py``, with
  ``--features`` the feature names of each context in the order of ``x``;
- ``--sites37``: the same sites lifted over to GRCh37 (contig, pos, contig37, pos37);
- ``data/rt/``: the ENCODE UW Repli-seq bigWigs (see ``replication_timing.py``).

Replication timing per site is the mean of the three cell lines' wavelet signal over a
10 kb and a 1 Mb window. Writes ``data/rr_replication_timing.tsv`` (held-out log loss per
feature set, penalty, context and fold) and ``figures/rr_replication_timing.png``.
Run from this folder.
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
from report_style import (  # noqa: E402
    AXIS,
    BLUE,
    INK,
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
except ImportError:  # Only needed to rebuild the per-site replication timing.
    pyBigWig = None

DATA = Path("data")
FIG = Path("figures")
LINES = ["Gm12878", "Bg02es", "Imr90"]
PENALTIES = [100.0, 200.0, 500.0, 1000.0, 2000.0, 5000.0, 10000.0]
"""The pipeline's grid (``RR_RIDGE_PENALTIES``), on the summed log loss."""
CHOSEN = 2000.0
"""The penalty the pipeline's full-scale tuning chose."""
WINDOWS = {"rt_10k": 5_000, "rt_1M": 500_000}
FEATURE_SETS = {
    "13 features (pipeline)": [],
    "+ timing, 10 kb": ["rt_10k"],
    "+ timing, 10 kb and 1 Mb": ["rt_10k", "rt_1M"],
}


def site_rt(sites: pd.DataFrame) -> pd.DataFrame:
    """Mean replication timing of the three cell lines around each site."""
    if pyBigWig is None:
        raise ImportError("Per-site replication timing needs pyBigWig.")
    out = {}
    for name, half in WINDOWS.items():
        vals = np.zeros(len(sites))
        for line in LINES:
            bw = pyBigWig.open(
                str(DATA / "rt" / f"wgEncodeUwRepliSeq{line}WaveSignalRep1.bigWig")
            )
            size = bw.chroms()
            v = []
            for c, p in zip(sites.contig37, sites.pos37):
                ch = f"chr{c}"
                if ch not in size:
                    v.append(np.nan)
                    continue
                s, e = max(int(p) - half, 0), min(int(p) + half, size[ch])
                r = bw.stats(ch, s, e, type="mean")[0]
                v.append(np.nan if r is None else r)
            vals += np.array(v, dtype=float)
        out[name] = vals / len(LINES)
    return pd.DataFrame(out, index=sites.index)


def fit(z: np.ndarray, y: np.ndarray, penalty: float, tol: float = 1e-10) -> np.ndarray:
    """Penalized logistic regression by Newton steps, as in gnomad_methods."""
    n, k = z.shape
    v = np.c_[np.ones(n), z]
    pen = penalty * np.r_[0.0, np.ones(k)]
    beta = np.zeros(k + 1)
    beta[0] = np.log(y.mean() / (1 - y.mean()))

    def objective(b: np.ndarray) -> float:
        eta = v @ b
        loss = np.logaddexp(0, eta) - y * eta
        return loss.sum() + np.sum(pen * b**2) / 2

    f = objective(beta)
    for _ in range(100):
        p = 1 / (1 + np.exp(-(v @ beta)))
        grad = v.T @ (p - y) + pen * beta
        hess = (v * (p * (1 - p))[:, None]).T @ v + np.diag(pen)
        step = np.linalg.lstsq(hess, grad, rcond=None)[0]
        t = 1.0
        while True:
            nb = beta - t * step
            nf = objective(nb)
            if nf <= f or t < 1e-8:
                break
            t /= 2
        if abs(f - nf) < tol * max(1.0, abs(f)):
            beta, f = nb, nf
            break
        beta, f = nb, nf
    return beta


def held_out(x: np.ndarray, y: np.ndarray, train: np.ndarray, penalty: float) -> tuple:
    """Get the summed log loss and predicted probabilities on the held-out rows."""
    mu = x[train].mean(axis=0)
    sd = x[train].std(axis=0)
    keep = sd > 0
    z = (x[:, keep] - mu[keep]) / sd[keep]
    beta = fit(z[train], y[train], penalty)
    eta = np.c_[np.ones((~train).sum()), z[~train]] @ beta
    loss = float((np.logaddexp(0, eta) - y[~train] * eta).sum())
    return loss, 1 / (1 + np.exp(-eta))


def main(args: argparse.Namespace) -> None:
    """Score every feature set at every penalty, then draw the comparison."""
    tr = pd.read_csv(args.training, sep="\t", compression="gzip")
    feats = json.load(open(args.features))
    rt_path = DATA / "rr_training_rt.tsv.gz"
    if rt_path.exists():
        rt = pd.read_csv(rt_path, sep="\t")
    else:
        s37 = pd.read_csv(args.sites37, sep="\t", dtype={"contig37": str})
        rt = pd.concat([s37[["contig", "pos"]], site_rt(s37)], axis=1)
        rt.to_csv(rt_path, sep="\t", index=False)
    assert len(rt) == len(tr) and (rt.pos.to_numpy() == tr.pos.to_numpy()).all()
    tr = pd.concat([tr, rt[list(WINDOWS)]], axis=1)
    # The pipeline drops rows with a missing feature; drop those and rows without
    # replication timing from every feature set, so all are scored on the same rows.
    n0 = len(tr)
    tr = tr[~tr.x.str.contains("null") & tr.label.notna()].dropna(subset=list(WINDOWS))
    print(f"{n0 - len(tr):,} of {n0:,} rows dropped for a missing feature or timing")
    rows = []
    tr["pred_base"] = np.nan  # Held-out prediction of the pipeline's features.
    for ctx, g in tr.groupby("context"):
        base = np.array([list(map(float, s.split(","))) for s in g.x])
        y = g.label.to_numpy(dtype=float)
        for set_name, extra in FEATURE_SETS.items():
            x = np.c_[base, g[extra].to_numpy()] if extra else base
            for fold in ["odd", "even"]:
                test = (g.fold == fold).to_numpy()
                for pen in PENALTIES:
                    loss, pred = held_out(x, y, ~test, pen)
                    if not extra and pen == CHOSEN:
                        tr.loc[g.index[test], "pred_base"] = pred
                    rows.append(
                        {
                            "features": set_name,
                            "penalty": pen,
                            "context": ctx,
                            "fold": fold,
                            "n_test": int(test.sum()),
                            "log_loss": loss,
                        }
                    )
        print(ctx, len(g), flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(DATA / "rr_replication_timing.tsv", sep="\t", index=False)

    # The pipeline's own tuning losses, to check this refit matches it.
    if args.pipeline_tuning:
        pipe = pd.read_csv(args.pipeline_tuning, sep="\t")
        mine = res[res.features == "13 features (pipeline)"]
        merged = mine.merge(
            pipe, on=["penalty", "context", "fold"], suffixes=("", "_pipe")
        )
        diff = (merged.log_loss - merged.log_loss_pipe).abs() / merged.log_loss_pipe
        print("max relative difference from the pipeline's tuning:", float(diff.max()))

    tot = res.groupby(["features", "penalty"]).log_loss.sum().unstack(0)
    best = {f: (tot[f].idxmin(), tot[f].min()) for f in tot.columns}
    base_name = "13 features (pipeline)"
    print(tot.round(1))
    print(best)
    best_by_ctx = (
        res.groupby(["features", "context", "penalty"])
        .log_loss.sum()
        .groupby(["features", "context"])
        .min()
        .unstack(0)
    )
    gain = best_by_ctx.sub(best_by_ctx[base_name], axis=0)

    apply()
    # DNMs by replication timing: raw, and against the pipeline features' prediction.
    bins = [0, 25, 35, 45, 55, 65, 75, 100]
    tr["rt_bin"] = pd.cut(tr.rt_10k, bins, right=False)
    tr["ctx_rate"] = tr.groupby("context").label.transform("mean")
    by_bin = tr.groupby("rt_bin", observed=False).agg(
        dnm=("label", "sum"),
        raw_exp=("ctx_rate", "sum"),
        model_exp=("pred_base", "sum"),
        n=("label", "size"),
    )
    by_bin["raw"] = by_bin.dnm / by_bin.raw_exp
    by_bin["after_model"] = by_bin.dnm / by_bin.model_exp
    by_bin.to_csv(DATA / "rr_replication_timing_dnm_by_bin.tsv", sep="\t")
    print(by_bin.round(3))

    # One timing adjustment shared by all contexts: an offset per timing bin on top of
    # the pipeline features' held-out prediction, fit on one fold, scored on the other.
    off = np.log(tr.pred_base / (1 - tr.pred_base)).to_numpy()
    yy = tr.label.to_numpy(dtype=float)
    dummies = pd.get_dummies(tr.rt_bin).to_numpy(dtype=float)
    pooled = []
    for fold in ["odd", "even"]:
        te = (tr.fold == fold).to_numpy()
        g_ = np.zeros(dummies.shape[1])
        for _ in range(50):
            p_ = 1 / (1 + np.exp(-(off[~te] + dummies[~te] @ g_)))
            grad = dummies[~te].T @ (p_ - yy[~te])
            hess = (dummies[~te] * (p_ * (1 - p_))[:, None]).T @ dummies[~te]
            step = np.linalg.solve(hess + 1e-9 * np.eye(len(g_)), grad)
            g_ -= step
            if np.abs(step).max() < 1e-10:
                break
        eta0, eta1 = off[te], off[te] + dummies[te] @ g_
        pooled.append(
            {
                "scored_fold": fold,
                "log_loss_features": float(
                    (np.logaddexp(0, eta0) - yy[te] * eta0).sum()
                ),
                "log_loss_with_timing_offset": float(
                    (np.logaddexp(0, eta1) - yy[te] * eta1).sum()
                ),
                **{
                    f"offset {lab}": float(np.exp(v))
                    for lab, v in zip(by_bin.index.astype(str), g_)
                },
            }
        )
    pooled = pd.DataFrame(pooled)
    pooled.to_csv(DATA / "rr_replication_timing_pooled.tsv", sep="\t", index=False)
    print(pooled.T)

    fig, ax = plt.subplots(1, 3, figsize=(13, 5.4), gridspec_kw={"wspace": 0.5})
    cols = {base_name: INK, "+ timing, 10 kb": ORANGE, "+ timing, 10 kb and 1 Mb": BLUE}
    for f, col in cols.items():
        if f != base_name:
            ax[0].plot(tot.index, tot[f] - tot[base_name], "o-", color=col, label=f)
    ax[0].axhline(0, color=AXIS, lw=1)
    ax[0].set_xscale("log")
    ax[0].set_xticks(PENALTIES)
    ax[0].set_xticks([], minor=True)
    ax[0].set_xticklabels(
        [f"{p:g}" for p in PENALTIES], fontsize=12, rotation=45, ha="right"
    )
    ax[0].set_xlabel("ridge penalty")
    ax[0].set_ylabel(
        "held-out log loss minus the pipeline's\n(same penalty; > 0 is worse)"
    )
    diffs = tot.drop(columns=base_name).sub(tot[base_name], axis=0)
    # Headroom above the curves for the legend and the note.
    ax[0].set_ylim(min(-2, diffs.min().min() - 1), 1.7 * diffs.max().max())
    ax[0].legend(loc="upper right", fontsize=11, handlelength=1.2)
    note(
        ax[0],
        f"{len(tr):,} sites, 32 contexts;\nthe pipeline's best is {CHOSEN:g}",
        x=0.98,
        y=0.72,
    )
    panel(ax[0], "a", "Held-out log loss")
    finish(ax[0], grid=None)

    order = gain["+ timing, 10 kb and 1 Mb"].sort_values().index
    yy = np.arange(len(order))
    for f, col, off in [
        ("+ timing, 10 kb", ORANGE, 0.18),
        ("+ timing, 10 kb and 1 Mb", BLUE, -0.18),
    ]:
        ax[1].barh(yy + off, gain.loc[order, f], height=0.34, color=col, label=f)
    ax[1].axvline(0, color=SECONDARY, lw=1)
    ax[1].set_yticks(yy)
    ax[1].set_yticklabels(order, fontsize=10)
    ax[1].set_xlabel(
        "change in held-out log loss\n(each at its best penalty; < 0 is better)"
    )
    ax[1].legend(loc="center left", fontsize=11)
    panel(ax[1], "b", "By context")
    finish(ax[1], grid=None)

    lab = [f"{b.left:.0f}-{b.right:.0f}" for b in by_bin.index]
    xb = np.arange(len(lab))
    for col_name, col, name in [
        ("raw", SECONDARY, "raw"),
        ("after_model", INK, "after the 13 features"),
    ]:
        v = by_bin[col_name].to_numpy()
        se = 1 / np.sqrt(by_bin.dnm.to_numpy())
        ax[2].errorbar(
            xb,
            v,
            yerr=1.96 * se * v,
            fmt="o-",
            color=col,
            ms=6,
            lw=1.6,
            capsize=0,
            label=name,
        )
    ax[2].axhline(1, color=AXIS, lw=1)
    ax[2].set_xticks(xb)
    ax[2].set_xticklabels(lab, rotation=35, ha="right", fontsize=12)
    ax[2].set_xlabel("replication timing (late → early)")
    ax[2].set_ylabel("synonymous DNMs, observed / expected")
    ax[2].legend(loc="upper right", fontsize=11)
    note(ax[2], f"{int(by_bin.dnm.sum()):,} DNMs", x=0.03, y=0.06, ha="left")
    panel(ax[2], "c", "DNMs by timing")
    finish(ax[2], grid=None)
    save(fig, FIG / "rr_replication_timing.png")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--training", required=True)
    p.add_argument("--features", required=True)
    p.add_argument("--sites37")
    p.add_argument(
        "--pipeline-tuning", help="The ridge run's rr_penalty_tuning export."
    )
    main(p.parse_args())
