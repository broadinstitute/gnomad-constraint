"""
Fit a saturating plateau curve to the v4.1.3 training sites, one per plateau model group.

For each model group (CpG or not, by genomic region) the share of possible synonymous
sites observed is modelled as ``1 - exp(-(a + b * mu))``, with mu in units of 1e-8, and
fit by binomial likelihood over the per-context sums of the high-coverage training rows,
as in ``../mu_calibration`` and the rr report's plateau comparison. It replaces the
pipeline's straight line ``intercept + slope * mu`` in ``run_ridge_sat.py``.

Writes ``data/saturating_curve_v4.1.3.json``. Run from this folder.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

DATA = Path("data")
REGIONS = ["autosome_or_par", "chrx_nonpar", "chry_nonpar"]


def fit(x: np.ndarray, k: np.ndarray, n: np.ndarray) -> tuple:
    """Fit ``a`` and ``b`` (both >= 0) by binomial likelihood."""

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


def main() -> None:
    """Fit every model group and write the parameters."""
    df = pd.read_csv(
        DATA / "training_v4.1.3.tsv.bgz",
        sep="\t",
        compression="gzip",
        keep_default_na=False,
        na_values=["NA"],
    )
    df["obs"] = df.observed_variants.map(
        lambda s: json.loads(s)[0] if isinstance(s, str) else np.nan
    ).fillna(0)
    bm = df.build_model.fillna("")
    out = []
    for region in REGIONS:
        for cpg in [False, True]:
            g = df[
                bm.str.contains('"high"')
                & bm.str.contains(f'"cpg":{str(cpg).lower()}')
                & bm.str.contains(region)
            ]
            p = (
                g.groupby(["context", "ref", "alt", "methylation_level"])
                .agg(
                    obs=("obs", "sum"),
                    pos=("possible_variants", "sum"),
                    mu=("mu_snp", "first"),
                )
                .reset_index()
            )
            x, k, n = p.mu.to_numpy() * 1e8, p.obs.to_numpy(), p.pos.to_numpy()
            a, b = fit(x, k, n)
            total = float(k.sum() / (n * (1 - np.exp(-(a + b * x)))).sum())
            out.append(
                {
                    "genomic_region": region,
                    "cpg": cpg,
                    "a": a,
                    "b": b,
                    "mu_units": 1e-8,
                    "n_contexts": int(len(p)),
                    "total_obs_over_exp": round(total, 5),
                }
            )
            print(out[-1])
    with open(DATA / "saturating_curve_v4.1.3.json", "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    main()
