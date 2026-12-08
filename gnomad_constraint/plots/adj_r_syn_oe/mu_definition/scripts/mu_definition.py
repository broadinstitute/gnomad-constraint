"""
Measure how much of the context-level scatter around the plateau model comes from μ.

Makes the figures and ``figures/numbers.json`` of ``report.md``:

- **Fig. 1:** how μ is computed, as an illustrated abstract with one context worked
  through.
- **Fig. 2:** μ per context, its sampling precision, how it changes with which 1,000
  genomes are used, and the share observed in all genomes against 1,000.
- **Fig. 3:** the per-variant Table's predicted proportion observed (ppo) against μ,
  against the share of sites observed, their ratio, and the sites per context, with the
  least mutable 5% of sites ringed.
- **Fig. 4:** each non-CpG context's deviation from the trend in μ at each exome
  downsampling, against the full data: the variance split, 1,000 exomes against the
  full data, and the scatter and its correlation with the full data by sample size.
- **Fig. 5:** D(−μ) by exome sample size under three fits.
- **Fig. 6:** the deviation from μ by substitution type in exomes, DNMs and Roulette, and
  per context against Roulette.
- **Fig. 7:** how much of the share observed μ explains, and how often μ puts two
  contexts in the wrong order, by how far apart μ puts them.
- **Fig. 8:** how the per-context error averages out over sets of contexts, against the
  per-gene numbers of the mu calibration report, and whether per-context levels fit on
  synonymous sites carry over to missense and pLoF (the mu calibration report's held-out
  test, from its ``figures/numbers_gene_level.json``).
- **Fig. 9:** an illustration with made-up contexts: scatter around the right shape
  against no scatter around the wrong shape, and what the 5% test sees in each.
- **Fig. 11:** the least mutable 5% as a test: which contexts it holds under each
  definition of μ, D(−μ) under each, how the curve passes, and D(−μ) at other cutoffs.
- **Fig. 10:** the real contexts: how far the least mutable 5% sit from the line in
  share and in O/E, against random 5% sets of sites, and D(−μ) held out by model.

Inputs, relative to ``adj_r_syn_oe/``:

- ``mu_calibration/data/training_v4.1.3.tsv.bgz``: the v4.1.3 plateau training sites,
  with observed counts for the full exomes and each exome downsampling;
- ``v413_comparison/data/saturating_curve_v4.1.3.json``: the saturating curve's a and b;
- ``mu_definition/data/mutation_rate_by_context.tsv``: the rows of the v4.1.3 mutation
  rate Table (``gs://gnomad/v4.1.3/constraint_final_fixes/mutation_rate/``), with the
  genome counts behind μ (all genomes, the 1,000-genome downsample and each genetic
  ancestry group's) flattened into columns;
- ``mu_definition/data/dnm_by_context.tsv``: the Satterstrom 2026 synonymous SNV DNMs
  counted per context and cohort file by ``scripts/export_dnm_by_context.py``, which runs
  on Dataproc. The DNM files hold sample-level data, so they are never read here;
- not committed (each is summarised per context into ``data/``, which is used when the
  input isn't there): ``syn_outliers/data/per_variant_breakdown*.tsv.bgz`` (the
  per-variant Table's ppo), ``followup/data/ext_roulette/all_hq_synonymous_variants.tsv.gz``
  (Roulette) and ``followup/data/ext_hg38/hg38.2bit`` (reference, for Roulette's
  contexts).

Run with ``python scripts/mu_definition.py`` from anywhere.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent.parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "mu_calibration" / "scripts"))
sys.path.insert(0, str(ROOT / "followup"))
import matplotlib.pyplot as plt  # noqa: E402
import report_style as rs  # noqa: E402
from analysis import METH_GREY, SUBST_C  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402
from roulette_combo import BASE_CODE, LETTERS, read_chromosome  # noqa: E402

DATA = HERE / "data"
FIG = HERE / "figures"
TRAINING = ROOT / "mu_calibration" / "data" / "training_v4.1.3.tsv.bgz"
CURVE = ROOT / "v413_comparison" / "data" / "saturating_curve_v4.1.3.json"
GENE_LEVEL = ROOT / "mu_calibration" / "figures" / "numbers_gene_level.json"
PER_VARIANT = [
    ROOT / "syn_outliers" / "data" / f"per_variant_breakdown{s}.tsv.bgz"
    for s in ("", "_green")
]
ROULETTE = (
    ROOT / "followup" / "data" / "ext_roulette" / "all_hq_synonymous_variants.tsv.gz"
)
TWOBIT = ROOT / "followup" / "data" / "ext_hg38" / "hg38.2bit"
MUTATION_RATE = DATA / "mutation_rate_by_context.tsv"
PPO_SUMMARY = DATA / "ppo_by_context.tsv"
DNM_SUMMARY = DATA / "dnm_by_context.tsv"
ROULETTE_SUMMARY = DATA / "roulette_by_context.tsv"

KEYS = ["context", "ref", "alt", "methylation_level"]
CTX = ["context", "ref", "alt"]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
EXOME_DS = dict(
    zip(
        range(6, 27),
        [10, 100, 500, 1000, 2000, 2884, 5000, 10000, 13068, 16740, 19850, 20000]
        + [22362, 26710, 30198, 43129, 50000, 100000, 200000, 500000, 556006],
    )
)
"""Index in ``observed_variants`` of each global exome downsampling (the training
Table's ``exomes_freq_meta``: 0 is the full exomes, 1-5 the genetic ancestry groups)."""
N_ALL = 730947
"""Exomes in the full data set, where its point goes on the sample-size axes."""
SHOWN = [500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 556006, "all"]
"""Sample sizes shown in Fig. 4 (10 and 100 exomes observe too few variants)."""
MU_N = 1000
"""μ's own sample size: the 1,000-genome downsampling of gnomAD v3.1.2 genomes."""
LOW = 0.05
"""Share of sites, least mutable first, in D(−μ) (the Genetics Gym cutoff)."""
NON_CPG = ["A>C", "A>G", "A>T", "C>A", "C>G", "C>T"]
SOURCES = {
    "exome": ("gnomAD exomes, 1,000 samples", rs.INK, "s", True),
    "DDD": ("DNMs, DDD", rs.SECONDARY, "o", True),
    "ASD": ("DNMs, ASD", rs.MUTED, "o", False),
    "roulette": ("Roulette, mean over exonic sites", rs.INK, "D", False),
}
"""Fig. 6a: label, colour, marker and whether the marker is filled."""
RING = {"full": 1.8, "partial": 0.8}
"""Ring line widths: contexts wholly in the least mutable 5%, and the one straddling it."""
N_BOOT = 1000
N_POIS = 200
MU_DEFS = {
    "global": "global",
    "afr": "afr",
    "amr": "amr",
    "eas": "eas",
    "nfe": "nfe",
    "sas": "sas",
    "all": "all",
    "dnm": "DNM",
}
"""Definitions of μ compared in Fig. 11: the global 1,000-genome downsample, each genetic
ancestry group's 1,000, all genomes, and the global μ rescaled per substitution type by
the DDD DNMs (Fig. 6a)."""
CUTOFFS = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
"""Shares of sites, least mutable first, in Fig. 11d."""
N_FRAGILE = 200
"""Resamples of contexts (and random sets) per point in Fig. 11."""
RATIO_BINS = [1, 1.1, 1.25, 1.5, 2, 3, 13]
"""Bins of the ratio of two contexts' μ (larger over smaller) in Fig. 7b."""
SET_SIZES = [1, 2, 3, 5, 10, 20, 40, 60, 88]
"""Numbers of contexts in the random sets of Fig. 8a."""
N_SETS = 4000
NUM = {}
LINE_C, CURVE_C, PROP_C = rs.INK, rs.SECONDARY, rs.MUTED
"""Models are drawn in neutrals: the six type colours mean substitution types only."""
ACCENT = rs.INK
"""Annotations and highlights (μ's sample size, the worked example)."""
GROUP_STYLE = {
    "syn": (rs.INK, "o", "-"),
    "mis": (rs.SECONDARY, "s", "--"),
    "lof": (rs.MUTED, "^", ":"),
}
"""Synonymous, missense and pLoF: colour, marker and line style."""
SPLITS = {
    "gene_half": ("halves of the genes", True),
    "odd_chrom": ("odd/even chromosomes", False),
}
"""The mu calibration report's two held-out splits: label, and filled marker or not."""
TOTAL_MU = 1.2e-8
"""The per-base, per-generation mutation rate μ is scaled to."""
N_GENOMES = 76156
"""Samples in gnomAD v3.1.2 genomes."""
ANCESTRIES = ["afr", "amr", "eas", "nfe", "sas"]
EXAMPLE = ("AAA", "A", "C", 0)
"""The context worked through in Fig. 1."""
N_TOY = 180
"""Made-up contexts in Fig. 9 (equal sites each, so the least mutable 5% is 9 of them,
as many as in the real data)."""
TOY_SD = 0.12
"""Per-context scatter in Fig. 9's first case, about the real one (Fig. 4c)."""
N_NULL = 10000
"""Random 5%-of-sites sets in Fig. 10c."""
PARAMS = {
    "lines (released)": "released\nlines (4)",
    "curves": "saturating\ncurves (4)",
    "one line per type": "one line per\ntype (14)",
    "per-context levels, shrunk a=300": "per-context\nlevels (~104)",
}
"""Models of the mu calibration report's held-out test (Figs. 8b, 10d), with parameters."""


def sci(v: float) -> str:
    """Write a small number as m × 10⁻ᵏ."""
    m, e = f"{v:.0e}".split("e")
    sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{m} × 10{str(int(e)).translate(sup)}"


def x(n) -> float:
    """Position of a sample size on the log axis."""
    return N_ALL if n == "all" else n


def obs_col(n) -> str:
    """Column of observed counts at sample size ``n``."""
    return f"o_{n}"


def load_contexts() -> pd.DataFrame:
    """
    Sum the v4.1.3 autosomal training sites per context.

    :return: One row per context (``KEYS``) with ``cpg``, ``mu``, ``pos`` and ``o_*``
        (high-coverage sites, the plateau fit's), and ``pos_all`` (every coverage, for
        the DNMs).
    """
    df = pd.read_csv(
        TRAINING,
        sep="\t",
        compression="gzip",
        keep_default_na=False,
        na_values=["NA"],
    )
    df = df[df.genomic_region == "autosome_or_par"].reset_index(drop=True)
    arr = np.array([json.loads(s) for s in df.observed_variants])
    high = df.build_model.str.contains('"high"').to_numpy()
    cols = {obs_col("all"): arr[:, 0]} | {
        obs_col(n): arr[:, i] for i, n in EXOME_DS.items()
    }
    g = df[KEYS + ["cpg"]].assign(
        mu=df.mu_snp,
        pos=df.possible_variants.where(high, 0),
        pos_all=df.possible_variants,
    )
    g = g.assign(**{c: np.where(high, v, 0) for c, v in cols.items()})
    t = g.groupby(KEYS + ["cpg"], as_index=False).agg(
        mu=("mu", "first"), **{c: (c, "sum") for c in g if c.startswith(("o_", "pos"))}
    )
    totals = [t[obs_col(n)].sum() for n in EXOME_DS.values()] + [
        t[obs_col("all")].sum()
    ]
    assert np.all(np.diff(totals) >= 0), "observed counts must rise with sample size"
    t["sub"] = np.where(t.cpg, "CpG C>T", t.ref + ">" + t.alt)
    return t


def collapse(codes: np.ndarray, alt: np.ndarray) -> tuple:
    """Put trinucleotides with a G or T reference on the other strand (reference A or C)."""
    flip = codes[:, 1] >= 2
    codes = codes.copy()
    codes[flip] = (3 - codes[flip])[:, ::-1]
    return codes, np.where(flip, 3 - alt, alt)


def contexts_of(
    chrom: str, pos: np.ndarray, ref: pd.Series, alt: pd.Series
) -> pd.DataFrame:
    """Strand-collapsed trinucleotide context, ref and alt of SNVs on one chromosome."""
    seq = read_chromosome(str(TWOBIT), chrom)
    codes = BASE_CODE[seq[(pos - 1)[:, None] + np.arange(-1, 2)]]
    r = BASE_CODE[np.frombuffer("".join(ref).encode(), dtype=np.uint8)]
    a = BASE_CODE[np.frombuffer("".join(alt).encode(), dtype=np.uint8)]
    ok = (codes < 4).all(axis=1) & (codes[:, 1] == r) & (a < 4)
    # Rows with an N are dropped through ``ok``; give them a base so the lookup works.
    codes, a = collapse(np.where(codes < 4, codes, 0), np.where(a < 4, a, 0))
    word = LETTERS[codes].copy().view("S3").ravel().astype(str)
    return pd.DataFrame(
        {
            "context": word,
            "ref": [w[1] for w in word],
            "alt": LETTERS[a].view("S1").astype(str),
            "ok": ok,
        }
    )


def ppo_by_context() -> pd.DataFrame:
    """Per-variant ppo of each context (one value per context) and its sites."""
    if not all(p.exists() for p in PER_VARIANT):
        return pd.read_csv(PPO_SUMMARY, sep="\t")
    v = pd.concat(
        [pd.read_csv(p, sep="\t", compression="gzip") for p in PER_VARIANT]
    ).drop_duplicates(["locus", "alleles", "transcript"])
    v = v[(v.annotation == "synonymous_variant") & ~v.locus.str.match(r"chr[XY]:")]
    g = v.groupby(KEYS + ["cpg"])
    spread = float((g.ppo.max() - g.ppo.min()).max())
    assert spread == 0, f"ppo varies within a context by {spread}"
    p = g.agg(ppo=("ppo", "first"), sites=("ppo", "size")).reset_index()
    p["transcripts"] = v.transcript.nunique()
    p.to_csv(PPO_SUMMARY, sep="\t", index=False, float_format="%.6g")
    return p


def dnm_by_context() -> pd.DataFrame:
    """
    Read the synonymous autosomal SNV DNMs per context, per cohort file (ASD, DDD).

    The counts come from ``scripts/export_dnm_by_context.py`` on Dataproc; the DNM files
    themselves are never read locally.
    """
    return pd.read_csv(DNM_SUMMARY, sep="\t")


def roulette_by_context() -> pd.DataFrame:
    """Roulette's mean rate over its high-quality autosomal synonymous sites, per context."""
    if not ROULETTE.exists() or not TWOBIT.exists():
        return pd.read_csv(ROULETTE_SUMMARY, sep="\t")
    d = pd.read_csv(
        ROULETTE,
        sep="\t",
        usecols=["CHROM", "POS", "REF", "ALT", "mu"],
        dtype={"CHROM": str},
    )
    d = d[d.REF.str.len().eq(1) & d.ALT.str.len().eq(1)]
    d["CHROM"] = "chr" + d.CHROM.str.removeprefix("chr")
    d = d[d.CHROM.isin(AUTOSOMES)]
    parts = []
    for chrom, g in d.groupby("CHROM", sort=False):
        c = contexts_of(chrom, g.POS.to_numpy(), g.REF, g.ALT)
        parts.append(c.assign(roulette=g.mu.to_numpy())[c.ok.to_numpy()])
    out = (
        pd.concat(parts)
        .groupby(CTX, as_index=False)
        .agg(roulette=("roulette", "mean"), roulette_sites=("roulette", "size"))
    )
    out.to_csv(ROULETTE_SUMMARY, sep="\t", index=False, float_format="%.6g")
    return out


def least_mutable(t: pd.DataFrame, q: float = LOW) -> pd.Series:
    """Share of each context's sites in the least mutable ``q`` of all sites."""
    o = t.sort_values("mu", kind="stable")
    hi = o.pos.cumsum() / o.pos.sum()
    lo = hi - o.pos / o.pos.sum()
    return ((np.minimum(hi, q) - lo).clip(lower=0) / (hi - lo)).clip(upper=1)


def line(t: pd.DataFrame, n) -> np.ndarray:
    """Fit the plateau line at sample size ``n``: unweighted least squares of share on μ."""
    out = np.zeros(len(t))
    for cpg in (False, True):
        s = (t.cpg == cpg).to_numpy()
        xm = np.column_stack([np.ones(s.sum()), t.mu[s]])
        y = (t[obs_col(n)] / t.pos)[s]
        out[s] = xm @ np.linalg.lstsq(xm, y, rcond=None)[0]
    return out


def saturating(t: pd.DataFrame, n) -> np.ndarray:
    """Fit the saturating curve 1 − exp(−(a + b μ)) at sample size ``n`` (binomial)."""
    out = np.zeros(len(t))
    for cpg in (False, True):
        s = (t.cpg == cpg).to_numpy()
        m, o, p = (
            t.mu[s].to_numpy() * 1e8,
            t[obs_col(n)][s].to_numpy(),
            t.pos[s].to_numpy(),
        )

        def nll(ab):
            q = np.clip(1 - np.exp(-(ab[0] + ab[1] * m)), 1e-12, 1 - 1e-12)
            return -(o * np.log(q) + (p - o) * np.log1p(-q)).sum()

        b0 = o.sum() / (p * m).sum()
        ab = minimize(nll, [0.0, b0], bounds=[(0, None), (0, None)]).x
        out[s] = 1 - np.exp(-(ab[0] + ab[1] * m))
    return out


def proportional(t: pd.DataFrame, n) -> np.ndarray:
    """Share proportional to μ in each CpG group (what μ alone predicts, no saturation)."""
    out = np.zeros(len(t))
    for cpg in (False, True):
        s = (t.cpg == cpg).to_numpy()
        out[s] = t.mu[s] * t[obs_col(n)][s].sum() / (t.pos[s] * t.mu[s]).sum()
    return out


FITS = {
    "proportional": ("share ∝ μ (no saturation)", PROP_C, "o", proportional),
    "line": ("straight line (released form)", LINE_C, "s", line),
    "curve": ("saturating curve", CURVE_C, "D", saturating),
}


def d_minus_mu(t: pd.DataFrame, n, pred: np.ndarray, obs: np.ndarray = None) -> float:
    """D(−μ): 1 minus the least mutable 5%'s O/E over all sites' O/E."""
    o = t[obs_col(n)].to_numpy() if obs is None else obs
    e = t.pos.to_numpy() * pred
    f = t.frac.to_numpy()
    return float(1 - ((o * f).sum() / (e * f).sum()) / (o.sum() / e.sum()))


def trend_residuals(nc: pd.DataFrame, y: np.ndarray) -> tuple:
    """Split ``y`` into a quadratic in log μ (unweighted) and the residual."""
    xm = np.column_stack([np.ones(len(nc)), np.log(nc.mu), np.log(nc.mu) ** 2])
    fit = xm @ np.linalg.lstsq(xm, y, rcond=None)[0]
    return fit, y - fit


def deviations(nc: pd.DataFrame) -> dict:
    """Each non-CpG context's log deviation from the trend in μ at every sample size."""
    return {
        n: trend_residuals(nc, np.log(nc[obs_col(n)] / nc.pos).to_numpy())[1]
        for n in SHOWN
    }


def scatter_stats(
    e: np.ndarray, noise: np.ndarray, e_all: np.ndarray, noise_all: np.ndarray
) -> tuple:
    """
    Scatter beyond binomial noise and its correlation with the full data's.

    A downsample's variants are a subset of the full data's, so their log counts share
    about ``1 / observed (full)`` of covariance from sampling, which is taken out too.
    """
    v = e.var() - noise.mean()
    v_all = e_all.var() - noise_all.mean()
    cov = np.cov(e, e_all, ddof=0)[0, 1] - noise_all.mean()
    return float(np.sqrt(max(v, 0))), float(cov / np.sqrt(v * v_all))


def bootstrap(stat, n_items: int, seed: int = 0) -> tuple:
    """95% percentile interval of ``stat(idx)`` over contexts resampled with replacement."""
    rng = np.random.default_rng(seed)
    vals = np.array([stat(rng.integers(0, n_items, n_items)) for _ in range(N_BOOT)])
    return tuple(np.nanpercentile(vals, [2.5, 97.5], axis=0))


def poisson_ci(o: float, e: float) -> tuple:
    """95% interval of ``o / e`` for a Poisson count ``o``."""
    lo = chi2.ppf(0.025, 2 * o) / 2 / e if o else 0.0
    return lo, chi2.ppf(0.975, 2 * (o + 1)) / 2 / e


def rings(ax, xs, ys, flag) -> None:
    """Ring the contexts in the least mutable 5% (thick) and the one straddling it (thin)."""
    for k, lw in RING.items():
        s = (flag == k).to_numpy()
        ax.plot(
            np.asarray(xs)[s],
            np.asarray(ys)[s],
            "o",
            ms=13,
            mfc="none",
            mec=rs.INK,
            mew=lw,
            zorder=4,
        )


def style(sub: str, meth: int) -> tuple:
    """Colour and marker size of a context: substitution type, or CpG methylation level."""
    if sub == "CpG C>T":
        return METH_GREY[meth], 8
    return SUBST_C[sub], 6


def points(ax, d: pd.DataFrame, xcol: str, ycol: str, ring: bool = True) -> None:
    """Draw contexts coloured by substitution type (CpG by methylation level)."""
    for (sub, meth), g in d.groupby(["sub", "methylation_level"]):
        col, ms = style(sub, meth)
        ax.plot(g[xcol], g[ycol], "o", ms=ms, color=col, mec="white", mew=0.5, zorder=3)
        if ring:
            rings(ax, g[xcol], g[ycol], g.low)


def figure_ppo(t: pd.DataFrame, p: pd.DataFrame, params: dict) -> None:
    """Fig. 3: per-variant ppo against μ and against the share observed."""
    p = p.merge(t[KEYS + ["mu", "sub", "low", "frac", "line"]], on=KEYS, how="left")
    d = t.merge(p[KEYS + ["ppo"]], on=KEYS)
    d["share"] = d[obs_col("all")] / d.pos
    d["ratio"] = d.share / d.ppo
    ci = np.array([poisson_ci(o, e) for o, e in zip(d[obs_col("all")], d.pos * d.ppo)])
    d["lo"], d["hi"] = ci[:, 0], ci[:, 1]
    num = NUM["fig3"] = {
        "contexts with a ppo": int(len(p)),
        "sites in the per-variant export": int(p.sites.sum()),
        "transcripts": int(p.transcripts.iloc[0]),
        "max |ppo - line|": float(np.abs(p.ppo - p.line).max()),
        "training contexts without a ppo": t.loc[
            ~t.set_index(KEYS).index.isin(p.set_index(KEYS).index), "context"
        ].tolist(),
    }

    fig, ax = plt.subplots(
        3, 2, figsize=(12.5, 16.5), gridspec_kw={"width_ratios": [1.2, 1]}
    )
    fig.subplots_adjust(
        wspace=0.32, hspace=0.45, left=0.1, right=0.97, top=0.97, bottom=0.04
    )
    ax = ax.ravel()
    for k, cpg in enumerate((False, True)):
        a = ax[k]
        g = p[p.cpg == cpg]
        tg = t[t.cpg == cpg]
        xs = np.linspace(0, tg.mu.max() * 1.05, 300)
        xm = np.column_stack([np.ones(len(tg)), tg.mu])
        b = np.linalg.lstsq(xm, tg[obs_col("all")] / tg.pos, rcond=None)[0]
        if cpg:
            a.axhline(1, color=rs.SECONDARY, lw=1, ls=":")
        points(a, g.assign(mu8=g.mu * 1e8), "mu8", "ppo")
        a.plot(xs * 1e8, b[0] + b[1] * xs, color=rs.INK, lw=2.5, zorder=2)
        ca, cb = params[cpg]
        a.plot(
            xs * 1e8,
            1 - np.exp(-(ca + cb * xs * 1e8)),
            color=rs.MUTED,
            lw=2.5,
            ls="--",
            zorder=2,
        )
        n_low = int((g.low != "none").sum())
        rs.note(
            a,
            f"{len(g)} contexts, {int(g.sites.sum()):,} sites\n"
            f"max |ppo − line| = {sci(np.abs(g.ppo - g.line).max())}\n"
            + (
                f"{n_low} ringed: least mutable 5%"
                if n_low
                else "none in the least mutable 5%"
            ),
            x=0.97,
            y=0.04,
        )
        a.texts[-1].set_va("bottom")
        a.set_xlim(0, xs.max() * 1e8)
        a.set_ylim(0, 1.12 if cpg else None)
        a.set_xlabel("mutation rate μ (× 10⁻⁸)")
        rs.panel(a, "ab"[k], "CpG transitions: ppo" if cpg else "Non-CpG: ppo")
        rs.finish(a, grid=None)
    ax[0].set_ylabel("per-variant ppo\n(predicted proportion observed)")

    # c. Share observed against ppo, with a zoom on the least mutable end.
    c = ax[2]
    c.plot([0, 1.1], [0, 1.1], color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    points(c, d, "ppo", "share")
    c.set_xlim(0, 1.1)
    c.set_ylim(0, 1.1)
    c.set_aspect("equal")
    c.set_xlabel("per-variant ppo")
    c.set_ylabel("share of possible sites observed\n(plateau training sites)")
    rs.note(c, "dashed: share = ppo", x=0.97, y=0.04)
    c.texts[-1].set_va("bottom")
    z = c.inset_axes([0.08, 0.52, 0.42, 0.42])
    z.plot([0, 1], [0, 1], color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    points(z, d[d.ppo < 0.1], "ppo", "share")
    z.set_xlim(0.068, 0.1)
    z.set_ylim(0.04, 0.1)
    z.set_aspect("equal")
    z.tick_params(labelsize=10)
    z.set_title("ppo < 0.1", fontsize=11, loc="left")
    rs.finish(z, grid=None)
    rs.panel(c, "c", "Observed share against ppo")
    rs.finish(c, grid=None)

    # d. Their ratio.
    r = ax[3]
    r.axhline(1, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    for (sub, meth), g in d.groupby(["sub", "methylation_level"]):
        r.vlines(g.ppo, g.lo, g.hi, color=style(sub, meth)[0], lw=1.2, zorder=2)
    points(r, d, "ppo", "ratio")
    r.set_xscale("log")
    r.set_xticks([0.1, 0.2, 0.5, 1])
    r.set_xticklabels(["0.1", "0.2", "0.5", "1"])
    r.set_ylim(0.4, None)
    r.set_xlabel("per-variant ppo (log scale)")
    r.set_ylabel("observed share / ppo")
    low_oe = (d[obs_col("all")] * d.frac).sum() / (d.pos * d.ppo * d.frac).sum()
    grp = {
        k: g[obs_col("all")].sum() / (g.pos * g.ppo).sum() for k, g in d.groupby("cpg")
    }
    rs.note(
        r,
        f"least mutable 5% (ringed) pooled: {low_oe:.2f}\n"
        f"all non-CpG: {grp[False]:.2f}, all CpG transitions: {grp[True]:.2f}",
        x=0.97,
        y=0.02,
    )
    r.texts[-1].set_va("bottom")
    rs.panel(r, "d", "Observed / predicted, per context")
    rs.finish(r, grid=None)
    num |= {
        "least mutable 5% O/E": round(float(low_oe), 3),
        "non-CpG O/E": round(float(grp[False]), 3),
        "CpG O/E": round(float(grp[True]), 3),
        "ratio range": [round(float(d.ratio.min()), 3), round(float(d.ratio.max()), 3)],
    }

    # e. Sites per context.
    e = ax[5]
    points(e, d, "ppo", "pos")
    e.set_xscale("log")
    e.set_yscale("log")
    e.set_xticks([0.1, 0.2, 0.5, 1])
    e.set_xticklabels(["0.1", "0.2", "0.5", "1"])
    e.set_xlim(r.get_xlim())
    e.set_xlabel("per-variant ppo (log scale)")
    e.set_ylabel("possible sites in the context\n(plateau training sites)")
    rs.note(
        e,
        f"{len(d)} contexts, median {int(d.pos.median()):,} sites\n"
        f"range {int(d.pos.min()):,} to {int(d.pos.max()):,}",
        x=0.03,
        y=0.04,
        ha="left",
    )
    e.texts[-1].set_va("bottom")
    rs.panel(e, "e", "Sites per context")
    rs.finish(e, grid=None)

    # Legend in the empty slot below c.
    ax[4].axis("off")
    handles = (
        [
            plt.Line2D(
                [], [], ls="", marker="o", ms=7, color=SUBST_C[s], mec="white", label=s
            )
            for s in NON_CPG
        ]
        + [
            plt.Line2D(
                [],
                [],
                ls="",
                marker="o",
                ms=8,
                color=METH_GREY[m],
                mec="white",
                label=f"CpG C>T, methylation {m}",
            )
            for m in (0, 1, 2)
        ]
        + [
            plt.Line2D(
                [],
                [],
                ls="",
                marker="o",
                ms=12,
                mfc="none",
                mec=rs.INK,
                mew=RING["full"],
                label="in the least mutable 5% of sites",
            ),
            plt.Line2D(
                [],
                [],
                ls="",
                marker="o",
                ms=12,
                mfc="none",
                mec=rs.INK,
                mew=RING["partial"],
                label=f"straddles the cutoff ({t.frac[t.low == 'partial'].iloc[0]:.0%} in)",
            ),
            plt.Line2D(
                [], [], color=rs.INK, lw=2.5, label="straight line, released (a, b)"
            ),
            plt.Line2D(
                [], [], color=rs.MUTED, lw=2.5, ls="--", label="saturating curve (a, b)"
            ),
        ]
    )
    ax[4].legend(handles=handles, loc="center", fontsize=12, frameon=False)
    rs.save(fig, FIG / "fig3_ppo.png")


def figure_sample_size(t: pd.DataFrame, p: pd.DataFrame, params: dict) -> pd.DataFrame:
    """Draw Fig. 4: whether the context scatter is already there at μ's sample size."""
    nc = (
        t[~t.cpg & (t.pos > 100)]
        .merge(p[KEYS + ["ppo"]], on=KEYS)
        .reset_index(drop=True)
    )
    dev = deviations(nc)
    noise = {n: 1 / nc[obs_col(n)].to_numpy() for n in SHOWN}
    num = NUM["fig4"] = {"non-CpG contexts": int(len(nc))}

    # The full data's log(share / ppo): trend in μ, per-context, noise.
    y = np.log(nc[obs_col("all")] / nc.pos / nc.ppo).to_numpy()

    def split(idx):
        yy = y[idx]
        tr, res = trend_residuals(nc.iloc[idx], yy)
        e1 = dev[MU_N][idx]
        tot = yy.var()
        nz = noise["all"][idx].mean()
        _, r1 = scatter_stats(e1, noise[MU_N][idx], res, noise["all"][idx])
        per = res.var() - nz
        return (
            np.array([tr.var(), per * min(r1**2, 1), per * (1 - min(r1**2, 1)), nz])
            / tot
        )

    parts = split(np.arange(len(nc)))
    parts_ci = bootstrap(split, len(nc))
    names = [
        "trend in μ\n(the line's shape)",
        "per context, already\nthere at 1,000 exomes",
        "per context, not\nthere at 1,000 exomes",
        "sampling noise",
    ]
    num["variance split of log(share/ppo)"] = {
        k.replace("\n", " "): [
            round(float(v), 3),
            round(float(lo), 3),
            round(float(hi), 3),
        ]
        for k, v, lo, hi in zip(names, parts, *parts_ci)
    }
    num["SD of log(share/ppo)"] = round(float(np.sqrt(y.var())), 3)

    fig, ax = plt.subplots(2, 2, figsize=(13, 11))
    fig.subplots_adjust(
        wspace=0.35, hspace=0.42, left=0.14, right=0.97, top=0.95, bottom=0.08
    )
    ax = ax.ravel()

    # a. Variance split.
    a = ax[0]
    yy = np.arange(len(names))[::-1]
    a.barh(yy, parts * 100, color=[rs.MUTED, rs.INK, rs.SECONDARY, rs.AXIS], height=0.6)
    a.errorbar(
        parts * 100,
        yy,
        xerr=[(parts - parts_ci[0]) * 100, (parts_ci[1] - parts) * 100],
        fmt="none",
        ecolor=rs.SECONDARY,
        lw=1.2,
        capsize=0,
    )
    for v, hi, yv in zip(parts, parts_ci[1], yy):
        a.text(
            hi * 100 + 2,
            yv,
            f"{v:.0%}" if v >= 0.01 else f"{v:.1%}",
            va="center",
            fontsize=13,
        )
    a.set_yticks(yy)
    a.set_yticklabels(names, fontsize=12)
    a.set_xlim(0, 100)
    a.set_xlabel("share of the context-to-context variance (%)")
    rs.note(
        a,
        f"{len(nc)} non-CpG contexts; SD of\nlog(share / ppo) = {np.sqrt(y.var()):.3f}",
        x=0.97,
        y=0.04,
    )
    a.texts[-1].set_va("bottom")
    rs.panel(a, "a", "What Fig. 3d's scatter is")
    rs.finish(a, grid="x")

    # b. Deviation at 1,000 exomes against the full data.
    b = ax[1]
    e1, ea = np.exp(dev[MU_N]), np.exp(dev["all"])
    lim = (min(e1.min(), ea.min()) * 0.92, max(e1.max(), ea.max()) * 1.08)
    b.plot(lim, lim, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    b.axhline(1, color=rs.GRID, lw=1, zorder=0)
    b.axvline(1, color=rs.GRID, lw=1, zorder=0)
    for sub, g in nc.assign(e1=e1, ea=ea, se=np.sqrt(noise[MU_N])).groupby("sub"):
        b.hlines(
            g.ea,
            g.e1 * np.exp(-1.96 * g.se),
            g.e1 * np.exp(1.96 * g.se),
            color=SUBST_C[sub],
            lw=0.8,
            alpha=0.6,
            zorder=2,
        )
        b.plot(
            g.e1,
            g.ea,
            "o",
            ms=7,
            color=SUBST_C[sub],
            mec="white",
            mew=0.5,
            zorder=3,
            label=sub,
        )
    sd1, r1 = scatter_stats(dev[MU_N], noise[MU_N], dev["all"], noise["all"])
    slope = np.polyfit(dev[MU_N], dev["all"], 1)[0]
    # The 1,000-exome deviations carry counting noise, which flattens a plain fit.
    cov = np.cov(dev[MU_N], dev["all"], ddof=0)[0, 1] - noise["all"].mean()
    slope_nc = cov / (dev[MU_N].var() - noise[MU_N].mean())
    # What the curve's own saturation predicts: d log share / d log rate at
    # each context.
    a_, b_ = params[False]
    xr = a_ + b_ * nc.mu.to_numpy() * 1e8
    elastic = xr * np.exp(-xr) / (1 - np.exp(-xr))
    b.set_xscale("log")
    b.set_yscale("log")
    ticks = [0.6, 0.8, 1, 1.25, 1.5]
    for s in (b.set_xticks, b.set_yticks):
        s(ticks)
    b.set_xticklabels([f"{v:g}" for v in ticks])
    b.set_yticklabels([f"{v:g}" for v in ticks])
    b.minorticks_off()
    b.set_xlim(lim)
    b.set_ylim(lim)
    b.set_xlabel("1,000 exomes: share / trend in μ")
    b.set_ylabel("all exomes: share / trend in μ")
    rs.note(
        b,
        f"r = {r1:.2f}, slope {slope_nc:.2f} (noise removed)\n"
        f"the curve's saturation alone: {elastic.mean():.2f}\ndashed: equal",
        x=0.03,
        y=0.97,
        ha="left",
    )
    b.legend(
        loc="lower right", fontsize=11, ncol=2, handletextpad=0.2, columnspacing=0.8
    )
    rs.panel(b, "b", "Same contexts, same direction")
    rs.finish(b, grid=None)

    # c, d. Scatter and correlation with the full data by sample size.
    stats = {
        n: scatter_stats(dev[n], noise[n], dev["all"], noise["all"]) for n in SHOWN
    }
    cis = {
        n: bootstrap(
            lambda idx, n=n: np.array(
                scatter_stats(
                    dev[n][idx], noise[n][idx], dev["all"][idx], noise["all"][idx]
                )
            ),
            len(nc),
        )
        for n in SHOWN
    }
    for k, (axk, letter, title, ylab) in enumerate(
        [
            (
                ax[2],
                "c",
                "The scatter is there from the start",
                "per-context SD around the\ntrend in μ, beyond noise",
            ),
            (
                ax[3],
                "d",
                "…and is the same scatter",
                "correlation with the full\ndata's (noise removed)",
            ),
        ]
    ):
        ns = SHOWN if k == 0 else SHOWN[:-1]
        xs = np.array([x(n) for n in ns])
        vals = np.array([stats[n][k] for n in ns])
        lo = np.array([cis[n][0][k] for n in ns])
        hi = np.array([cis[n][1][k] for n in ns])
        axk.axvline(MU_N, color=ACCENT, lw=1.2, ls=":", zorder=1)
        axk.text(
            MU_N * 1.1,
            0.03,
            "μ's sample size\n(1,000 genomes)",
            color=rs.SECONDARY,
            fontsize=11,
            transform=axk.get_xaxis_transform(),
            va="bottom",
        )
        axk.vlines(xs, lo, hi, color=rs.INK, lw=1.5, zorder=2)
        axk.plot(xs, vals, "o-", color=rs.INK, ms=7, lw=1, zorder=3)
        axk.set_xscale("log")
        axk.set_xlabel("exomes in the downsample (log scale)")
        axk.set_ylabel(ylab)
        rs.panel(axk, letter, title)
        rs.finish(axk)
    ax[2].set_ylim(0, None)
    ax[3].set_ylim(0.5, 1.05)
    ax[3].set_xlim(ax[2].get_xlim())
    rs.note(ax[2], "last point: all exomes", x=0.97, y=0.97)
    num["by sample size"] = {
        str(n): {
            "SD beyond noise": [
                round(stats[n][0], 3),
                round(float(cis[n][0][0]), 3),
                round(float(cis[n][1][0]), 3),
            ],
            "corr with full": [
                round(stats[n][1], 3),
                round(float(cis[n][0][1]), 3),
                round(float(cis[n][1][1]), 3),
            ],
            "noise SD": round(float(np.sqrt(noise[n].mean())), 3),
        }
        for n in SHOWN
    }
    num["slope of full-data deviation on 1,000-exome deviation"] = round(
        float(slope), 3
    )
    num["slope, noise removed"] = round(float(slope_nc), 3)
    num["curve elasticity: mean, least mutable 9"] = [
        round(float(elastic.mean()), 3),
        round(float(np.sort(elastic)[::-1][:9].mean()), 3),
    ]
    # How much of the per-context error is shared by whole substitution types.
    num["between-type share of per-context variance"] = {}
    for n_ in (MU_N, "all"):
        e_ = pd.Series(dev[n_])
        between = e_.groupby(nc["sub"].to_numpy()).transform("mean").var(ddof=0)
        num["between-type share of per-context variance"][str(n_)] = round(
            float(between / (e_.var(ddof=0) - noise[n_].mean())), 3
        )
    # The trend in μ's share once substitution type is allowed for.
    lm_ = np.log(nc.mu.to_numpy())
    x0 = np.column_stack([np.ones(len(nc)), lm_, lm_**2])
    types = pd.get_dummies(nc["sub"], drop_first=True).to_numpy(float)

    def r2(xm):
        r = y - xm @ np.linalg.lstsq(xm, y, rcond=None)[0]
        return 1 - r.var() / y.var()

    num["trend share: alone, beyond substitution type"] = [
        round(float(r2(x0)), 3),
        round(
            float(
                r2(np.column_stack([x0, types]))
                - r2(np.column_stack([x0[:, :1], types]))
            ),
            3,
        ),
    ]
    # A>T's deviation from the trend at each size (does saturation shrink it?).
    num["A>T mean deviation from the trend, 1,000 and all exomes"] = [
        round(float(np.exp(dev[n_][(nc["sub"] == "A>T").to_numpy()].mean())), 3)
        for n_ in (MU_N, "all")
    ]
    # How close to proportional the share is at small sample sizes (non-CpG).
    num["log-log slope of share on mu"] = {
        str(n): round(
            float(np.polyfit(np.log(nc.mu), np.log(nc[obs_col(n)] / nc.pos), 1)[0]), 3
        )
        for n in SHOWN
    }
    rs.save(fig, FIG / "fig4_sample_size.png")
    return nc


def figure_d_by_n(t: pd.DataFrame) -> None:
    """Fig. 5: D(−μ) by exome sample size under each fit."""
    rng = np.random.default_rng(1)
    fig, a = plt.subplots(figsize=(8.5, 5.5))
    fig.subplots_adjust(left=0.13, right=0.97, top=0.9, bottom=0.17)
    num = NUM["fig5_d_by_n"] = {}
    xs = np.array([x(n) for n in SHOWN])
    for j, (k, (label, col, marker, fn)) in enumerate(FITS.items()):
        vals, lo, hi = [], [], []
        for n in SHOWN:
            vals.append(d_minus_mu(t, n, fn(t, n)))
            reps = []
            for _ in range(N_POIS):
                o = rng.poisson(t[obs_col(n)].to_numpy())
                tb = t.assign(**{obs_col(n): o})
                reps.append(d_minus_mu(tb, n, fn(tb, n), o))
            lo.append(np.percentile(reps, 2.5))
            hi.append(np.percentile(reps, 97.5))
        off = xs * (1.06 ** (j - 1))
        a.vlines(off, lo, hi, color=col, lw=1.5, zorder=2)
        a.plot(
            off,
            vals,
            marker,
            ls={"line": "-", "curve": "--", "proportional": ":"}[k],
            color=col,
            ms=7,
            lw=1.2,
            label=label,
            zorder=3,
            mfc="white" if k == "proportional" else col,
            mew=1.5,
        )
        num[k] = {
            str(n): [round(v, 3), round(float(l_), 3), round(float(h_), 3)]
            for n, v, l_, h_ in zip(SHOWN, vals, lo, hi)
        }
    a.axhline(0, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    a.axvline(MU_N, color=ACCENT, lw=1.2, ls=":", zorder=1)
    a.text(
        MU_N * 1.1,
        0.97,
        "μ's sample size",
        color=rs.SECONDARY,
        fontsize=11,
        transform=a.get_xaxis_transform(),
        va="top",
    )
    a.set_xscale("log")
    a.set_xlabel("exomes in the downsample (log scale; last point: all)")
    a.set_ylabel("D(−μ), synonymous training sites")
    a.legend(loc="lower left", fontsize=12)
    a.set_title("D(−μ) by sample size", loc="left")
    rs.finish(a)
    rs.save(fig, FIG / "fig5_d_by_sample_size.png")


def figure_rates(nc: pd.DataFrame, dnm: pd.DataFrame, rl: pd.DataFrame) -> None:
    """Fig. 6: is μ off, or the exomes? Exomes, DNMs and Roulette against μ."""
    d = nc.merge(dnm, on=CTX, how="left").merge(rl, on=CTX, how="left")
    d[["dnm_ASD", "dnm_DDD"]] = d[["dnm_ASD", "dnm_DDD"]].fillna(0)
    assert d.roulette.notna().all()
    d["e_ex"] = d.pos * d.mu
    d["e_dn"] = d.pos_all * d.mu
    d["rl_w"] = d.pos * d.roulette
    tot = {
        "exome": d[obs_col(MU_N)].sum() / d.e_ex.sum(),
        "DDD": d.dnm_DDD.sum() / d.e_dn.sum(),
        "ASD": d.dnm_ASD.sum() / d.e_dn.sum(),
        "roulette": d.rl_w.sum() / d.e_ex.sum(),
    }
    rows = []
    for sub, g in d.groupby("sub"):
        r = {"sub": sub, "contexts": len(g), "sites": int(g.pos.sum())}
        for k, (o, e) in {
            "exome": (g[obs_col(MU_N)].sum(), g.e_ex.sum()),
            "DDD": (g.dnm_DDD.sum(), g.e_dn.sum()),
            "ASD": (g.dnm_ASD.sum(), g.e_dn.sum()),
        }.items():
            lo, hi = poisson_ci(o, e * tot[k])
            r |= {k: o / e / tot[k], f"{k}_lo": lo, f"{k}_hi": hi, f"{k}_n": int(o)}
        r["roulette"] = g.rl_w.sum() / g.e_ex.sum() / tot["roulette"]
        rows.append(r)
    s = pd.DataFrame(rows)
    NUM["fig6"] = {
        "by substitution type": s.round(3).to_dict(orient="records"),
        "DNMs": {k: int(d[f"dnm_{k}"].sum()) for k in ("ASD", "DDD")},
    }

    fig, ax = plt.subplots(
        1, 2, figsize=(13, 5.8), gridspec_kw={"width_ratios": [1.25, 1]}
    )
    fig.subplots_adjust(wspace=0.3, left=0.08, right=0.97, top=0.92, bottom=0.33)
    a = ax[0]
    a.axhline(1, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    for j, (k, (label, col, marker, filled)) in enumerate(SOURCES.items()):
        xs = np.arange(len(s)) + (j - 1.5) * 0.17
        top = 1.5
        if f"{k}_lo" in s:
            a.vlines(
                xs,
                s[f"{k}_lo"],
                np.minimum(s[f"{k}_hi"], top),
                color=col,
                lw=1.5,
                zorder=2,
            )
        a.plot(
            xs,
            np.minimum(s[k], top),
            marker,
            ms=8,
            color=col,
            mfc=col if filled else "white",
            mew=1.5,
            ls="",
            label=label,
            zorder=3,
        )
        # Values above the axis (ASD A>C) are pinned to the top and labelled.
        for x_, v in zip(xs, s[k]):
            if v > top:
                a.annotate(
                    f"{v:.2f}",
                    (x_, top),
                    xytext=(x_ + 0.12, top - 0.06),
                    fontsize=10.5,
                    color=col,
                    ha="left",
                    va="center",
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1),
                )
    a.set_xticks(range(len(s)))
    a.set_xticklabels(
        [f"{r['sub']}\n{r.DDD_n:,}\n{r.ASD_n:,}" for _, r in s.iterrows()], fontsize=11
    )
    for lab, sub in zip(a.get_xticklabels(), s["sub"]):
        lab.set_color(SUBST_C[sub])
    rs.note(a, "DNMs under each type:\nDDD, then ASD", x=0.98, y=0.97)
    a.set_ylim(0.6, 1.55)
    a.set_xlim(-0.6, len(s) - 0.4)
    a.set_ylabel("rate relative to μ\n(each source's total = 1)")
    a.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.2),
        ncol=2,
        fontsize=12,
        frameon=False,
    )
    rs.panel(a, "a", "By substitution type, non-CpG sites")
    rs.finish(a)

    # b. Per context: Roulette's exonic mean against the exomes at 1,000 samples.
    b = ax[1]
    d["ex_r"] = d[obs_col(MU_N)] / d.e_ex / tot["exome"]
    d["rl_r"] = d.roulette / d.mu / tot["roulette"]
    ci = np.array(
        [poisson_ci(o, e * tot["exome"]) for o, e in zip(d[obs_col(MU_N)], d.e_ex)]
    )
    lim = (
        min(d.ex_r.min(), d.rl_r.min()) * 0.9,
        max(d.ex_r.max(), d.rl_r.max()) * 1.1,
    )
    b.plot(lim, lim, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    for sub, g in d.assign(lo=ci[:, 0], hi=ci[:, 1]).groupby("sub"):
        b.vlines(g.rl_r, g.lo, g.hi, color=SUBST_C[sub], lw=0.8, alpha=0.6, zorder=2)
        b.plot(
            g.rl_r,
            g.ex_r,
            "o",
            ms=7,
            color=SUBST_C[sub],
            mec="white",
            mew=0.5,
            zorder=3,
        )
    lx, ly = np.log(d.rl_r), np.log(d.ex_r)
    nz = np.mean(1 / d[obs_col(MU_N)])
    r = np.cov(lx, ly)[0, 1] / np.sqrt(lx.var() * (ly.var() - nz))
    slope = np.polyfit(lx, ly, 1)[0]
    b.set_xscale("log")
    b.set_yscale("log")
    ticks = [0.6, 0.8, 1, 1.25, 1.5]
    for s_, l_ in (
        (b.set_xticks, b.set_xticklabels),
        (b.set_yticks, b.set_yticklabels),
    ):
        s_(ticks)
        l_([f"{v:g}" for v in ticks])
    b.minorticks_off()
    b.set_xlim(lim)
    b.set_ylim(lim)
    b.set_xlabel("Roulette, mean over exonic\nsynonymous sites / μ")
    b.set_ylabel("1,000 exomes: share / μ")
    # Within substitution types: take out each type's mean, then correlate.
    wx = lx - lx.groupby(d["sub"]).transform("mean")
    wy = ly - ly.groupby(d["sub"]).transform("mean")
    r_within = np.cov(wx, wy)[0, 1] / np.sqrt(wx.var() * (wy.var() - nz))
    rs.note(
        b,
        f"{len(d)} contexts; dashed: equal\nr = {r:.2f}, within types {r_within:.2f}\n"
        f"(noise removed); slope {slope:.2f}",
        x=0.03,
        y=0.97,
        ha="left",
    )
    rs.panel(b, "b", "Per context: Roulette")
    rs.finish(b, grid=None)
    NUM["fig6"] |= {
        "roulette per-context r": round(float(r), 3),
        "roulette within-type r": round(float(r_within), 3),
        "A>C share of synonymous non-CpG DNMs, DDD and ASD": [
            round(
                float(d.loc[d["sub"] == "A>C", f"dnm_{k}"].sum() / d[f"dnm_{k}"].sum()),
                4,
            )
            for k in ("DDD", "ASD")
        ],
        "roulette slope": round(float(slope), 3),
    }
    rs.save(fig, FIG / "fig6_rates.png")


def wrong_order(lm: np.ndarray, ls: np.ndarray) -> tuple:
    """
    Share of context pairs whose share observed is in the opposite order to their μ.

    :param lm: log μ of each context.
    :param ls: log share observed of each context.
    :return: The share wrong and the number of pairs in each ``RATIO_BINS`` bin (pairs
        with the same μ, as from a resampled context with itself, are left out).
    """
    i, j = np.triu_indices(len(lm), 1)
    d = lm[i] - lm[j]
    keep = d != 0
    wrong = np.sign(d[keep]) != np.sign((ls[i] - ls[j])[keep])
    b = np.digitize(np.exp(np.abs(d[keep])), RATIO_BINS) - 1
    k = len(RATIO_BINS) - 1
    n = np.bincount(b, minlength=k)[:k]
    w = np.bincount(b, weights=wrong, minlength=k)[:k]
    return np.where(n > 0, w / np.maximum(n, 1), np.nan), n


def figure_order(nc: pd.DataFrame) -> None:
    """Draw Fig. 7: μ's order of contexts, and what a constant per-context error predicts."""
    rng = np.random.default_rng(2)
    lm = np.log(nc.mu.to_numpy())
    num = NUM["fig7"] = {}
    fig, ax = plt.subplots(
        1, 2, figsize=(13, 5.8), gridspec_kw={"width_ratios": [1, 1.15]}
    )
    fig.subplots_adjust(wspace=0.3, left=0.08, right=0.97, top=0.9, bottom=0.16)

    # a. Share observed against μ at 1,000 exomes and in the full data.
    a = ax[0]
    for n, filled, lab in ((MU_N, False, "1,000 exomes"), ("all", True, "all exomes")):
        o = nc[obs_col(n)].to_numpy(float)
        ls = np.log(o / nc.pos.to_numpy())
        _, res = trend_residuals(nc, ls)
        noise = np.mean(1 / o)
        r2 = 1 - (res.var() - noise) / (ls.var() - noise)

        def r2_of(idx, ls=ls, o=o):
            _, rr = trend_residuals(nc.iloc[idx], ls[idx])
            nz = np.mean(1 / o[idx])
            return 1 - (rr.var() - nz) / (ls[idx].var() - nz)

        lo_, hi_ = bootstrap(r2_of, len(nc))
        num[f"R2 of log share on log mu, {n}"] = [
            round(float(r2), 3),
            round(float(lo_), 3),
            round(float(hi_), 3),
        ]
        for sub, g in nc.assign(share=np.exp(ls)).groupby("sub"):
            a.plot(
                g.mu * 1e8,
                g.share,
                "o",
                ms=6,
                color=SUBST_C[sub],
                mfc=SUBST_C[sub] if filled else "white",
                mew=1.2,
                zorder=3,
            )
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("mutation rate μ (× 10⁻⁸, log scale)")
    a.set_ylabel("share of possible sites observed\n(log scale)")
    rs.note(
        a,
        f"{len(nc)} non-CpG contexts\nμ spans {nc.mu.max() / nc.mu.min():.1f}-fold\n"
        "hollow: 1,000 exomes\nfilled: all exomes\nvariance explained by μ:\n"
        + "\n".join(
            f"{lab_}: {v[0]:.0%} ({v[1]:.0%}–{v[2]:.0%})"
            for lab_, v in (
                ("1,000", num[f"R2 of log share on log mu, {MU_N}"]),
                ("all", num["R2 of log share on log mu, all"]),
            )
        ),
        x=0.03,
        y=0.61,
        ha="left",
    )
    rs.panel(a, "a", "μ's range is large")
    rs.finish(a, grid=None)

    # b. Pairs in the wrong order, by how far apart μ puts them.
    b = ax[1]
    centers = np.arange(len(RATIO_BINS) - 1)
    b.axhline(50, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    b.text(
        centers[-1] + 0.3,
        51,
        "μ says nothing about order",
        ha="right",
        va="bottom",
        fontsize=11,
        color=rs.SECONDARY,
    )
    for j, (n, col, mk, lab) in enumerate(
        ((MU_N, rs.MUTED, "o", "1,000 exomes"), ("all", rs.INK, "s", "all exomes"))
    ):
        o = nc[obs_col(n)].to_numpy(float)
        ls = np.log(o / nc.pos.to_numpy())
        w, npairs = wrong_order(lm, ls)
        boot = np.array(
            [
                wrong_order(lm[idx], ls[idx])[0]
                for idx in rng.integers(0, len(nc), (N_POIS, len(nc)))
            ]
        )
        lo, hi = np.nanpercentile(boot, [2.5, 97.5], axis=0)
        fit, _ = trend_residuals(nc, ls)
        sims = np.array(
            [
                wrong_order(
                    lm,
                    np.log(
                        np.maximum(rng.poisson(np.exp(fit) * nc.pos.to_numpy()), 0.5)
                        / nc.pos.to_numpy()
                    ),
                )[0]
                for _ in range(N_POIS)
            ]
        ).mean(axis=0)
        xs = centers + (j - 0.5) * 0.12
        b.vlines(xs, lo * 100, hi * 100, color=col, lw=1.5, zorder=2)
        b.plot(xs, w * 100, mk + "-", color=col, ms=8, lw=1.2, label=lab, zorder=3)
        b.plot(
            xs,
            sims * 100,
            mk + ":",
            color=col,
            ms=6,
            mfc="white",
            lw=1,
            zorder=3,
            label=f"{lab}, noise alone",
        )
        num[f"wrong order, {n}"] = {
            f"{lo_:g}-{hi_:g}": [round(float(v) * 100, 1), round(float(s_) * 100, 1)]
            for lo_, hi_, v, s_ in zip(RATIO_BINS[:-1], RATIO_BINS[1:], w, sims)
        }
        if n == "all":
            # What one constant per-context error (Fig. 4c's SD) predicts, with no
            # dependence on how far apart two contexts are.
            sd_ = NUM["fig4"]["by sample size"]["all"]["SD beyond noise"][0]
            const = np.array(
                [
                    wrong_order(lm, fit + rng.normal(0, sd_, len(nc)))[0]
                    for _ in range(N_POIS)
                ]
            ).mean(axis=0)
            b.plot(
                centers,
                const * 100,
                "--",
                color=rs.SECONDARY,
                lw=1.5,
                zorder=2,
                label=f"a constant {sd_:.0%} error per context",
            )
            num["wrong order, constant error"] = [
                round(float(v) * 100, 1) for v in const
            ]
        num["pairs per bin"] = npairs.tolist()
    labels = [f"{lo_:g}–{hi_:g}" for lo_, hi_ in zip(RATIO_BINS[:-2], RATIO_BINS[1:-1])]
    labels.append(f"> {RATIO_BINS[-2]:g}")
    b.set_xticks(centers)
    b.set_xticklabels([f"{lab}\n{n:,}" for lab, n in zip(labels, npairs)], fontsize=12)
    b.set_xlim(-0.5, centers[-1] + 0.5)
    b.set_ylim(0, 60)
    b.set_xlabel("ratio of the two contexts' μ (larger / smaller); pairs below")
    b.set_ylabel("context pairs in the wrong order (%)")
    b.legend(loc="center right", bbox_to_anchor=(1, 0.55), fontsize=11)
    rs.panel(b, "b", "Close neighbours: often the wrong way")
    rs.finish(b)
    rs.save(fig, FIG / "fig7_order.png")


def figure_sets(nc: pd.DataFrame) -> None:
    """Draw Fig. 8: sets of contexts and genes, and the held-out test."""
    rng = np.random.default_rng(3)
    gl = json.load(open(GENE_LEVEL))
    num = NUM["fig8"] = {}
    fig, ax = plt.subplots(
        1, 2, figsize=(13, 5.8), gridspec_kw={"width_ratios": [1, 1.1]}
    )
    fig.subplots_adjust(wspace=0.32, left=0.08, right=0.97, top=0.9, bottom=0.2)

    # a. Error in a set's expected count against how many contexts it spans.
    a = ax[0]
    e = deviations(nc)["all"]
    w = (nc.pos * nc[obs_col("all")] / nc.pos).to_numpy(float)
    r = np.exp(e) / (np.exp(e) * w).sum() * w.sum()
    sds, los, his = [], [], []
    for k in SET_SIZES:
        errs = []
        for _ in range(N_SETS if k < len(nc) else 1):
            idx = rng.choice(len(nc), k, replace=False)
            errs.append((r[idx] * w[idx]).sum() / w[idx].sum() - 1)
        errs = np.abs(np.array(errs))
        sds.append(np.sqrt(np.mean(errs**2)))
        los.append(np.percentile(errs, 50))
        his.append(np.percentile(errs, 90))
    sds, los, his = (np.array(v) * 100 for v in (sds, los, his))
    a.fill_between(SET_SIZES, los, his, color=rs.GRID, lw=0, zorder=1, label="")
    a.plot(SET_SIZES, sds, "o-", color=rs.INK, ms=7, lw=1.2, zorder=3)
    a.text(
        SET_SIZES[1] * 1.1,
        sds[1] + 0.6,
        "RMS error",
        fontsize=12,
        color=rs.INK,
        va="bottom",
    )
    a.text(
        SET_SIZES[4],
        his[4] + 0.4,
        "median to 90th\npercentile",
        fontsize=11,
        color=rs.SECONDARY,
        va="bottom",
    )
    move = gl["gene_move"]
    for g in ("lof", "syn", "mis"):
        col, _, ls_ = GROUP_STYLE[g]
        v = move[g]["per_context_vs_curves_sd"] * 100
        a.axhline(
            v,
            color=col,
            lw=1.5,
            ls=ls_,
            zorder=2,
            label=f"{rs.GROUP_LABEL[g]}: {v:.1f}% "
            f"(Poisson {move[g]['poisson_sd_median'] * 100:.1f}%)",
        )
    a.legend(
        loc="upper right",
        fontsize=11,
        title="genes: SD of the change\n(median gene's Poisson SD)",
        title_fontsize=11,
    )
    a.set_xscale("log")
    a.set_xticks(SET_SIZES)
    a.set_xticklabels([str(k) for k in SET_SIZES])
    a.minorticks_off()
    a.set_ylim(0, None)
    a.set_xlabel("contexts in the set (random, expected-weighted)")
    a.set_ylabel("error in the set's expected count (%)")
    rs.panel(a, "a", "Genes average it out; small sets don't")
    rs.finish(a)
    num["set error RMS (%)"] = dict(zip(map(str, SET_SIZES), np.round(sds, 2).tolist()))
    num["genes, per-context levels vs curves, SD (%)"] = {
        g: round(move[g]["per_context_vs_curves_sd"] * 100, 2) for g in move
    }
    num["genes, median Poisson SD (%)"] = {
        g: round(move[g]["poisson_sd_median"] * 100, 1) for g in move
    }

    # b. Held-out context O/E spread by model, fit on synonymous sites, for both splits.
    b = ax[1]
    xs = np.arange(len(PARAMS))
    for j, g in enumerate(("syn", "mis", "lof")):
        col, mk, ls_ = GROUP_STYLE[g]
        for split, (slab, filled) in SPLITS.items():
            held = gl["held_out"][split]
            vals = [held[f"{g} | {m} | context_sd"] for m in PARAMS]
            b.plot(
                xs + (j - 1) * 0.12 + (0.04 if not filled else -0.04),
                vals,
                mk,
                ls=ls_ if filled else "",
                color=col,
                mfc=col if filled else "white",
                mew=1.5,
                ms=8,
                lw=1.2,
                label=rs.GROUP_LABEL[g] if filled else None,
                zorder=3,
            )
            num[f"held-out context SD, {g}, {split}"] = dict(
                zip(PARAMS, [round(v, 3) for v in vals])
            )
    b.set_xticks(xs)
    b.set_xticklabels(PARAMS.values(), fontsize=12)
    b.set_ylim(0, None)
    b.set_ylabel("held-out context O/E spread (SD)")
    b.legend(loc="center right", bbox_to_anchor=(1, 0.62), fontsize=12)
    rs.note(
        b,
        "fit on synonymous sites in one half,\nscored on the other; filled: halves\n"
        "of the genes, open: odd/even\nchromosomes (parameters in brackets)",
        x=0.03,
        y=0.04,
        ha="left",
    )
    b.texts[-1].set_va("bottom")
    rs.panel(b, "b", "Synonymous levels don't carry over")
    rs.finish(b)
    rs.save(fig, FIG / "fig8_sets_missense.png")


def load_mutation_rate() -> pd.DataFrame:
    """Load the mutation rate Table's rows, with the substitution label."""
    mr = pd.read_csv(MUTATION_RATE, sep="\t")
    mr["sub"] = np.where(mr.cpg, "CpG C>T", mr.ref + ">" + mr.alt)
    return mr


def tile(ax, x, y, letter, fc, ec=None, size=0.9, fs=16, tc="white", lw=0) -> None:
    """Draw one base as a rounded square with its letter."""
    ax.add_patch(
        FancyBboxPatch(
            (x - size / 2, y - size / 2),
            size,
            size,
            boxstyle="round,pad=0,rounding_size=0.12",
            fc=fc,
            ec=ec or fc,
            lw=lw,
        )
    )
    ax.text(
        x, y, letter, ha="center", va="center", fontsize=fs, color=tc, fontweight="bold"
    )


def abstract_change(a) -> None:
    """Fig. 1a: every base can change three ways; a context is a base with its neighbours."""
    a.set_xlim(-0.2, 9)
    a.set_ylim(-0.3, 6.2)
    a.axis("off")
    seq = "GCAAATCG"
    for i, b in enumerate(seq):
        fc = ACCENT if i == 3 else rs.SECONDARY if i in (2, 4) else rs.GRID
        tile(
            a, 0.5 + i * 1.1, 4.6, b, fc, tc=rs.SECONDARY if fc == rs.GRID else "white"
        )
    a.add_patch(
        FancyBboxPatch(
            (2.12, 3.97),
            3.36,
            1.26,
            boxstyle="round,pad=0,rounding_size=0.2",
            fc="none",
            ec=ACCENT,
            lw=2.5,
        )
    )
    x0 = 0.5 + 3 * 1.1
    a.text(
        x0,
        5.55,
        "context: AAA",
        ha="center",
        fontsize=13,
        color=ACCENT,
        fontweight="bold",
    )
    for k, (alt, sub) in enumerate((("C", "A>C"), ("G", "A>G"), ("T", "A>T"))):
        xa = x0 + (k - 1) * 1.6
        a.annotate(
            "",
            (xa, 2.0),
            (x0, 4.0),
            arrowprops=dict(arrowstyle="-|>", color=rs.SECONDARY, lw=1.5),
        )
        tile(a, xa, 1.45, alt, SUBST_C[sub])
        a.text(
            xa,
            0.55,
            sub,
            ha="center",
            fontsize=12,
            color=SUBST_C[sub],
            fontweight="bold",
        )
    a.text(
        x0,
        -0.25,
        "3 possible SNVs at every base",
        ha="center",
        fontsize=12,
        color=rs.SECONDARY,
    )


def abstract_sites(a) -> None:
    """Fig. 1b: keep intronic and intergenic sites that are well covered and not conserved."""
    a.set_xlim(-2.4, 10)
    a.set_ylim(-0.4, 6.2)
    a.axis("off")
    x = np.linspace(0, 10, 400)
    exons = [(1.6, 2.4), (4.3, 4.9), (7.0, 7.9)]
    in_exon = np.zeros_like(x, dtype=bool)
    for lo, hi in exons:
        in_exon |= (x >= lo) & (x <= hi)
    rng = np.random.default_rng(7)
    gerp = 0.15 + 0.15 * rng.random(len(x))
    gerp[in_exon] += 0.7
    conserved = (x > 5.6) & (x < 6.1)
    gerp[conserved] += 0.6
    depth = 0.55 + 0.05 * np.sin(3 * x)
    low = (x > 8.6) & (x < 9.3)
    depth[low] = 0.12
    ok = ~in_exon & ~conserved & ~low
    # Conservation.
    a.vlines(
        x[::4],
        4.4,
        4.4 + gerp[::4],
        color=np.where(gerp[::4] > 0.6, rs.INK, rs.AXIS),
        lw=1.5,
    )
    a.text(
        -0.2,
        4.7,
        "conservation",
        ha="right",
        va="center",
        fontsize=11.5,
        color=rs.SECONDARY,
    )
    # Genome depth, with the 15–60 band.
    a.add_patch(
        FancyBboxPatch(
            (0, 2.95), 10, 0.75, boxstyle="square,pad=0", fc=rs.GRID, ec="none"
        )
    )
    a.plot(x, 2.8 + depth * 1.5, color=rs.INK, lw=1.5)
    a.text(
        -0.2,
        3.3,
        "genome depth\n(band: 15–60)",
        ha="right",
        va="center",
        fontsize=11.5,
        color=rs.SECONDARY,
    )
    # Gene model.
    a.plot([0, 10], [1.9, 1.9], color=rs.SECONDARY, lw=1.5)
    for lo, hi in exons:
        a.add_patch(
            FancyBboxPatch(
                (lo, 1.6), hi - lo, 0.6, boxstyle="square,pad=0", fc=rs.INK, ec="none"
            )
        )
    a.text(
        -0.2,
        1.9,
        "exons, introns",
        ha="right",
        va="center",
        fontsize=11.5,
        color=rs.SECONDARY,
    )
    # Kept.
    edges = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    for lo, hi in zip(edges[::2], edges[1::2]):
        a.add_patch(
            FancyBboxPatch(
                (x[lo], 0.45),
                x[hi - 1] - x[lo],
                0.55,
                boxstyle="square,pad=0",
                fc=rs.SECONDARY,
                ec="none",
            )
        )
    a.text(
        -0.2,
        0.72,
        "kept",
        ha="right",
        va="center",
        fontsize=12,
        color=rs.SECONDARY,
        fontweight="bold",
    )
    for xm, lab in ((2.0, "coding"), (5.85, "conserved"), (8.95, "low depth")):
        a.text(
            xm,
            -0.2,
            lab,
            ha="center",
            fontsize=10.5,
            color=rs.SECONDARY,
            style="italic",
        )


def abstract_genomes(a) -> None:
    """Fig. 1c: in the 1,000-genome downsample, which sites count as seen."""
    a.set_xlim(-2.2, 10.2)
    a.set_ylim(-1.9, 10.6)
    a.axis("off")
    rows = 12
    cols = [
        ([], False, "not\nseen", False),
        ([3], False, "seen", False),
        ([1, 6, 9], False, "seen", False),
        ([0, 2, 3, 5, 6, 8, 9, 11], False, "AC\n> 5", True),
        ([4, 7], True, "fails\nQC", True),
    ]
    for j, (carriers, failed, lab, dropped) in enumerate(cols):
        xc = 0.6 + j * 2.1
        col = rs.SECONDARY if dropped or lab.startswith("not") else ACCENT
        if dropped:
            a.add_patch(
                FancyBboxPatch(
                    (xc - 0.75, -0.35),
                    1.5,
                    rows * 0.8 + 0.2,
                    boxstyle="round,pad=0,rounding_size=0.2",
                    fc=rs.GRID,
                    ec="none",
                )
            )
        for r in range(rows):
            y = r * 0.8 + 0.2
            if r in carriers:
                a.plot(
                    xc,
                    y,
                    "X" if failed else "o",
                    ms=11,
                    color=ACCENT,
                    mec=rs.INK if failed else "white",
                    mew=0.8,
                )
            else:
                a.plot(xc, y, "o", ms=8, color=rs.GRID, mec=rs.AXIS, mew=0.6)
        a.text(xc, -0.7, lab, ha="center", va="top", fontsize=11, color=col)
    a.text(
        -0.6,
        rows * 0.4,
        "1,000 genomes\n(of 76,156)",
        ha="center",
        va="center",
        rotation=90,
        fontsize=11.5,
        color=rs.SECONDARY,
    )
    a.text(
        4.8,
        rows * 0.8 + 0.45,
        "five example sites; shaded: dropped",
        ha="center",
        fontsize=11.5,
        color=rs.SECONDARY,
    )


def waffle(a, x0, y0, n_on, colour, cols=40, rows=25, cell=0.25) -> None:
    """Draw 1,000 squares with ``n_on`` filled in ``colour``."""
    k = 0
    for r in range(rows):
        for c in range(cols):
            on = k < n_on
            a.add_patch(
                FancyBboxPatch(
                    (x0 + c * cell, y0 + (rows - 1 - r) * cell),
                    cell * 0.82,
                    cell * 0.82,
                    boxstyle="square,pad=0",
                    fc=colour if on else rs.GRID,
                    ec="none",
                )
            )
            k += 1


def abstract_share(a, mr: pd.DataFrame) -> None:
    """Fig. 1d: the share seen per context, least and most mutable."""
    a.set_xlim(-0.3, 21.5)
    a.set_ylim(-2.4, 8.4)
    a.axis("off")
    ex = mr.set_index(KEYS).loc[EXAMPLE]
    top = mr.loc[mr.mu_global.idxmax()]
    for x0, row, col, name in (
        (0, ex, SUBST_C["A>C"], "AAA, A>C"),
        (11.2, top, METH_GREY[2], f"{top.context}, CpG C>T (m2)"),
    ):
        share = row.obs_global / row.possible
        waffle(a, x0, 0.2, int(round(share * 1000)), col)
        a.text(x0, 6.85, name, fontsize=13, fontweight="bold", color=col)
        a.text(
            x0,
            -0.3,
            f"{row.obs_global:,} seen of {row.possible:,}\n= {share:.2%} of sites",
            va="top",
            fontsize=11.5,
        )
    a.text(
        10.6,
        7.95,
        "each square = 1 in 1,000 possible SNVs of that context",
        ha="center",
        fontsize=11.5,
        color=rs.SECONDARY,
    )


def abstract_scale(a, mr: pd.DataFrame, scale: float) -> None:
    """Fig. 1e: one factor turns every context's share into μ."""
    order = NON_CPG + ["CpG C>T"]
    d = mr.assign(share=mr.obs_global / mr.possible)
    for i, sub in enumerate(order):
        g = d[d["sub"] == sub]
        for m, gm in g.groupby("methylation_level"):
            col, ms = style(sub, m)
            a.plot(
                gm.share * 100,
                np.full(len(gm), -i),
                "o",
                ms=ms,
                color=col,
                mec="white",
                mew=0.5,
                zorder=3,
            )
    ex = d.set_index(KEYS).loc[EXAMPLE]
    a.plot(
        ex.share * 100,
        -order.index("A>C"),
        "o",
        ms=13,
        mfc="none",
        mec=ACCENT,
        mew=2,
        zorder=4,
    )
    a.annotate(
        f"AAA, A>C: {ex.share:.3%} → μ = {ex.mu_global * 1e9:.2f} × 10⁻⁹",
        (ex.share * 100, -order.index("A>C")),
        xytext=(0.75, 0.0),
        va="center",
        fontsize=11.5,
        color=ACCENT,
        arrowprops=dict(arrowstyle="-", color=ACCENT, lw=1, shrinkA=2, shrinkB=8),
    )
    a.legend(
        handles=[
            plt.Line2D(
                [],
                [],
                ls="",
                marker="o",
                ms=8,
                color=METH_GREY[m],
                mec="white",
                label=f"m{m}",
            )
            for m in (0, 1, 2)
        ],
        title="CpG methylation",
        loc="center right",
        bbox_to_anchor=(1, 0.35),
        fontsize=10.5,
        title_fontsize=10.5,
        ncol=3,
        handletextpad=0.1,
        columnspacing=0.6,
    )
    a.set_xscale("log")
    a.set_yticks([-i for i in range(len(order))])
    a.set_yticklabels(order, fontsize=11.5)
    for lab, sub in zip(a.get_yticklabels(), order):
        lab.set_color(SUBST_C.get(sub, METH_GREY[2]))
    a.set_ylim(-len(order) + 0.4, 0.6)
    a.set_xlabel("share seen in the 1,000 genomes (%)")
    sec = a.secondary_xaxis(
        "top",
        functions=(lambda p: p / 100 * scale * 1e8, lambda m: m / (scale * 1e8) * 100),
    )
    sec.set_xlabel("μ (× 10⁻⁸ per base per generation)", fontsize=13)
    for side in ("top", "right"):
        a.spines[side].set_visible(False)
    sec.spines["top"].set_visible(True)
    sec.spines["top"].set_color(rs.AXIS)


def figure_mu_schematic(mr: pd.DataFrame) -> None:
    """Draw Fig. 1: how μ is computed, as an illustrated abstract."""
    ex = mr.set_index(KEYS).loc[EXAMPLE]
    bases = mr.possible.sum() / 3
    seen = mr.obs_global.sum()
    scale = TOTAL_MU / (seen / bases)
    share = ex.obs_global / ex.possible
    assert abs(share * scale / ex.mu_global - 1) < 1e-4
    NUM["fig1"] = {
        "bases": int(bases),
        "possible SNVs": int(mr.possible.sum()),
        "seen in 1,000 genomes": int(seen),
        "scale factor": float(f"{scale:.4g}"),
        "example": {
            "possible": int(ex.possible),
            "seen": int(ex.obs_global),
            "share": float(f"{share:.4g}"),
            "mu": float(f"{ex.mu_global:.4g}"),
        },
    }
    fig = plt.figure(figsize=(13, 11))
    grid = fig.add_gridspec(
        2,
        6,
        height_ratios=[1, 1.05],
        hspace=0.62,
        wspace=0.6,
        left=0.03,
        right=0.98,
        top=0.95,
        bottom=0.1,
    )
    axes = {
        "a": fig.add_subplot(grid[0, 0:2]),
        "b": fig.add_subplot(grid[0, 2:4]),
        "c": fig.add_subplot(grid[0, 4:6]),
        "d": fig.add_subplot(grid[1, 0:3]),
        "e": fig.add_subplot(grid[1, 3:6]),
    }
    abstract_change(axes["a"])
    abstract_sites(axes["b"])
    abstract_genomes(axes["c"])
    abstract_share(axes["d"], mr)
    abstract_scale(axes["e"], mr, scale)
    titles = {
        "a": "Every possible change",
        "b": "Keep neutral sites",
        "c": "Look in 1,000 genomes",
        "d": "Share seen, per context",
        "e": "One factor turns shares into μ",
    }
    for k, ax_ in axes.items():
        rs.panel(ax_, k, titles[k], pad={"d": 60, "e": 28}.get(k, 10))
    notes = {
        "b": f"intronic or intergenic, genome depth 15–60,\nGERP −3.99 to 2.66: "
        f"{bases / 1e9:.2f} billion bases",
        "c": f"{seen / 1e6:.1f} million SNVs seen in all,\nan allele count of 1–5",
        "e": f"μ = share (as a fraction) × {scale * 1e7:.2f} × 10⁻⁷ for every\n"
        "context, so the average over all bases is 1.2 × 10⁻⁸; ratios don't change",
    }
    for k, txt in notes.items():
        axes[k].text(
            0.5,
            -0.02 if k != "e" else -0.17,
            txt,
            transform=axes[k].transAxes,
            ha="center",
            va="top",
            fontsize=11.5,
            color=rs.SECONDARY,
        )
    for x_ in (0.315, 0.655):
        fig.text(x_, 0.972, "→", fontsize=26, color=rs.MUTED, ha="center", va="center")
    rs.save(fig, FIG / "fig1_mu_abstract.png")


def figure_mu_data(mr: pd.DataFrame, t: pd.DataFrame) -> None:
    """Draw Fig. 2: μ per context, its precision, by ancestry, and all genomes against 1,000."""
    num = NUM["fig2"] = {}
    fig, ax = plt.subplots(2, 2, figsize=(13, 11))
    fig.subplots_adjust(
        wspace=0.3, hspace=0.42, left=0.09, right=0.97, top=0.95, bottom=0.1
    )
    ax = ax.ravel()
    d = mr.sort_values("mu_global").reset_index(drop=True)
    nc = d[~d.cpg]

    # a. μ per context, sorted.
    a = ax[0]
    for (sub, meth), g in d.groupby(["sub", "methylation_level"]):
        col, ms = style(sub, meth)
        a.plot(
            g.index + 1,
            g.mu_global * 1e8,
            "o",
            ms=ms,
            color=col,
            mec="white",
            mew=0.5,
            zorder=3,
        )
    a.set_yscale("log")
    a.set_xlabel("contexts, ranked by μ")
    a.set_ylabel("μ (× 10⁻⁸, log scale)")
    fold = nc.mu_global.max() / nc.mu_global.min()
    rs.note(
        a,
        f"{len(nc)} non-CpG contexts: {nc.mu_global.min() * 1e8:.2f}–"
        f"{nc.mu_global.max() * 1e8:.2f} ({fold:.1f}-fold)\n"
        f"{int(d.cpg.sum())} CpG transitions: {d[d.cpg].mu_global.min() * 1e8:.1f}–"
        f"{d[d.cpg].mu_global.max() * 1e8:.1f}",
        x=0.03,
        y=0.97,
        ha="left",
    )
    handles = [
        plt.Line2D(
            [], [], ls="", marker="o", ms=7, color=SUBST_C[s], mec="white", label=s
        )
        for s in NON_CPG
    ] + [
        plt.Line2D(
            [],
            [],
            ls="",
            marker="o",
            ms=8,
            color=METH_GREY[m],
            mec="white",
            label=f"CpG C>T, m{m}",
        )
        for m in (0, 1, 2)
    ]
    a.legend(
        handles=handles,
        loc="lower right",
        fontsize=10.5,
        ncol=2,
        handletextpad=0.2,
        columnspacing=0.6,
    )
    rs.panel(a, "a", "μ per context")
    rs.finish(a)
    num["non-CpG fold range"] = round(float(fold), 2)

    # b. Sampling precision of μ.
    b = ax[1]
    # Both as SDs: counting noise in μ against the per-context error (Fig. 4c).
    half = 100 / np.sqrt(d.obs_global)
    err = [
        NUM["fig4"]["by sample size"][k_]["SD beyond noise"][0] * 100
        for k_ in ("all", str(MU_N))
    ]
    b.axhspan(min(err), max(err), color=rs.GRID, lw=0)
    b.text(
        d.obs_global.min() * 1.1,
        np.sqrt(min(err) * max(err)),
        "per-context error against the exomes (Fig. 4c)",
        color=rs.SECONDARY,
        fontsize=11.5,
        va="center",
    )
    for (sub, meth), g in d.assign(half=half).groupby(["sub", "methylation_level"]):
        col, ms = style(sub, meth)
        b.plot(
            g.obs_global, g.half, "o", ms=ms, color=col, mec="white", mew=0.5, zorder=3
        )
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_yticks([0.1, 0.3, 1, 3, 10, 30])
    b.set_yticklabels(["0.1", "0.3", "1", "3", "10", "30"])
    b.minorticks_off()
    b.set_ylim(0.1, 40)
    b.set_xlabel("SNVs seen in the 1,000 genomes, per context")
    b.set_ylabel("SD of μ from counting alone (%)")
    rs.note(
        b,
        f"median {int(d.obs_global.median()):,} seen per context;\n"
        f"SD at most {half.max():.1f}%, median {half.median():.2f}%",
        x=0.03,
        y=0.04,
        ha="left",
    )
    b.texts[-1].set_va("bottom")
    rs.panel(b, "b", "μ's own sampling noise is small")
    rs.finish(b)
    num["mu counting SD (%)"] = {
        "max": round(float(half.max()), 2),
        "median": round(float(half.median()), 2),
    }

    # c. Which 1,000 genomes, on the same scale as the exomes' miss.
    c = ax[2]
    rng = np.random.default_rng(4)
    c.axhline(1, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    tn = t[~t.cpg & (t.pos > 100)].reset_index(drop=True)
    # The exome column is at 1,000 exomes, the rate level, like the ancestry μs.
    dev = deviations(tn)[MU_N]
    sd_ex = float(np.sqrt(dev.var() - np.mean(1 / tn[obs_col(MU_N)])))
    sds, maxes, corrs, cis = {}, {}, {}, {}
    cols = ANCESTRIES + ["exomes"]
    for k, name in enumerate(cols):
        if name == "exomes":
            g_ = tn.assign(r=np.exp(dev))
            sds[name] = sd_ex
        else:
            g_ = nc.assign(r=nc[f"mu_{name}"] / nc.mu_global)
            sds[name] = float(np.log(g_.r).std())
            lr_ = np.log(g_.r.to_numpy())
            cis[name] = bootstrap(lambda idx, lr_=lr_: lr_[idx].std(ddof=1), len(lr_))
            maxes[name] = float(np.abs(g_.r - 1).max())
            j_ = tn.merge(nc[KEYS + [f"mu_{name}", "mu_global"]], on=KEYS)
            corrs[name] = float(
                np.corrcoef(np.log(j_[f"mu_{name}"] / j_.mu_global), dev)[0, 1]
            )
        g_ = g_.assign(j=k + rng.uniform(-0.28, 0.28, len(g_)))
        if name == "exomes":
            c.axvspan(k - 0.45, k + 0.45, color=rs.GRID, lw=0, zorder=0)
        for sub, gs in g_.groupby("sub"):
            c.plot(
                gs.j,
                gs.r,
                "o",
                ms=5,
                color=SUBST_C[sub],
                mec="white",
                mew=0.4,
                zorder=3,
            )
    c.set_yscale("log")
    ticks = [0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.4]
    c.set_yticks(ticks)
    c.set_yticklabels([f"{v:g}" for v in ticks])
    c.minorticks_off()
    c.set_ylim(0.62, 1.55)
    c.set_xticks(range(len(cols)))
    c.set_xticklabels(
        [f"{n}\n{100 * sds[n]:.1f}%" for n in ANCESTRIES]
        + [f"exomes\nvs μ\n{100 * sd_ex:.0f}%"],
        fontsize=12,
    )
    c.set_xlim(-0.6, len(cols) - 0.4)
    c.set_ylabel("μ from that group's 1,000 genomes\n÷ μ from the global 1,000")
    c.set_xlabel("genetic ancestry group (SD per context)")
    rs.note(
        c,
        "last column: each context's share at\n1,000 exomes ÷ the trend in μ (Fig. 4b)",
        x=0.03,
        y=0.04,
        ha="left",
    )
    c.texts[-1].set_va("bottom")
    rs.panel(c, "c", "Which 1,000 genomes, to scale")
    rs.finish(c)
    num["SD of log(mu_anc / mu_global), non-CpG"] = {
        a: [round(v, 4), round(float(cis[a][0]), 4), round(float(cis[a][1]), 4)]
        for a, v in sds.items()
        if a != "exomes"
    }
    num["ancestry variance as a share of the 1,000-exome error"] = {
        a: round((v / sd_ex) ** 2, 3) for a, v in sds.items() if a != "exomes"
    }
    num["max |mu_anc / mu_global - 1|, non-CpG"] = {
        a: round(v, 3) for a, v in maxes.items()
    }
    num["corr of log(mu_anc / mu_global) with the exome deviation"] = {
        a: round(v, 3) for a, v in corrs.items()
    }
    num["mean mu_anc / mu_global by type, eas"] = (
        nc.assign(r=np.log(nc.mu_eas / nc.mu_global))
        .groupby("sub")
        .r.mean()
        .apply(lambda v: round(float(np.exp(v)), 3))
        .to_dict()
    )
    num["exome per-context SD, 1,000 exomes"] = round(sd_ex, 4)

    # d. Share seen in all genomes against 1,000.
    e = ax[3]
    p1, pa = d.obs_global / d.possible, d.obs_all / d.possible
    low = (p1.rank() <= 20).to_numpy()
    k_ = float(np.median(pa[low] / p1[low]))
    xs = np.geomspace(p1.min() * 0.8, 1 / k_, 50)
    e.plot(xs, k_ * xs, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    e.axhline(1, color=rs.SECONDARY, lw=1, ls=":", zorder=1)
    for (sub, meth), g in d.assign(p1=p1, pa=pa).groupby(["sub", "methylation_level"]):
        col, ms = style(sub, meth)
        e.plot(g.p1, g.pa, "o", ms=ms, color=col, mec="white", mew=0.5, zorder=3)
    e.set_xscale("log")
    e.set_yscale("log")
    e.set_ylim(None, 1.4)
    e.set_xlabel("share seen in the 1,000 genomes (log scale)")
    e.set_ylabel(f"share seen in all {N_GENOMES:,} genomes\n(log scale)")
    mu_all_sd = float(np.log(nc.mu_all / nc.mu_global).std())
    rs.note(
        e,
        "dashed: proportional to the\n1,000 (fit to the least mutable)",
        x=0.97,
        y=0.04,
    )
    e.texts[-1].set_va("bottom")
    rs.panel(e, "d", "Why 1,000: all genomes saturate")
    rs.finish(e, grid=None)
    num["CpG share seen in all genomes, max"] = round(float(pa[d.cpg].max()), 3)
    num["SD of log(mu_all / mu_1000), non-CpG"] = round(mu_all_sd, 4)

    # Does μ from all genomes, or from one group, match the exomes better?
    tn = t[~t.cpg & (t.pos > 100)].merge(
        mr[KEYS + [f"mu_{n}" for n in ["all", "global"] + ANCESTRIES]], on=KEYS
    )
    fitn = {}
    for n in ["global", "all"] + ANCESTRIES:
        lm = np.log(tn[f"mu_{n}"])
        xm = np.column_stack([np.ones(len(tn)), lm, lm**2])
        row = {}
        for size in (MU_N, "all"):
            ls = np.log(tn[obs_col(size)] / tn.pos)
            res = ls - xm @ np.linalg.lstsq(xm, ls, rcond=None)[0]
            row[str(size)] = round(
                float(np.sqrt(res.var() - np.mean(1 / tn[obs_col(size)]))), 3
            )
        fitn[n] = row
    num["exome scatter around the trend, by which mu"] = fitn
    num["variance cut by mu from all genomes, 1,000 and all exomes"] = [
        round(1 - (fitn["all"][k_] / fitn["global"][k_]) ** 2, 3)
        for k_ in (str(MU_N), "all")
    ]
    rs.save(fig, FIG / "fig2_mu_data.png")


def toy_case(rng, params, scatter: bool) -> tuple:
    """Make Fig. 9's made-up contexts: share observed and the model's prediction."""
    a_, b_ = params[False]
    mu8 = np.geomspace(0.09, 1.14, N_TOY)
    truth = 1 - np.exp(-(a_ + b_ * mu8))
    if scatter:
        share = truth * np.exp(rng.normal(0, TOY_SD, N_TOY))
        pred = truth
    else:
        share = truth
        xm = np.column_stack([np.ones(N_TOY), mu8])
        pred = xm @ np.linalg.lstsq(xm, share, rcond=None)[0]
    return mu8, share, pred


def toy_d(share, pred) -> float:
    """D(−μ) of the made-up contexts (equal sites, so the lowest 5% of contexts)."""
    k = int(round(LOW * N_TOY))
    oe = share / pred
    return float(1 - oe[:k].mean() / oe.mean())


def figure_toy(params: dict) -> None:
    """Draw Fig. 9: scatter around the right shape, against the wrong shape."""
    rng = np.random.default_rng(5)
    cases = [
        (
            True,
            "Scatter, right shape",
            "each context ±12% around\nthe true curve; model = curve",
        ),
        (
            False,
            "No scatter, wrong shape",
            "every context on the true curve;\nmodel = straight line",
        ),
    ]
    fig, ax = plt.subplots(2, 2, figsize=(13, 10.5))
    fig.subplots_adjust(
        wspace=0.28, hspace=0.42, left=0.09, right=0.97, top=0.95, bottom=0.08
    )
    num = NUM["fig9"] = {}
    k = int(round(LOW * N_TOY))
    for j, (scatter, title, desc) in enumerate(cases):
        mu8, share, pred = toy_case(rng, params, scatter)
        many = [toy_d(*toy_case(rng, params, scatter)[1:]) for _ in range(1000)]
        top, bot = ax[0, j], ax[1, j]
        xs = np.linspace(0, 1.2, 200)
        a_, b_ = params[False]
        if scatter:
            top.plot(
                xs,
                1 - np.exp(-(a_ + b_ * xs)),
                color=CURVE_C,
                lw=2.5,
                ls="--",
                label="model (the true curve)",
            )
        else:
            top.plot(
                xs,
                1 - np.exp(-(a_ + b_ * xs)),
                color=rs.MUTED,
                lw=1.5,
                ls=":",
                label="truth",
            )
            xm = np.column_stack([np.ones(N_TOY), mu8])
            c0, c1 = np.linalg.lstsq(xm, share, rcond=None)[0]
            top.plot(xs, c0 + c1 * xs, color=LINE_C, lw=2.5, label="model (a line)")
        top.plot(
            mu8[k:],
            share[k:],
            "o",
            ms=4.5,
            color=rs.SECONDARY,
            mec="white",
            mew=0.4,
            zorder=3,
        )
        top.plot(
            mu8[:k],
            share[:k],
            "o",
            ms=4.5,
            color=rs.SECONDARY,
            mec="white",
            mew=0.4,
            zorder=3,
        )
        top.plot(
            mu8[:k],
            share[:k],
            "o",
            ms=11,
            mfc="none",
            mec=rs.INK,
            mew=RING["full"],
            zorder=4,
            label="least mutable 5%",
        )
        abs_all = np.sqrt(np.mean((share - pred) ** 2))
        abs_low = np.mean(np.abs(share[:k] - pred[:k]))
        rs.note(
            top,
            f"{desc}\n\nmade-up miss in share: typical\n{abs_all:.3f}, least mutable 5% {abs_low:.3f}",
            x=0.97,
            y=0.04,
        )
        top.texts[-1].set_va("bottom")
        top.set_xlim(0, 1.2)
        top.set_ylim(0, 0.62)
        top.set_xlabel("μ (made up, × 10⁻⁸)")
        top.set_ylabel("share of sites observed")
        top.legend(loc="upper left", fontsize=11)
        rs.panel(top, "ab"[j], title)
        rs.finish(top, grid=None)

        oe = share / pred
        bot.axhline(1, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
        bot.axvspan(
            mu8[0] * 0.95,
            (mu8[k - 1] * mu8[k]) ** 0.5,
            color=rs.GRID,
            lw=0,
        )
        bot.plot(
            mu8, oe, "o", ms=4.5, color=rs.SECONDARY, mec="white", mew=0.4, zorder=3
        )
        bot.plot(
            mu8[:k],
            oe[:k],
            "o",
            ms=11,
            mfc="none",
            mec=rs.INK,
            mew=RING["full"],
            zorder=4,
        )
        d_ = toy_d(share, pred)
        lo_, hi_ = np.percentile(many, [2.5, 97.5])
        spread = (
            f"95% of draws {lo_:.2f} to {hi_:.2f}".replace("-0.00", "0.00")
            if scatter
            else "the same in every draw"
        )
        rs.note(
            bot,
            f"made up: spread of O/E, SD {np.std(oe):.2f}\n"
            f"D(−μ) = {d_:.2f} here;\n{spread}",
            x=0.97,
            y=0.04,
        )
        bot.texts[-1].set_va("bottom")
        bot.set_xscale("log")
        bot.set_ylim(0.6, 1.45)
        bot.set_xlabel("μ (made up, log scale)")
        bot.set_ylabel("O/E per context")
        rs.panel(bot, "cd"[j], "The 5% test passes" if scatter else "The 5% test fails")
        rs.finish(bot, grid=None)
        num["scatter" if scatter else "wrong shape"] = {
            "abs miss rms": round(float(abs_all), 4),
            "abs miss least mutable": round(float(abs_low), 4),
            "oe sd": round(float(np.std(oe)), 3),
            "D": round(d_, 3),
            "D over draws mean, 2.5%, 97.5%": [
                round(float(np.mean(many)), 3),
                round(float(np.percentile(many, 2.5)), 3),
                round(float(np.percentile(many, 97.5)), 3),
            ],
        }
    rs.save(fig, FIG / "fig9_scatter_vs_trend.png")


def figure_why_5pct(t: pd.DataFrame, params: dict) -> None:
    """Draw Fig. 10: why the least mutable 5% matter, on the real contexts."""
    rng = np.random.default_rng(6)
    gl = json.load(open(GENE_LEVEL))
    num = NUM["fig10"] = {}
    o = t[obs_col("all")].to_numpy(float)
    pos = t.pos.to_numpy(float)
    share = np.where(pos > 0, o / np.maximum(pos, 1), np.nan)
    cv = np.array(
        [
            1 - np.exp(-(params[c][0] + params[c][1] * m * 1e8))
            for c, m in zip(t.cpg, t.mu)
        ]
    )
    preds = {"line": t.line.to_numpy(), "curve": cv}
    d = t.assign(share=share, absres=share - preds["line"], oe=share / preds["line"])
    d = d[d.pos > 100]
    ring = d.low != "none"
    fig, ax = plt.subplots(2, 2, figsize=(13, 11))
    fig.subplots_adjust(
        wspace=0.3, hspace=0.45, left=0.09, right=0.97, top=0.95, bottom=0.1
    )
    ax = ax.ravel()

    # a, b. Distance from the line in share and in O/E.
    for k, (col, ylab, title, ref) in enumerate(
        [
            ("absres", "observed − predicted share", "In share: a small miss", 0),
            ("oe", "observed ÷ predicted (O/E)", "In O/E: a large one", 1),
        ]
    ):
        a = ax[k]
        a.axhline(ref, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
        points(a, d.assign(mu8=d.mu * 1e8), "mu8", col)
        a.set_xscale("log")
        a.set_xlabel("mutation rate μ (× 10⁻⁸, log scale)")
        a.set_ylabel(ylab)
        lowv = d.loc[ring, col]
        if col == "absres":
            txt = (
                f"least mutable 5% (ringed): {lowv.mean():+.3f} on average\n"
                f"all contexts: SD {d[col].std():.3f}"
            )
            num["abs miss"] = {
                "least mutable mean": round(float(lowv.mean()), 4),
                "all sd": round(float(d[col].std()), 4),
            }
        else:
            pooled = (d.loc[ring, obs_col("all")] * d.loc[ring, "frac"]).sum() / (
                d.loc[ring, "pos"] * d.loc[ring, "line"] * d.loc[ring, "frac"]
            ).sum()
            txt = (
                f"least mutable 5% (ringed): {pooled:.2f} pooled\n"
                f"all contexts: SD {d[col].std():.2f}"
            )
            num["oe"] = {
                "least mutable pooled": round(float(pooled), 3),
                "all sd": round(float(d[col].std()), 3),
            }
        rs.note(a, txt, x=0.97, y=0.04)
        a.texts[-1].set_va("bottom")
        rs.panel(a, "ab"[k], title)
        rs.finish(a, grid=None)

    # c. The least mutable 5% against random 5% sets of sites.
    c = ax[2]
    tot_pos = pos.sum()
    bins = np.linspace(0.6, 1.4, 81)
    peak = 0
    labels = []
    for name, colr, ls_ in (("line", LINE_C, "-"), ("curve", CURVE_C, "--")):
        e = pos * preds[name]
        tot = o.sum() / e.sum()
        vals = np.empty(N_NULL)
        eff = np.empty(N_NULL)
        for i in range(N_NULL):
            perm = rng.permutation(len(t))
            hi = np.cumsum(pos[perm]) / tot_pos
            lo = hi - pos[perm] / tot_pos
            fr = np.clip((np.minimum(hi, LOW) - lo) / np.maximum(hi - lo, 1e-12), 0, 1)
            vals[i] = (o[perm] * fr).sum() / (e[perm] * fr).sum() / tot
            w_ = e[perm] * fr / (e[perm] * fr).sum()
            eff[i] = 1 / (w_**2).sum()
        f_ = t.frac.to_numpy()
        actual = (o * f_).sum() / (e * f_).sum() / tot
        w_ = e * f_ / (e * f_).sum()
        counts, _, _ = c.hist(
            vals,
            bins=bins,
            color=colr,
            histtype="step",
            lw=2,
            ls=ls_,
            label=f"random 5% sets, {name}",
        )
        num[f"effective contexts, random sets and least mutable, {name}"] = [
            round(float(np.mean(eff)), 2),
            round(float(1 / (w_**2).sum()), 2),
        ]
        peak = max(peak, counts.max())
        labels.append((name, colr, actual, (vals <= actual).mean()))
        num[f"random 5% sets, {name}"] = {
            "2.5%, 50%, 97.5%": [
                round(float(v), 3) for v in np.percentile(vals, [2.5, 50, 97.5])
            ],
            "least mutable": round(float(actual), 3),
            "share of random sets at or below": float((vals <= actual).mean()),
        }
    c.set_ylim(0, peak * 1.65)
    for j, (name, colr, actual, below) in enumerate(labels):
        c.axvline(
            actual, ymax=0.66, color=colr, lw=2.5, ls="-" if name == "line" else "--"
        )
        c.text(
            0.02,
            0.97 - 0.14 * j,
            f"least mutable 5%, {name}: {actual:.2f}\n"
            f"({below:.1%} of random sets lower)",
            color=colr,
            fontsize=11.5,
            transform=c.transAxes,
            va="top",
        )
    c.set_xlabel("O/E of the set ÷ O/E of all sites")
    c.set_ylabel("random sets")
    c.legend(loc="center right", bbox_to_anchor=(1, 0.74), fontsize=11)
    rs.panel(c, "c", "Random 5% sets vs the least mutable")
    rs.finish(c, grid=None)

    # d. D(−μ) held out, by model, for both of the mu calibration report's splits.
    e_ = ax[3]
    xs = np.arange(len(PARAMS))
    e_.axhline(0, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    for j, g in enumerate(("syn", "mis", "lof")):
        col, mk, ls_ = GROUP_STYLE[g]
        for split, (slab, filled) in SPLITS.items():
            held = gl["held_out"][split]
            vals = [held[f"{g} | {m} | D_minus_mu_5pct"] for m in PARAMS]
            e_.plot(
                xs + (j - 1) * 0.1 + (0.035 if not filled else -0.035),
                vals,
                mk,
                ls=ls_ if filled else "",
                color=col,
                mfc=col if filled else "white",
                mew=1.5,
                ms=8,
                lw=1.2,
                label=rs.GROUP_LABEL[g] if filled else None,
                zorder=3,
            )
            num[f"held-out D(-mu), {g}, {split}"] = dict(
                zip(PARAMS, [round(v, 3) for v in vals])
            )
    e_.set_xticks(xs)
    e_.set_xticklabels(PARAMS.values(), fontsize=12)
    e_.set_xlabel("model (parameters)")
    e_.set_ylabel("D(−μ), held out")
    e_.legend(loc="upper right", fontsize=11)
    rs.note(
        e_,
        "filled: halves of the genes;\nopen: odd/even chromosomes",
        x=0.97,
        y=0.3,
        ha="right",
    )
    e_.texts[-1].set_va("bottom")
    rs.panel(e_, "d", "More parameters, no more gain")
    rs.finish(e_)
    rs.save(fig, FIG / "fig10_why_5pct.png")


def exome_implied_mu(t: pd.DataFrame) -> pd.Series:
    """
    Get the μ that would put each non-CpG context's exome share on the trend in μ.

    Its miss in log share, divided by the trend's local slope in log μ; other contexts
    keep their μ.
    """
    tn = t[~t.cpg & (t.pos > 100)]
    lm = np.log(tn.mu)
    xm = np.column_stack([np.ones(len(tn)), lm, lm**2])
    ls = np.log(tn[obs_col("all")] / tn.pos)
    b = np.linalg.lstsq(xm, ls, rcond=None)[0]
    out = t.mu.copy()
    out.loc[tn.index] = np.exp(lm + (ls - xm @ b) / (b[1] + 2 * b[2] * lm))
    return out


def d_for(t: pd.DataFrame, fit: str, q: float = LOW) -> float:
    """D(−μ) at cutoff ``q`` with the line or curve refit on ``t``'s μ."""
    t = t.assign(frac=least_mutable(t, q))
    pred = line(t, "all") if fit == "line" else saturating(t, "all")
    return d_minus_mu(t, "all", pred)


def figure_fragile(t: pd.DataFrame, mr: pd.DataFrame) -> None:
    """Draw Fig. 11: why the least mutable 5% is a fragile test."""
    rng = np.random.default_rng(8)
    num = NUM["fig11"] = {}
    ddd = {r["sub"]: r["DDD"] for r in NUM["fig6"]["by substitution type"]}
    t = t.merge(
        mr[KEYS + [f"mu_{d}" for d in MU_DEFS if d != "dnm"]], on=KEYS, how="left"
    )
    t["mu_dnm"] = t.mu_global * t["sub"].map(ddd).fillna(1.0)
    t["mu_exome"] = exome_implied_mu(t)
    fig, ax = plt.subplots(
        2, 2, figsize=(13, 12), gridspec_kw={"width_ratios": [1, 1.1]}
    )
    fig.subplots_adjust(
        wspace=0.3, hspace=0.42, left=0.11, right=0.97, top=0.95, bottom=0.08
    )
    ax = ax.ravel()

    # a. Who is in the least mutable 5%, under each definition of μ.
    a = ax[0]
    cols = list(MU_DEFS) + ["exome"]
    fr = pd.DataFrame(
        {d: least_mutable(t.assign(mu=t[f"mu_{d}"])) for d in cols}
    ).reindex(t.index)
    rows = t[(fr > 0).any(axis=1)].sort_values("mu_global")
    for i, (idx, r) in enumerate(rows.iterrows()):
        for j, d in enumerate(cols):
            v = fr.loc[idx, d]
            xj = j + (0.5 if d == "exome" else 0)
            a.add_patch(
                FancyBboxPatch(
                    (xj - 0.42, -i - 0.42),
                    0.84,
                    0.84,
                    boxstyle="round,pad=0,rounding_size=0.08",
                    fc=SUBST_C[r["sub"]] if v > 0 else rs.GRID,
                    alpha=0.25 + 0.75 * v if v > 0 else 1,
                    ec="none",
                )
            )
    a.set_xlim(-0.6, len(cols) + 0.1)
    a.set_ylim(-len(rows) + 0.4, 0.8)
    a.set_yticks([-i for i in range(len(rows))])
    a.set_yticklabels(
        [f"{r.context} {r.ref}>{r.alt}" for _, r in rows.iterrows()], fontsize=11
    )
    for lab, (_, r) in zip(a.get_yticklabels(), rows.iterrows()):
        lab.set_color(SUBST_C[r["sub"]])
    a.set_xticks([j + (0.5 if d == "exome" else 0) for j, d in enumerate(cols)])
    a.set_xticklabels(list(MU_DEFS.values()) + ["exomes"], fontsize=11.5)
    a.tick_params(length=0)
    for sp in a.spines.values():
        sp.set_visible(False)
    a.set_xlabel("ranked by μ from … (last: the exomes' own rate)")
    rs.panel(a, "a", "Who is in the least mutable 5%")
    num["members"] = {
        d: sorted(f"{r.context} {r.ref}>{r.alt}" for _, r in t[fr[d] > 0].iterrows())
        for d in cols
    }

    # b. D(−μ) under each definition, with context-resampling intervals.
    b_ = ax[1]
    xs = np.arange(len(MU_DEFS))
    band = []
    tg = t.assign(mu=t.mu_global, frac=least_mutable(t.assign(mu=t.mu_global)))
    for fit in ("line", "curve"):
        pred = line(tg, "all") if fit == "line" else saturating(tg, "all")
        band.append(random_set_band(tg, pred, LOW, rng))
    b_.axhspan(*band[0], color=rs.GRID, lw=0, zorder=0, label="random 5% sets, line")
    for j_, y_ in enumerate(band[1]):
        b_.axhline(
            y_,
            color=CURVE_C,
            lw=1,
            ls="--",
            zorder=1,
            label="random 5% sets, curve" if j_ == 0 else None,
        )
    b_.axhline(0, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    num["D by mu definition"] = {}
    for k, (fit, col, mk) in enumerate(
        (("line", LINE_C, "s"), ("curve", CURVE_C, "D"))
    ):
        vals, los, his = [], [], []
        for d in MU_DEFS:
            td = t.assign(mu=t[f"mu_{d}"])
            vals.append(d_for(td, fit))
            boots = [
                d_for(
                    td.iloc[rng.integers(0, len(td), len(td))].reset_index(drop=True),
                    fit,
                )
                for _ in range(N_FRAGILE)
            ]
            lo, hi = np.percentile(boots, [2.5, 97.5])
            los.append(lo)
            his.append(hi)
        x_ = xs + (k - 0.5) * 0.25
        b_.vlines(x_, los, his, color=col, lw=1.5, zorder=2)
        b_.plot(
            x_,
            vals,
            mk,
            color=col,
            ms=8,
            ls="",
            zorder=3,
            label="straight line" if fit == "line" else "saturating curve",
        )
        num["D by mu definition"][fit] = {
            d: [round(v, 3), round(float(l_), 3), round(float(h_), 3)]
            for d, v, l_, h_ in zip(MU_DEFS, vals, los, his)
        }
    num["random 5% sets as D, line and curve"] = [
        [round(float(v), 3) for v in bd] for bd in band
    ]
    b_.set_xticks(xs)
    b_.set_xticklabels(MU_DEFS.values(), fontsize=11.5)
    b_.set_xlim(-0.6, len(MU_DEFS) - 0.4)
    b_.set_ylabel("D(−μ), least mutable 5%")
    b_.set_xlabel("definition of μ (intervals: resampling contexts)")
    b_.set_ylim(-0.23, 0.31)
    h_, l_ = b_.get_legend_handles_labels()
    order = [
        l_.index(k)
        for k in (
            "straight line",
            "saturating curve",
            "random 5% sets, line",
            "random 5% sets, curve",
        )
    ]
    b_.legend(
        [h_[i] for i in order],
        [l_[i] for i in order],
        loc="lower left",
        fontsize=11,
        ncol=2,
        bbox_to_anchor=(0, -0.01),
    )
    num["line above its random band"] = {
        d: bool(v[0] > band[0][1]) for d, v in num["D by mu definition"]["line"].items()
    }
    rs.panel(b_, "b", "D(−μ) under each definition of μ")
    rs.finish(b_)

    # c. Inside the 5%: how the curve passes.
    c = ax[2]
    preds = {"line": line(tg, "all"), "curve": saturating(tg, "all")}
    low = tg[tg.frac > 0].sort_values("mu")
    c.axvline(1, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    for fit, mk, dy in (("line", "s", 0.17), ("curve", "D", -0.17)):
        e = tg.pos * preds[fit]
        tot = tg[obs_col("all")].sum() / e.sum()
        oe = (tg[obs_col("all")] / e / tot).loc[low.index]
        for i, (idx, r) in enumerate(low.iterrows()):
            col = SUBST_C[r["sub"]]
            lo_, hi_ = poisson_ci(tg.loc[idx, obs_col("all")], e[idx] * tot)
            c.hlines(-i + dy, lo_, hi_, color=col, lw=1.3, zorder=2)
            c.plot(
                oe[idx],
                -i + dy,
                mk,
                ms=8,
                color=col if fit == "curve" else "white",
                mec=col,
                mew=1.5,
                zorder=3,
            )
        w = low.pos * low.frac
        num[f"inside the 5%, {fit}"] = {
            sub: round(float(np.average(oe[g.index], weights=w[g.index])), 3)
            for sub, g in low.groupby("sub")
        } | {"pooled": round(float(np.average(oe, weights=w)), 3)}
    c.set_yticks([-i for i in range(len(low))])
    c.set_yticklabels(
        [
            f"{r.context} {r.ref}>{r.alt}" + (" (part)" if r.frac < 1 else "")
            for _, r in low.iterrows()
        ],
        fontsize=11,
    )
    for lab, (_, r) in zip(c.get_yticklabels(), low.iterrows()):
        lab.set_color(SUBST_C[r["sub"]])
    pooled = num["inside the 5%, curve"]
    c.text(
        0.98,
        0.04,
        f"curve, pooled by type: A>T {pooled['A>T']:.2f}, A>C {pooled['A>C']:.2f}\n"
        f"together {pooled['pooled']:.2f}; line: "
        f"{num['inside the 5%, line']['pooled']:.2f}",
        transform=c.transAxes,
        ha="right",
        va="bottom",
        fontsize=11.5,
        color=rs.SECONDARY,
        bbox=dict(fc="white", ec="none", pad=2),
        zorder=5,
    )
    c.set_xlim(0.6, 1.2)
    c.set_ylim(-len(low) - 0.9, 0.6)
    c.set_xlabel(
        "O/E relative to all sites, 95% Poisson interval\n(open: line; filled: curve)"
    )
    rs.panel(c, "c", "The curve passes by cancelling")
    rs.finish(c, grid="x")
    c.tick_params(axis="y", length=0)

    # d. D(−μ) at other cutoffs, with intervals and random-set bands.
    d_ = ax[3]
    d_.axhline(0, color=rs.SECONDARY, lw=1, ls="--", zorder=1)
    num["D by cutoff"] = {}
    for k, (fit, col, mk) in enumerate(
        (("line", LINE_C, "s"), ("curve", CURVE_C, "D"))
    ):
        vals, los, his, blo, bhi = [], [], [], [], []
        pred_ = preds[fit]
        for q in CUTOFFS:
            vals.append(d_for(tg, fit, q))
            boots = [
                d_for(
                    tg.iloc[rng.integers(0, len(tg), len(tg))].reset_index(drop=True),
                    fit,
                    q,
                )
                for _ in range(N_FRAGILE)
            ]
            lo, hi = np.percentile(boots, [2.5, 97.5])
            los.append(lo)
            his.append(hi)
            bl, bh = random_set_band(tg, pred_, q, rng)
            blo.append(bl)
            bhi.append(bh)
        x_ = np.array(CUTOFFS) * (1.06 ** (2 * k - 1))
        if fit == "line":
            d_.fill_between(
                np.array(CUTOFFS) * 100,
                blo,
                bhi,
                color=rs.GRID,
                lw=0,
                zorder=0,
                label="random sets of that size, line",
            )
        else:
            for b_edge in (blo, bhi):
                d_.plot(
                    np.array(CUTOFFS) * 100,
                    b_edge,
                    color=CURVE_C,
                    lw=1,
                    ls="--",
                    zorder=1,
                    label="random sets of that size, curve" if b_edge is blo else None,
                )
        num["random band by cutoff"] = num.get("random band by cutoff", {}) | {
            fit: {
                str(q): [round(float(a_), 3), round(float(b2), 3)]
                for q, a_, b2 in zip(CUTOFFS, blo, bhi)
            }
        }
        num[f"{fit} above its random band, cutoffs"] = [
            q for q, v, b2 in zip(CUTOFFS, vals, bhi) if v > b2
        ]
        num[f"{fit} interval clear of zero, cutoffs"] = [
            q for q, l_ in zip(CUTOFFS, los) if l_ > 0
        ]
        d_.vlines(x_ * 100, los, his, color=col, lw=1.5, zorder=2)
        d_.plot(
            x_ * 100,
            vals,
            mk + "-",
            color=col,
            ms=8,
            lw=1,
            zorder=3,
            label="straight line" if fit == "line" else "saturating curve",
        )
        num["D by cutoff"][fit] = {
            str(q): [round(v, 3), round(float(l_), 3), round(float(h_), 3)]
            for q, v, l_, h_ in zip(CUTOFFS, vals, los, his)
        }
    d_.set_xscale("log")
    d_.set_xlim(0.75, 65)
    d_.set_xticks([q * 100 for q in CUTOFFS])
    d_.set_xticklabels([f"{q * 100:g}%" for q in CUTOFFS])
    d_.minorticks_off()
    d_.set_xlabel("share of sites, least mutable first (log scale)")
    d_.set_ylabel("D(−μ)")
    d_.set_ylim(-0.33, None)
    d_.legend(loc="lower right", fontsize=11)
    rs.panel(d_, "d", "D(−μ) at other cutoffs")
    rs.finish(d_)
    rs.save(fig, FIG / "fig11_fragile.png")


def random_set_band(t: pd.DataFrame, pred: np.ndarray, q: float, rng) -> tuple:
    """95% range of D for random sets of contexts covering ``q`` of sites."""
    o = t[obs_col("all")].to_numpy(float)
    pos = t.pos.to_numpy(float)
    e = pos * pred
    tot = o.sum() / e.sum()
    vals = np.empty(N_FRAGILE * 10)
    for i in range(len(vals)):
        perm = rng.permutation(len(t))
        hi = np.cumsum(pos[perm]) / pos.sum()
        lo = hi - pos[perm] / pos.sum()
        f_ = np.clip((np.minimum(hi, q) - lo) / np.maximum(hi - lo, 1e-12), 0, 1)
        vals[i] = 1 - (o[perm] * f_).sum() / (e[perm] * f_).sum() / tot
    return tuple(np.percentile(vals, [2.5, 97.5]))


def main() -> None:
    """Draw every figure and write the numbers."""
    FIG.mkdir(exist_ok=True)
    DATA.mkdir(exist_ok=True)
    rs.apply()
    t = load_contexts()
    t["frac"] = least_mutable(t)
    t["low"] = np.select([t.frac == 1, t.frac > 0], ["full", "partial"], "none")
    t["line"] = line(t, "all")
    params = {
        p["cpg"]: (p["a"], p["b"])
        for p in json.load(open(CURVE))
        if p["genomic_region"] == "autosome_or_par"
    }
    NUM["least mutable 5%"] = (
        t.loc[t.low != "none", KEYS + ["pos", "frac"]]
        .round(3)
        .to_dict(orient="records")
    )
    NUM["D(-mu), released line, all exomes"] = round(
        d_minus_mu(t, "all", t.line.to_numpy()), 3
    )
    mr = load_mutation_rate()
    figure_mu_schematic(mr)
    p = ppo_by_context()
    figure_ppo(t, p, params)
    nc = figure_sample_size(t, p, params)
    figure_mu_data(mr, t)  # uses Fig. 4's per-context error
    figure_d_by_n(t)
    figure_rates(nc, dnm_by_context(), roulette_by_context())
    figure_order(nc)
    figure_sets(nc)
    figure_toy(params)
    figure_why_5pct(t, params)
    figure_fragile(t, mr)
    with open(FIG / "numbers.json", "w") as f:
        json.dump(NUM, f, indent=1)
        f.write("\n")
    print(f"wrote {FIG / 'numbers.json'}")


if __name__ == "__main__":
    main()
