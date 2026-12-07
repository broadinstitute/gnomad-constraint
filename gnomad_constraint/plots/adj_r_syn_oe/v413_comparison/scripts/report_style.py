"""
One look for the report figures.

Large type, no box around the plot (left and bottom axes only), a hairline grid, bold
panel letters with short titles, frameless legends, and one fixed colour and marker per
run in every figure. The rr variants take the validated default palette's first three
slots (blue, orange, aqua), which stay apart under colour-vision deficiency; the two
runs without rr are neutral (v4.1.2 grey, the v4.1.3 baseline ink).
Import it before pyplot is used.
"""

import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

INK, SECONDARY, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, AXIS, SURFACE = "#e1e0d9", "#c3c2b7", "#ffffff"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
BLUE_LIGHT, RED = "#9ec5f4", "#e34948"

RUNS = ["v4.1.2", "baseline", "rr_ridge", "rr_gnocchi", "rr_ridge_sat"]
RR_RUNS = ["rr_ridge", "rr_gnocchi", "rr_ridge_sat"]
C = {
    "v4.1.2": MUTED,
    "baseline": INK,
    "rr_ridge": BLUE,
    "rr_gnocchi": ORANGE,
    "rr_ridge_sat": AQUA,
}
MARKER = {
    "v4.1.2": "o",
    "baseline": "s",
    "rr_ridge": "o",
    "rr_gnocchi": "D",
    "rr_ridge_sat": "^",
}
LABEL = {
    "v4.1.2": "v4.1.2 release",
    "baseline": "v4.1.3, no rr",
    "rr_ridge": "rr, ridge 2000",
    "rr_gnocchi": "rr, Gnocchi way",
    "rr_ridge_sat": "ridge + curve",
}
GROUP_C = {"syn": BLUE, "mis": ORANGE, "lof": AQUA}
GROUP_LABEL = {"syn": "synonymous", "mis": "missense", "lof": "pLoF"}


def apply(base: int = 15) -> None:
    """Set the figure defaults; ``base`` is the body text size in points."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": base,
            "axes.titlesize": base + 1,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.labelsize": base,
            "xtick.labelsize": base - 2,
            "ytick.labelsize": base - 2,
            "legend.fontsize": base - 2,
            "legend.frameon": False,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": AXIS,
            "axes.linewidth": 1.0,
            "xtick.color": SECONDARY,
            "ytick.color": SECONDARY,
            "xtick.labelcolor": INK,
            "ytick.labelcolor": INK,
            "axes.labelcolor": INK,
            "text.color": INK,
            "grid.color": GRID,
            "grid.linewidth": 1.0,
            "lines.linewidth": 2.0,
            "lines.markersize": 8,
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.15,
        }
    )


def finish(ax: plt.Axes, grid: str = "y") -> None:
    """Hairline grid behind the marks, no box."""
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=1.0)
        ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=4, width=1, color=AXIS)


def panel(ax: plt.Axes, letter: str, title: str = None, pad: int = 10) -> None:
    """Add a bold panel letter, with an optional short title after it."""
    ax.set_title(f"{letter}  {title}" if title else letter, loc="left", pad=pad)


def note(
    ax: plt.Axes, text: str, x: float = 0.98, y: float = 0.96, ha: str = "right"
) -> None:
    """Small secondary text in axes coordinates (n, medians)."""
    ax.text(
        x,
        y,
        text,
        transform=ax.transAxes,
        ha=ha,
        va="top",
        fontsize=12,
        color=SECONDARY,
    )


def save(fig: plt.Figure, path: str) -> None:
    """Write the figure as a PNG."""
    fig.savefig(path)
    plt.close(fig)
    print(f"wrote {path}")


def wilson(k: int, n: int, z: float = 1.96) -> tuple:
    """95% Wilson interval of ``k / n`` in percent; ``(nan, nan)`` for ``n = 0``."""
    if not n:
        return math.nan, math.nan
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (centre - half), 100 * (centre + half)


def boot_ci(
    values: np.ndarray, stat=np.median, n_boot: int = 1000, seed: int = 0
) -> tuple:
    """95% percentile bootstrap interval of ``stat`` over ``values``."""
    values = np.asarray(values)
    if len(values) < 2:
        return math.nan, math.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(values), (n_boot, len(values)))
    s = stat(values[idx], axis=1)
    return float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))
