"""Shared style and data access for the figures of the JES revision (paper/jes_revision/).

Every figure is drawn from result files (JSON / CSV) written by the analysis scripts; no panel is copied from an image.
Sizes follow the journal column widths (3.25 in single, 6.75 in double); text is 7-8 pt at final size.  Each figure is
saved as vector PDF and as 600 dpi PNG.  Groups are distinguished by marker shape and line style as well as colour
(Okabe-Ito colour-blind-safe palette).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = HERE / "results"
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)

W1, W2 = 3.25, 6.75                     # column widths [in]
INK, SOFT, GRID = "#1a1a1a", "#555555", "#d9d9d9"
BLUE, ORANGE, VERM, GREEN, SKY, PURPLE, GREY = "#0072B2", "#E69F00", "#D55E00", "#009E73", "#56B4E9", "#CC79A7", "#8c8c8c"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5, "ytick.minor.size": 1.5, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "lines.linewidth": 1.0, "lines.markersize": 3.5, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": True,
    "savefig.dpi": 600, "figure.dpi": 150, "axes.edgecolor": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "text.color": INK, "mathtext.default": "regular",
})

LOG = {}                                 # numbers printed on the figures, written to figures/figures.json


def jload(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def rows(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def num(v):
    try:
        x = float(v)
        return x if np.isfinite(x) else np.nan
    except (TypeError, ValueError):
        return np.nan


def col(rs, key):
    return np.array([num(r[key]) for r in rs], float)


def panel(ax, letter, x=-0.02, y=1.04):
    ax.text(x, y, f"({letter})", transform=ax.transAxes, fontsize=8.5, fontweight="bold", va="bottom", ha="right")


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png", dpi=600)
    plt.close(fig)
    print("saved", name)


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def strip(ax, x0, y, width=0.32, seed=0, **kw):
    """Jittered strip of points at position x0 (deterministic)."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y, float)
    ax.plot(x0 + rng.uniform(-width, width, len(y)), y, ls="none", **kw)


def write_log():
    """Merge the numbers of the figures drawn in this run into figures/figures.json."""
    path = FIG / "figures.json"
    old = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    old.update(LOG)
    path.write_text(json.dumps(dict(sorted(old.items())), indent=1, default=float), encoding="utf-8", newline="\n")
