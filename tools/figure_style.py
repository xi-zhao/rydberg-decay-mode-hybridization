"""Publication-size matplotlib conventions adapted from figures4papers.

Upstream: ChenLiu-1996/figures4papers, scientific-figure-making,
commit e78584f4c1432fb9f9a10f021a2e3f8fa4dfcb15. The upstream skill specifies
conventions, not a Python module. Sizes here are points at the final journal
column width, not the much larger demonstration canvases in that repository.
"""
from pathlib import Path

import matplotlib as mpl
from cycler import cycler

BLUE = "#3775BA"
RED = "#B64342"
GREEN = "#52A65B"
ORANGE = "#D66A2E"
INK = "#272727"
MUTED = "#666666"
LIGHT = "#F0F2F4"
COLORS = (BLUE, RED, GREEN)


def apply_style(font_size=8.5):
    """Use legible sans text, restrained axes and embedded vector fonts.

BLUE/RED/GREEN and BLUE/ORANGE independently pass all-pairs categorical
checks on white (normal vision, protanopia/deuteranopia and contrast).
Neutral reference lines are not categorical series. Always pair multiple
series with explicit legends and, where possible, line/marker differences.
    """
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": font_size,
        "mathtext.fontset": "dejavusans",
        "axes.labelsize": font_size,
        "axes.titlesize": font_size,
        "axes.titleweight": "normal",
        "axes.titlepad": 8,
        "axes.linewidth": 0.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "axes.axisbelow": True,
        "axes.prop_cycle": cycler(color=COLORS),
        "axes.labelcolor": INK,
        "axes.edgecolor": MUTED,
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.labelsize": font_size - 0.5,
        "ytick.labelsize": font_size - 0.5,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "lines.linewidth": 1.35,
        "lines.markersize": 4,
        "legend.fontsize": font_size - 1,
        "legend.frameon": False,
        "legend.handlelength": 2,
        "legend.labelspacing": 0.35,
        "legend.borderaxespad": 0.35,
        "legend.labelcolor": INK,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 300,
    })


def panel_label(ax, letter, *, x=-0.16, y=1.03):
    """Place a consistent panel letter without occupying the data area."""
    return ax.text(x, y, f"({letter})", transform=ax.transAxes, fontsize=10,
                   fontweight="bold", ha="left", va="bottom", color=INK,
                   clip_on=False)


def save_figure(fig, path, *, png=True, tight=True):
    """Export an embedded-font PDF and a 300 dpi white-background preview.

Does not close the figure or write any scientific tables. Fixed PDF timestamps
make unchanged rerenders byte-reproducible in the same software environment.
    """
    path = Path(path).with_suffix(".pdf")
    path.parent.mkdir(parents=True, exist_ok=True)
    options = {"bbox_inches": "tight", "pad_inches": 0.045} if tight else {}
    fig.savefig(path, metadata={"Creator": "OpenQuantum / Matplotlib",
                               "CreationDate": None, "ModDate": None}, **options)
    if png:
        fig.savefig(path.with_suffix(".png"), dpi=300, **options)
    return path
