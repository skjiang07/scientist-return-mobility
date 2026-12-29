"""Look of all figures: light colours with one fixed colour per series, Arial, axes from zero, no text inside panels."""

import logging

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)  # the first installed font of the list is used

CM = 1 / 2.54
WIDTH = 17.8 * CM
INK, SUB, LINE, GREY = "#222222", "#555555", "#C5CBD1", "#9AA3AC"
O, A, D = "#5B9BD5", "#EE9B5A", "#C9CED3"  # former institution, another one in the former region, another region
HUB, OTHER = "#2F8F83", "#C7A6DB"  # left a research hub, left another region
REFERENCE, GRID, BAND = "#7A7A7A", "#E6E6E6", "#F1EFE8"

plt.rcParams.update(
    {
        "font.family": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 9,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.5,
        "axes.linewidth": 0.7,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "legend.frameon": False,
        "savefig.dpi": 600,
        "figure.dpi": 150,
        "pdf.fonttype": 42,
        "axes.axisbelow": True,
    }
)


def grid(ax, axis):
    ax.grid(True, axis=axis, color=GRID, lw=0.6)
