"""Supplementary figure: institutions listed before the return is confirmed (a-c), and the part of the regional excess
due to the former institution in the groups that did or did not list a home institution while abroad (d)
-> AffiliationsBeforeReturn.pdf and .png

Reads results/yearly_affiliations.csv and results/clean_break.csv, written by analysis/clean_break.py. The figure was
added on 31 December 2026 and has the look of the supplement of that date, not the look of style.py.
"""

import logging
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import FIGURES, RESULTS

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)  # the first installed font of the list is used
plt.rcParams.update(
    {
        "font.family": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7,
        "axes.linewidth": 0.6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
    }
)
INK, GRID = "#17252d", "#e3e8ec"
COL = {"O": "#246fab", "A": "#bb571c", "D": "#617787"}
NAME = {"O": "Former institution", "A": "Another institution, former region", "D": "Another region"}
MARK = {"O": "o", "A": "s", "D": "^"}

y = pd.read_csv(RESULTS / "yearly_affiliations.csv")
y = y[y.timing == "all"]
c = pd.read_csv(RESULTS / "clean_break.csv")
c = c[(c.id == "share") & (c.rule == "identifier")].set_index("sample")

fig, ax = plt.subplots(2, 2, figsize=(178 / 25.4, 128 / 25.4))
panels = [
    ("origin_country", "Any institution in the origin country"),
    ("former_institution", "A former institution"),
    ("return_institution", "An institution of the confirmation year"),
]
for a, (col, title), letter in zip(ax.flat[:3], panels, "abc"):
    a.axvspan(0.55, 1.45, color="#f1f3f5", lw=0, zorder=0)
    for r in "OAD":
        q = y[y.route == r].sort_values("years_before_L")
        a.plot(
            q.years_before_L,
            q[col],
            color=COL[r],
            marker=MARK[r],
            ms=3.2,
            lw=1.1,
            label=NAME[r],
            zorder=3,
            markerfacecolor="white" if r != "O" else COL[r],
            markeredgewidth=0.9,
        )
    a.set_xlim(9.5, 0.5)
    a.set_xticks(range(9, 0, -1))
    a.set_ylim(0, 105)
    a.set_yticks(range(0, 101, 25))
    a.set_xlabel("Years before the confirmation year")
    a.set_ylabel("Share of returnees (%)")
    a.grid(axis="y", color=GRID, lw=0.6, zorder=1)
    a.set_axisbelow(True)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    a.set_title(title, loc="left", fontsize=8, fontweight="bold", color=INK, pad=14)
    a.text(-0.16, 1.135, letter, transform=a.transAxes, fontsize=10, fontweight="bold", color=INK, va="center")
    a.text(1.0, 21, "first\nconfirming\nyear", ha="center", va="bottom", fontsize=5.6, color="#5f6b73", linespacing=0.95)
h, l = ax[0, 0].get_legend_handles_labels()
ax[0, 0].legend(
    h,
    l,
    title="Route of return",
    title_fontsize=6.3,
    fontsize=6.3,
    frameon=False,
    loc="upper left",
    bbox_to_anchor=(0.0, 1.02),
    handlelength=2.0,
    labelspacing=0.3,
    alignment="left",
)

a = ax[1, 1]
rows = [
    ("all", "All located returnees"),
    ("not no affiliation in the origin country, B to L-2", "Listed one between baseline and 2 years before confirmation"),
    ("no affiliation in the origin country, B to L-2", "Listed none between baseline and 2 years before confirmation"),
    ("no affiliation in the origin country, B to L-3", "Listed none between baseline and 3 years before confirmation"),
    (
        "no affiliation in the origin country, B to L-2, and return after 6 to 10 years",
        "Listed none (2 years before) and returned after 6 to 10 years",
    ),
]
for i, (key, label) in enumerate(rows):
    r = c.loc[key]
    yy = len(rows) - 1 - i
    colour = INK if i == 0 else COL["O"]
    a.plot([r.lo, min(r.hi, 100)], [yy, yy], color=colour, lw=1.2, zorder=2)
    a.plot(r.value, yy, "o", ms=4.6, color=colour, markerfacecolor="white" if i == 1 else colour, markeredgewidth=1.0, zorder=3)
    a.text(102, yy, f"{r.value:.1f}", va="center", ha="left", fontsize=7, fontweight="bold", color=INK, clip_on=False)
    a.text(1.5, yy + 0.33, label, va="center", ha="left", fontsize=6.6, color=INK)
    a.text(1.5, yy - 0.02, f"n = {int(r.n):,}", va="center", ha="left", fontsize=5.8, color="#5f6b73")
a.set_xlim(0, 100)
a.set_xticks(range(0, 101, 25))
a.set_ylim(-0.45, len(rows) - 0.3)
a.set_yticks([])
a.set_xlabel("Institutional share of the regional excess (%)")
a.grid(axis="x", color=GRID, lw=0.6, zorder=1)
a.set_axisbelow(True)
for s_ in ("top", "right"):
    a.spines[s_].set_visible(False)
a.set_title("Share of the excess at former institutions", loc="left", fontsize=8, fontweight="bold", color=INK, pad=14)
a.text(-0.16, 1.135, "d", transform=a.transAxes, fontsize=10, fontweight="bold", color=INK, va="center")
a.text(
    0.0,
    1.035,
    "By affiliation in the origin country while abroad",
    transform=a.transAxes,
    fontsize=6.6,
    color="#5f6b73",
    va="center",
    ha="left",
)

fig.subplots_adjust(left=0.075, right=0.955, top=0.915, bottom=0.085, wspace=0.34, hspace=0.62)
FIGURES.mkdir(parents=True, exist_ok=True)
fig.savefig(FIGURES / "AffiliationsBeforeReturn.pdf", metadata={"Creator": None, "Producer": None, "CreationDate": None})
fig.savefig(FIGURES / "AffiliationsBeforeReturn.png", dpi=600)
print("saved", FIGURES / "AffiliationsBeforeReturn.pdf")
