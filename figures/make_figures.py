"""All figures of the paper and its supplement, drawn from the tables in results/.

usage: python make_figures.py [Fig1 Fig2 Fig3 Fig4 FigS1 FigS2 FigS3]
Writes PDF and PNG (600 dpi) files to figures/output/.
"""

import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Patch, Rectangle

sys.path[:0] = [str(Path(__file__).resolve().parents[1]), str(Path(__file__).resolve().parent)]
from style import *

from settings import FIGURES, RESULTS

THREE = {"identifier": ("Identifier", "o"), "group": ("Group", "s"), "site": ("Site", "D")}
RULES = list(THREE)
FORMER, ANOTHER, ELSEWHERE = "Former institution", "Another institution,\nformer region", "Another region"
DASH = (0, (4, 3))
_tables = {}


# ---------- reading the results ----------
def table(name):
    if name not in _tables:
        _tables[name] = pd.read_csv(RESULTS / (name + ".csv"))
    return _tables[name]


def row(name, id, rule="identifier"):
    t = table(name)
    t = t[(t.id == id) & (t.rule == rule)]
    assert len(t) == 1, (name, id, rule, len(t))
    return t.iloc[0]


def in_note(r):
    """numbers with decimals in the note of a result, for example "early 27.98 late 19.37" """
    return [float(x) for x in re.findall(r"-?\d+\.\d+", r["note"])]


# ---------- drawing ----------
def widen(ax):
    """The limits are set for the published results. Other results, such as those of the demo, can need more room."""
    if not ax.axison:
        return
    box = ax.dataLim
    for low, high, limits, put in ((box.x0, box.x1, ax.get_xlim(), ax.set_xlim), (box.y0, box.y1, ax.get_ylim(), ax.set_ylim)):
        room = 0.04 * (max(high, limits[1]) - min(low, limits[0]))
        if low < limits[0] - 0.01 * room:
            put(low - room, None)
        if high > limits[1] + 0.01 * room:
            put(None, high + room)


def save(fig, name, letters):
    for ax in fig.axes:
        widen(ax)
    for text, x, y in letters:
        fig.text(x, y, text, fontsize=13, fontweight="bold", va="bottom")
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / f"{name}.png", dpi=600)
    fig.savefig(FIGURES / f"{name}.pdf", metadata={"Creator": None, "Producer": None, "CreationDate": None})
    plt.close(fig)
    print("saved", name)


def estimate(ax, place, r, color, marker="o", hollow=False, vertical=False, cap=0.12):
    """marker with its 95% interval; r has value, lo and hi"""
    value, lo, hi = r["value"], r["lo"], r["hi"]
    pair = (lambda along, across: (across, along)) if vertical else (lambda along, across: (along, across))
    if np.isfinite(lo):
        ax.plot(*pair([lo, hi], [place, place]), color=color, lw=1.3, zorder=2)
        for q in (lo, hi):
            ax.plot(*pair([q, q], [place - cap, place + cap]), color=color, lw=1.3, zorder=2)
    face, edge, width = ("white", color, 1.3) if hollow else (color, INK, 0.7)
    ax.plot(*pair(value, place), marker=marker, ms=5.6, mfc=face, mec=edge, mew=width, zorder=4, ls="")


def categories(ax, names):
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names[::-1])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.6, len(names) - 0.4)


def zero(ax):
    ax.axvline(0, color=REFERENCE, lw=0.9, ls=DASH, zorder=1)


def key(ax, handles, ncol=1, x=0, y=1.02, **more):
    """legend above the panel"""
    look = dict(handlelength=1.6, columnspacing=1.2, handletextpad=0.5, labelspacing=0.3, borderaxespad=0)
    return ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(x, y), ncol=ncol, **{**look, **more})


def mark(color, marker="o", hollow=False, label=""):
    face, edge, width = ("white", color, 1.3) if hollow else (color, INK, 0.7)
    return Line2D([0], [0], marker=marker, ls="", color=color, mfc=face, mec=edge, mew=width, ms=5.6, label=label)


def rule_marks():
    return [mark(REFERENCE, m, label=n) for n, m in THREE.values()]


def panels(height, *boxes):
    fig = plt.figure(figsize=(WIDTH, height * CM))
    return fig, *(fig.add_axes(b) for b in boxes)


# ---------- Figure 1: routes, chance, excess by country ----------
def person(ax, x, y, s):
    ax.add_patch(Circle((x, y + s * 0.95), s * 0.52, fc="#6B747D", ec="none", zorder=5))
    style = "round,pad=0,rounding_size=%.3f" % (s * 0.55)
    ax.add_patch(FancyBboxPatch((x - s * 0.62, y - s * 0.95), s * 1.24, s * 1.05, boxstyle=style, fc="#6B747D", ec="none", zorder=5))


def routes_panel(ax):
    def box(x, y, w, h, color, z=1):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.220", fc=color, ec="#C9CFD5", lw=0.9, zorder=z))

    def arrow(p, q, color, bend):
        style = f"arc3,rad={bend}"
        ax.add_patch(
            FancyArrowPatch(
                p, q, arrowstyle="-|>", mutation_scale=11, color=color, lw=2.1, connectionstyle=style, shrinkA=0, shrinkB=0, zorder=6
            )
        )

    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6.1)
    ax.axis("off")
    box(0.05, 1.75, 1.75, 2.6, "#F3F5F7")
    ax.text(0.93, 4.52, "Host country", ha="center", va="bottom", fontsize=8.5)
    person(ax, 0.93, 2.95, 0.52)
    box(3.35, 0.05, 6.6, 5.45, "#FBFBFA")
    ax.text(6.65, 5.62, "Origin country", ha="center", va="bottom", fontsize=8.5)
    for y, h, label, top in ((2.15, 3.1, "Former region", 5.06), (0.32, 1.5, "Another region", 1.63)):
        box(3.65, y, 6.0, h, "#EEF1F4", z=2)
        ax.text(9.45, top, label, ha="right", va="top", fontsize=8.5, color=SUB, zorder=7)
    for y, color, label in ((4.05, O, FORMER), (2.72, A, "Another institution"), (0.78, GREY, "Any institution")):
        ax.add_patch(Rectangle((5.0, y - 0.24), 0.5, 0.5, fc=color, ec=INK, lw=0.7, zorder=7))
        ax.text(5.72, y, label, ha="left", va="center", fontsize=8.5, zorder=7)
    arrow((1.95, 3.45), (4.88, 4.05), O, -0.1)
    arrow((1.95, 3.02), (4.88, 2.74), A, 0.02)
    arrow((1.95, 2.6), (4.88, 0.82), GREY, 0.12)


def exchange_panel(ax):
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6.1)
    ax.axis("off")
    column, line, size = (1.95, 4.75, 8.25), (4.35, 3.2, 2.05, 0.9), 0.74
    left, returned, gets = "AABC", "AABB", [2, 0, 1, 3]  # person k gets the destination of person gets[k]
    for x, label in zip(column, ("Left from", "Returned to", "One exchange")):
        ax.text(x, 5.62, label, ha="center", va="bottom", fontsize=8.5)

    def tile(x, y, letter, hit):
        corner, style = (x - size / 2, y - size / 2), "round,pad=0,rounding_size=.12"
        ax.add_patch(FancyBboxPatch(corner, size, size, boxstyle=style, fc=REFERENCE if hit else "white", ec=REFERENCE, lw=1.1, zorder=4))
        ax.text(x, y - 0.02, letter, ha="center", va="center", fontsize=9, color="white" if hit else INK, zorder=5)

    side = size / 2 + 0.12
    for k, y in enumerate(line):
        person(ax, 0.62, y - 0.02, 0.36)
        tile(column[0], y, left[k], False)
        tile(column[1], y, returned[k], left[k] == returned[k])
        ax.plot([column[0] + side, column[1] - side], [y, y], color=LINE, lw=1.4, zorder=1)
        drawn = returned[gets[k]]
        tile(column[2], y, drawn, left[k] == drawn)
        ends = (column[1] + side, line[gets[k]]), (column[2] - size / 2 - 0.10, y)
        ax.add_patch(FancyArrowPatch(*ends, arrowstyle="-|>", mutation_scale=8, color=GREY, lw=1.2, shrinkA=0, shrinkB=0, zorder=1))


def Fig1():
    H = 18.6
    boxes = (
        (0.030, 12.85, 0.45, 5.15),
        (0.550, 12.85, 0.43, 5.15),
        (0.105, 8.15, 0.36, 2.85),
        (0.70, 8.15, 0.275, 2.85),
        (0.075, 1.15, 0.90, 5.0),
    )
    fig, routes, chance, a, b, c = panels(H, *([x, y / H, w, h / H] for x, y, w, h in boxes))
    routes_panel(routes)
    exchange_panel(chance)
    for j, rule in enumerate(RULES):
        y, left = 2 - j, 0
        for k, color in (("O", O), ("A", A), ("D", D)):
            s = row("routes_and_excess", f"route.{k}.main", rule)["value"]
            a.barh(y, s, left=left, height=0.62, color=color, edgecolor="white", lw=0.8, zorder=2)
            a.text(left + s / 2, y + (0 if s > 8 else 0.47), "%.1f" % s, ha="center", va="center", fontsize=8.5, color=INK, zorder=3)
            left += s
    categories(a, [n for n, _ in THREE.values()])
    a.set_xlim(0, 100)
    a.set_xlabel("Share of returnees (%)")
    handles = [Patch(color=O, label=FORMER), Patch(color=A, label=ANOTHER), Patch(color=D, label=ELSEWHERE)]
    key(a, handles, 3, x=-0.255, y=1.05, columnspacing=1.0, handlelength=1.2)
    lines = (("S", "Former region", REFERENCE), ("O", FORMER, O), ("A", ANOTHER, A))
    for j, (k, _, color) in enumerate(lines):
        y = 2 - j
        observed, by_chance = (row("routes_and_excess", f"{q}.{k}.main")["value"] for q in ("obs", "exp"))
        b.plot([by_chance, observed], [y, y], color=color, lw=2, zorder=2)
        b.plot(by_chance, y, "o", ms=6.4, mfc="white", mec=color, mew=1.5, zorder=3)
        b.plot(observed, y, "o", ms=6.4, mfc=color, mec=INK, mew=0.7, zorder=3)
    categories(b, [n for _, n, _ in lines])
    b.set_xlim(0, 65)
    b.set_xlabel("Share of returnees (%)")
    grid(b, "x")
    key(b, [mark(REFERENCE, label="Observed"), mark(REFERENCE, hollow=True, label="Expected")], 2, x=0, y=1.06)
    t = table("excess_by_country")
    t = t[t.rule == "identifier"].sort_values("excess_region", ascending=False).reset_index(drop=True)
    for i, q in t.iterrows():
        c.plot([i, i], sorted([q.excess_region, q.excess_old]), color="#D5D9DD", lw=2, zorder=1)
    size = lambda n: 18 + 0.10 * n
    c.scatter(t.index, t.excess_region, s=size(t.n), color=REFERENCE, edgecolor=INK, linewidth=0.7, zorder=2, alpha=0.95)
    c.scatter(t.index, t.excess_old, s=size(t.n), color=O, edgecolor=INK, linewidth=0.7, zorder=3, alpha=0.9)
    c.set_xticks(t.index)
    c.set_xticklabels(t.orig)
    c.set_xlim(-0.8, len(t) - 0.2)
    c.set_ylim(0, 75)
    c.set_ylabel("Excess (percentage points)")
    c.set_xlabel("Origin country")
    grid(c, "y")
    sizes = [
        Line2D([0], [0], marker="o", ls="", mfc="white", mec=INK, mew=0.7, ms=np.sqrt(size(n)), label=f"{n:,} people")
        for n in (100, 500, 1200)
    ]
    key(c, [mark(REFERENCE, label="Former region"), mark(O, label=FORMER)] + sizes, 5, y=1.03)
    places = ((0.004, 18.0), (0.520, 18.0), (0.004, 11.95), (0.520, 11.95), (0.004, 6.3))
    save(fig, "Fig1", [(s, x, y / H) for s, (x, y) in zip("abcde", places)])


FOUR = ((0.004, 0.955), (0.520, 0.955), (0.004, 0.462), (0.520, 0.462))


def letters(places):
    return [(s, x, y) for s, (x, y) in zip("abcd", places)]


# ---------- Figure 2: change with time ----------
def Fig2():
    fig, a, b, c, d = panels(
        16.0, [0.095, 0.60, 0.375, 0.255], [0.60, 0.60, 0.375, 0.255], [0.205, 0.105, 0.265, 0.30], [0.725, 0.105, 0.25, 0.30]
    )
    t = table("yearly_rates")
    t = t[t.rule == "identifier"]
    series = (("O", FORMER, "o", O), ("A", "Another institution, former region", "s", A), ("D", ELSEWHERE, "^", GREY))
    for k, _, m, color in series:
        a.plot(t.year, t["rate_" + k], "-", color=color, lw=1.8, marker=m, ms=5.4, mec=INK, mew=0.6, zorder=3)
    a.set_xticks(range(2, 11))
    a.set_xlim(1.6, 10.4)
    a.set_ylim(0, 10)
    a.set_xlabel("Years since the move")
    a.set_ylabel("Returns per 1,000 people\nwithout a confirmed return")
    grid(a, "y")
    a.axvline(5.5, color=REFERENCE, lw=0.9, ls=DASH)
    key(a, [Line2D([0], [0], color=color, marker=m, mec=INK, mew=0.6, ms=5.4, lw=1.8, label=n) for _, n, m, color in series], 1, y=1.04)

    dashes = ("-", "--", ":")
    for id, color in (("C2.institution", O), ("C2.region", A)):
        for (rule, (_, m)), ls in zip(THREE.items(), dashes):
            main = rule == "identifier"
            look = dict(color=color, lw=2 if main else 1.5, ls=ls, marker=m, ms=5.8, mec=INK, mew=0.6, alpha=1 if main else 0.75, zorder=3)
            b.plot([0, 1], in_note(row("main_comparisons", id, rule)), **look)
    b.set_xticks([0, 1])
    b.set_xticklabels(["2–5 years", "6–10 years"])
    b.set_xlim(-0.18, 1.18)
    b.set_ylim(0, 35)
    b.set_ylabel("Excess\n(percentage points)")
    b.set_xlabel("Time to return")
    grid(b, "y")
    lines = [
        Line2D([0], [0], color=O, lw=2, label=FORMER),
        Line2D([0], [0], color=A, lw=2, label="Former region, if not back at the institution"),
    ]
    b.add_artist(key(b, lines, 1, x=0, y=1.13, handlelength=1.6))
    lines = [
        Line2D([0], [0], color=REFERENCE, lw=1.5, ls=ls, marker=m, ms=5, mec=INK, mew=0.6, label=n)
        for (n, m), ls in zip(THREE.values(), dashes)
    ]
    key(b, lines, 3, x=0, y=1.04, handlelength=2.4)

    lines = (
        ("C2.institution", FORMER, O),
        ("C2.region", "Former region,\nif not back at\nthe institution", A),
        ("C2.main", "Difference", REFERENCE),
    )
    c.axvspan(-3.6, 3.6, color=BAND, zorder=0)  # change that would match the fall for the institution
    for j, (id, _, color) in enumerate(lines):
        for q, (rule, (_, m)) in enumerate(THREE.items()):
            estimate(c, 2 - j + 0.24 - 0.24 * q, row("main_comparisons", id, rule), color, m, cap=0.07)
    categories(c, [n for _, n, _ in lines])
    c.set_xlim(-16, 16)
    c.set_xticks([-15, -10, -5, 0, 5, 10, 15])
    c.set_xlabel("Change in the excess, later minus\nearly (percentage points)")
    grid(c, "x")
    zero(c)
    key(c, rule_marks() + [Patch(color=BAND, label="Within 3.6 points")], 2, x=-0.42)

    lines = (
        ("time_since_departure", "time.O.cell", "Same period"),
        ("time_since_departure", "time.O.entry_year", "Same year of leaving"),
        ("time_since_departure", "time.O.return_year", "Same year of return"),
        ("time_since_departure", "time.O.no_isolated_year", "No earlier single\nyear at home"),
        ("time_since_departure", "time.O.all_confirmed", "All confirmed\nreturnees"),
        ("orcid_job_histories", "orcid.O", "Job histories\n(ORCID)"),
    )
    for j, (name, id, _) in enumerate(lines):
        estimate(d, len(lines) - 1 - j, row(name, id), O, hollow=name.startswith("orcid"))
    categories(d, [n for _, _, n in lines])
    d.set_xlim(-22, 2)
    d.set_xlabel("Change in return to the former\ninstitution (percentage points)")
    grid(d, "x")
    zero(d)
    save(fig, "Fig2", letters(FOUR))


# ---------- Figure 3: region without the former institution ----------
def Fig3():
    boxes = [0.105, 0.615, 0.365, 0.295], [0.60, 0.615, 0.375, 0.295], [0.095, 0.105, 0.375, 0.31], [0.60, 0.105, 0.375, 0.31]
    fig, a, b, c, d = panels(15.8, *boxes)
    for j, rule in enumerate(RULES):
        observed, by_chance = (row("main_comparisons", f"C1.{q}.main", rule)["value"] for q in ("obs", "exp"))
        a.barh(2 - j + 0.19, observed, height=0.34, color=A, edgecolor="white", zorder=2)
        a.barh(2 - j - 0.19, by_chance, height=0.34, color="white", edgecolor=A, lw=1.2, zorder=2)
    categories(a, [n for n, _ in THREE.values()])
    a.set_xlim(0, 32)
    a.set_xlabel("Return to the former region (%)")
    grid(a, "x")
    key(a, [Patch(color=A, label="Observed"), Patch(facecolor="white", edgecolor=A, lw=1.2, label="Expected")], 2, x=0)

    place = (0, 1.45, 2.6, 4.25, 5.1, 5.95, 6.8)
    found = [row("main_comparisons", "C1.main", rule) for rule in RULES]
    found += [row("narrower_comparisons", f"distance.{km}.main", "site") for km in (10, 25, 50, 100)]
    for x, r, m in zip(place, found, "osDvvvv"):
        estimate(b, x, r, A, m, vertical=True, cap=0.13)
    b.set_xticks(place)
    b.set_xticklabels(["Identifier", "Group", "Site", "10", "25", "50", "100"])
    b.axvline(3.42, color=REFERENCE, lw=0.8, ls=DASH)
    b.set_xlim(-0.75, 7.4)
    b.set_ylim(0, 18)
    b.set_yticks([0, 5, 10, 15])
    b.set_ylabel("Excess\n(percentage points)")
    grid(b, "y")
    for x, label in ((1.3, "Former institution\nbarred"), (5.5, "All institutions within\nthis distance (km) barred")):
        b.text(x, -0.125, label, transform=b.get_xaxis_transform(), ha="center", va="top", fontsize=8.5)

    for j, rule in enumerate(RULES):
        for id, shift, hollow in (("pretie.connected.main", -0.16, False), ("pretie.not_connected.main", 0.16, True)):
            estimate(c, j + shift, row("earlier_links", id, rule), A, hollow=hollow, vertical=True, cap=0.07)
    c.set_xticks(range(3))
    c.set_xticklabels([n for n, _ in THREE.values()])
    c.set_xlim(-0.55, 2.55)
    c.set_ylim(0, 45)
    c.set_yticks([0, 10, 20, 30, 40])
    c.set_ylabel("Excess\n(percentage points)")
    grid(c, "y")
    key(c, [mark(A, label="Linked before leaving"), mark(A, hollow=True, label="Not linked")], 2, x=0)

    t = table("coauthors_shares")
    for version, shift, hollow in (("all", -0.13, False), ("clean", 0.13, True)):
        for j, (k, color) in enumerate((("O", O), ("A", A), ("D", GREY))):
            estimate(d, j + shift, t[(t.version == version) & (t.route == k)].iloc[0], color, hollow=hollow, vertical=True, cap=0.07)
    d.set_yticks([0, 20, 40, 60, 80])
    d.set_xticks(range(3))
    d.set_xticklabels(["Former\ninstitution", "Another institution,\nformer region", "Another\nregion"])
    d.set_xlim(-0.55, 2.55)
    d.set_ylim(0, 80)
    d.set_ylabel("Published again with a former\nlocal co-author (%)")
    grid(d, "y")
    key(d, [mark(REFERENCE, label="All returnees"), mark(REFERENCE, hollow=True, label="Confirmed without them")], 2, x=0)
    save(fig, "Fig3", letters(FOUR))


# ---------- Figure 4: research hubs and other regions ----------
def Fig4():
    boxes = [0.185, 0.615, 0.285, 0.295], [0.70, 0.615, 0.275, 0.295], [0.095, 0.105, 0.375, 0.31], [0.60, 0.105, 0.375, 0.31]
    fig, a, b, c, d = panels(15.8, *boxes)
    main = "main_comparisons"
    lines = [("Former region", *in_note(row("hub_comparisons", "hub.S.main"))), (FORMER, *in_note(row("hub_comparisons", "hub.O.main")))]
    lines.append((ANOTHER, row(main, "C3.other.main")["value"], row(main, "C3.hub.main")["value"]))
    for j, (_, other, hub) in enumerate(lines):
        y = 2 - j
        a.plot([other, hub], [y, y], color=LINE, lw=2, zorder=1)
        a.plot(other, y, "o", ms=7, mfc=OTHER, mec=INK, mew=0.7, zorder=3)
        a.plot(hub, y, "o", ms=7, mfc=HUB, mec=INK, mew=0.7, zorder=3)
    categories(a, [n for n, _, _ in lines])
    a.set_xlim(0, 65)
    a.set_xlabel("Share of returnees (%)")
    grid(a, "x")
    key(a, [mark(HUB, label="Left a research hub"), mark(OTHER, label="Left another region")], 2, x=-0.42)

    lines = [(n, row(main, "C3.main", rule), m) for rule, (n, m) in THREE.items()]
    lines += [
        (f"Printed addresses,\n{n}", row("printed_addresses", f"address.C3.{k}.a.main"), m)
        for k, n, m in (("program", "program", "^"), ("model", "AI model", "v"))
    ]
    for j, (_, r, m) in enumerate(lines):
        estimate(b, len(lines) - 1 - j, r, HUB, m)
    categories(b, [n for n, _, _ in lines])
    b.set_xlim(0, 18)
    b.set_xlabel("Hubs minus other regions\n(percentage points)")
    grid(b, "x")
    b.axhline(1.5, color=REFERENCE, lw=0.8, ls=DASH)

    for j, (rule, (_, m)) in enumerate(THREE.items()):
        for id, shift, hollow in (("supply.C3.none.main", -0.14, False), ("supply.C3.number.main", 0.14, True)):
            estimate(c, j + shift, row("number_of_institutions", id, rule), HUB, m, hollow=hollow, vertical=True, cap=0.07)
    c.set_xticks(range(3))
    c.set_xticklabels([n for n, _ in THREE.values()])
    c.set_xlim(-0.55, 2.55)
    c.set_ylim(-5, 18)
    c.axhline(0, color=REFERENCE, lw=0.9, ls=DASH)
    c.set_ylabel("Hubs minus other regions\n(percentage points)")
    grid(c, "y")
    key(c, [mark(HUB, label="As observed"), mark(HUB, hollow=True, label="Same number of institutions")], 2, x=0)

    t = table("hub_difference_by_country")
    t = t[t.rule == "identifier"].sort_values("gap", ascending=False).reset_index(drop=True)
    size = lambda n: 14 + 0.28 * n
    d.vlines(t.index, 0, t.gap, color=LINE, lw=2, zorder=1)
    d.scatter(t.index, t.gap, s=size(t.weight), color=HUB, edgecolor=INK, linewidth=0.7, zorder=3)
    d.axhline(0, color=REFERENCE, lw=0.9)
    d.set_xticks(t.index)
    d.set_xticklabels(t.orig, fontsize=8, rotation=90)
    d.set_xlim(-0.8, len(t) - 0.2)
    d.set_ylim(-10, 35)
    d.set_ylabel("Hubs minus other regions\n(percentage points)")
    d.set_xlabel("Origin country")
    grid(d, "y")
    sizes = [
        Line2D([0], [0], marker="o", ls="", mfc=HUB, mec=INK, mew=0.7, ms=np.sqrt(size(n)), label=f"weight {n}") for n in (20, 150, 450)
    ]
    key(d, sizes, 3, x=0)
    save(fig, "Fig4", letters(FOUR))


# ---------- Supplementary figures ----------
def FigS1():
    """other samples and other intervals"""
    boxes = [0.205, 0.595, 0.265, 0.31], [0.71, 0.595, 0.265, 0.31], [0.205, 0.09, 0.265, 0.31], [0.71, 0.09, 0.265, 0.31]
    fig, a, b, c, d = panels(17.4, *boxes)
    samples = (
        ("Main sample", "main_comparisons", "%s.main"),
        ("Left 2015–2019", "main_comparisons", "%s.second"),
        ("Return within\nfive years", "main_comparisons", "%s.five_years"),
        ("Left by 2009", "narrower_comparisons", "%s.by2009"),
    )
    region, hubs = (
        "Former region without the former\ninstitution, excess (points)",
        "Another institution, hubs minus\nother regions (points)",
    )
    for ax, k, color, label in ((a, "C1", A, region), (b, "C3", HUB, hubs)):
        for j, (_, name, id) in enumerate(samples):
            for q, (rule, (_, m)) in enumerate(THREE.items()):
                estimate(ax, len(samples) - 1 - j + 0.24 - 0.24 * q, row(name, id % k, rule), color, m, cap=0.07)
        categories(ax, [n for n, _, _ in samples])
        ax.set_xlabel(label)
        key(ax, rule_marks(), 3, x=-0.20)
    intervals = (
        ("Main interval", "lo", "hi"),
        ("Six-point\nweights", "webb_lo", "webb_hi"),
        ("Leave-one-out\n$t$ interval", "jack_lo", "jack_hi"),
        ("Range, one\ncountry left out", "loo_min", "loo_max"),
    )
    for ax, id, color, label in (
        (c, "C2.main", REFERENCE, "Region minus institution, later\nminus early (points)"),
        (d, "C3.main", HUB, hubs),
    ):
        for j, (_, lo, hi) in enumerate(intervals):
            for q, (rule, (_, m)) in enumerate(THREE.items()):
                r = row("main_comparisons", id, rule)
                estimate(ax, len(intervals) - 1 - j + 0.24 - 0.24 * q, dict(value=r["value"], lo=r[lo], hi=r[hi]), color, m, cap=0.07)
        categories(ax, [n for n, _, _ in intervals])
        ax.set_xlabel(label)
    for ax in (a, b, c, d):
        ax.set_xlim(0, 20)
        ax.set_xticks([0, 5, 10, 15, 20])
        grid(ax, "x")
    save(fig, "FigS1", letters(((0.004, 0.945), (0.520, 0.945), (0.004, 0.425), (0.520, 0.425))))


def FigS2():
    """printed addresses"""
    boxes = [0.205, 0.60, 0.265, 0.28], [0.71, 0.60, 0.265, 0.28], [0.105, 0.10, 0.365, 0.33], [0.71, 0.10, 0.265, 0.33]
    fig, a, b, c, d = panels(16.6, *boxes)
    readers = (
        ("model", "AI model", "v"),
        ("program", "Program", "^"),
        ("corrected", "Corrected program,\ngroups count as one", "s"),
        ("corrected_names", "Corrected program,\nnames only", "o"),
    )
    t = table("printed_address_readings")
    t = t[(t["sample"] == "main") & (t.group == "all")].set_index("reader")
    for j, (reader, _, m) in enumerate(readers):
        y, left = len(readers) - 1 - j, 0
        for k, color in (("same", O), ("not_readable", D), ("different", A)):
            s = t.loc[reader, "share_" + k]
            a.barh(y, s, left=left, height=0.62, color=color, edgecolor="white", lw=0.8, zorder=2)
            if s >= 5:
                a.text(left + s / 2, y, "%.0f" % s, ha="center", va="center", fontsize=8.5, color=INK)
            left += s
        for name, shift, hollow in (("main", 0.15, False), ("second", -0.15, True)):
            estimate(b, y + shift, row("printed_addresses", f"address.C3.{reader}.a.{name}"), HUB, m, hollow=hollow, cap=0.08)
    categories(a, [n for _, n, _ in readers])
    a.set_xlim(0, 100)
    a.set_xlabel("Returns through another\ninstitution (%)")
    key(a, [Patch(color=O, label="Same"), Patch(color=D, label="Not readable"), Patch(color=A, label="Different")], 3, x=-0.42)
    categories(b, [n for _, n, _ in readers])
    b.set_xlim(0, 18)
    b.set_xticks([0, 5, 10, 15])
    b.set_xlabel("Hubs minus other regions\n(percentage points)")
    grid(b, "x")
    key(b, [mark(HUB, label="Main sample"), mark(HUB, hollow=True, label="Left 2015–2019")], 2, x=-0.30)

    t = table("former_institution_in_address")
    c.bar(t.years, t.named_percent, width=0.66, color=O, zorder=2)
    c.set_xticks(range(2, 11))
    c.set_xlim(1.4, 10.6)
    c.set_ylim(0, 100)
    c.set_yticks(range(0, 101, 20))
    c.set_xlabel("Years since the move")
    c.set_ylabel("Address names the former\ninstitution or its group (%)")
    grid(c, "y")

    lines = []
    for label, id, end, color in (("Region", "C1", ".main", A), ("Time", "C2", "", REFERENCE)):
        lines.append((label + ", group rule", row("main_comparisons", id + ".main", "group"), color, "s"))
        for reader, name, m in (("program", "program", "^"), ("model", "AI model", "v")):
            lines.append((f"{label}, {name}", row("printed_addresses", f"address.{id}.{reader}.a{end}", "group"), color, m))
    for j, (_, r, color, m) in enumerate(lines):
        estimate(d, len(lines) - 1 - j, r, color, m, cap=0.13)
    categories(d, [n for n, _, _, _ in lines])
    d.set_xlim(0, 18)
    d.set_xticks([0, 5, 10, 15])
    d.set_xlabel("Percentage points")
    grid(d, "x")
    save(fig, "FigS2", letters(((0.004, 0.935), (0.520, 0.935), (0.004, 0.465), (0.520, 0.465))))


def FigS3():
    """narrower comparisons and returnees without a known region"""
    fig, a, b = panels(13.8, [0.30, 0.46, 0.58, 0.44], [0.30, 0.10, 0.58, 0.17])
    lines = (
        ("supply", "Comparable former regions"),
        ("noties", "Linked institutions barred"),
        ("noties_supply", "Both"),
        ("noties_supply_both", "Both, and new institution\nin both years of the return"),
        ("octave", "Both, regions within\na factor of two"),
    )
    for j, (id, _) in enumerate(lines):
        y = len(lines) - 1 - j
        r = row("narrower_comparisons", f"nestpre.{id}.restricted")
        estimate(a, y + 0.15, r, A, cap=0.08)
        estimate(a, y - 0.15, row("narrower_comparisons", f"nestpre.{id}.plain"), REFERENCE, hollow=True, cap=0.08)
        a.text(1.02, y, f"n = {int(r['n']):,}", ha="left", va="center", fontsize=8.5, color=SUB, transform=a.get_yaxis_transform())
    categories(a, [n for _, n in lines])
    a.set_xlim(0, 20)
    a.set_xticks([0, 5, 10, 15, 20])
    a.set_xlabel("Excess (percentage points)")
    grid(a, "x")
    key(a, [mark(A, label="Narrower comparison"), mark(REFERENCE, hollow=True, label="Wide comparison, same people")], 2, x=0)

    t = table("unknown_regions")
    lines = (
        ("route A, hub", "Return through another\ninstitution, hubs minus\nother regions", HUB),
        ("change in regional", "Return to the former\nregion, later minus early", A),
    )
    for j, (start, _, color) in enumerate(lines):
        for rule, alpha in (("miss", 0.35), ("possible", 1)):
            q = t[t.quantity.str.startswith(start) & (t.rule == rule)].iloc[0]
            b.plot([q.lower, q.upper], [1 - j, 1 - j], color=color, lw=7, alpha=alpha, solid_capstyle="butt", zorder=2)
        b.plot(q.known_only, 1 - j, "o", ms=6, mfc="white", mec=INK, mew=1.2, zorder=4)
    categories(b, [n for _, n, _ in lines])
    b.set_xlim(-22, 26)
    b.set_xlabel("Possible range (percentage points)")
    grid(b, "x")
    zero(b)
    bars = [
        Line2D([0], [0], color=REFERENCE, lw=7, alpha=0.35, label="Any region possible"),
        Line2D([0], [0], color=REFERENCE, lw=7, label="Only regions the records allow"),
    ]
    key(b, bars, 2, x=0, handletextpad=1.0, handlelength=2.0)
    save(fig, "FigS3", [("a", 0.004, 0.935), ("b", 0.004, 0.315)])


if __name__ == "__main__":
    for name in sys.argv[1:] or ["Fig1", "Fig2", "Fig3", "Fig4", "FigS1", "FigS2", "FigS3"]:
        globals()[name]()
