"""Reporting only. Recover the two exploratory test families from unrounded
figure inputs. Never fit a model or alter an estimate or interval.
"""

import csv, math, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = {
    "3": [
        "Excess, hubs",
        "Excess, other regions",
        "Hub minus other excess",
        "Multiple, hubs",
        "Multiple, other regions",
        "Ratio of multiples",
        "Unlinked, any topic fit",
        "Unlinked, similar topic fit",
        "One identifier at each end",
        "Beyond 50 km",
        "Observed gap",
        "Expected gap, full exchange",
        "Excess gap, initial exchange",
        "Excess gap, full exchange",
        "Change in excess gap",
        "Coverage, all groups",
        "Coverage, equal counts",
        "Change in coverage gap",
    ],
    "4": [
        "Add personal coverage",
        "Replace one peer",
        "Add to the peer mean",
        "Former versus other region",
        "Which other region, weighted",
        "Region, total",
        "Organization given region",
        "Relative gain difference (pp)",
        "Paired gain difference",
        "Wider sets",
        "Add subfield",
        "Exclude later links",
        "Equal country weights",
        "Later cohort",
        "Local, main",
        "Local, no later links",
        "Local, later cohort",
        "Elsewhere, main",
        "Elsewhere, no later links",
        "Elsewhere, later cohort",
        "Local minus elsewhere",
    ],
}


def holm(ps):
    # Ties get the same maximum. Order of the returned vector is the input order.
    out = [0.0] * len(ps)
    top = 0.0
    for i, k in enumerate(sorted(range(len(ps)), key=ps.__getitem__)):
        assert math.isfinite(ps[k]) and 0 <= ps[k] <= 1
        top = max(top, (len(ps) - i) * ps[k])
        out[k] = min(top, 1.0)
    return out


def stars(p):
    return "".join("*" for q in (0.05, 0.01, 0.001) if p < q)


def tests(rows):
    return [(i, r) for i, r in enumerate(rows[1:], 2) if r[13] not in ("", None)]


def raw(rows):
    return [float(r[13]) for _, r in tests(rows)]


def adjust(group):
    # Each family consists of all distinct tested rows in the corresponding
    # display, including sensitivity results. Descriptive rows are kept intact.
    allps = sum([raw(group[k]) for k in ("3", "4")], [])
    together = iter(holm(allps))
    table = [
        [
            "Panel",
            "Comparison",
            "Worksheet row",
            "People",
            "Estimate",
            "Raw P",
            "Holm within",
            "Holm across 39",
            "Figure stars",
        ]
    ]
    for k in ("3", "4"):
        rows = group[k]
        assert len(tests(rows)) == len(LABELS[k])
        assert rows[0][13] == "P (two-sided)"
        n = 17 if k == "3" else 16
        for r in rows:
            del r[n:]
        rows[0][14] = "Figure stars"
        rows[0].extend(["Holm within", "Holm across 39"])
        for r in rows[1:]:
            r.extend(["", ""])
        for (i, r), p, name in zip(tests(rows), holm(raw(rows)), LABELS[k], strict=True):
            joint = next(together)
            assert str(r[0]).startswith(k) and joint + 1e-14 >= p
            r[14] = stars(p)
            r[-2:] = [p, joint]
            table.append([r[0], name, i, int(r[4]), float(r[5]), float(r[13]), p, joint, stars(p)])
    assert next(together, None) is None
    return table


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.reader(f))


def generate(root):
    d = {k: read(root / ("Fig_" + k + ".csv")) for k in ("3", "4")}
    t = adjust(d)
    for f, rows in [*[(f"Fig_{k}.csv", d[k]) for k in d], ("Multiplicity.csv", t)]:
        with (root / f).open("w", encoding="utf-8", newline="") as fp:
            csv.writer(fp).writerows(rows)
    return t


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
