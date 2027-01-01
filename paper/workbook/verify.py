"""Read-only verification of cached Excel results and of all imported values."""

import csv, sys, math, json, zipfile, xml.etree.ElementTree as ET
from pathlib import Path
from fingerprints import signature

if not __debug__:
    raise RuntimeError("Run without -O.")
x = Path(__file__).resolve().parent
xw = Path(sys.argv[1]) if len(sys.argv) > 1 else x / "Source_Data.xlsx"
a = json.loads((x / "data.json").read_text(encoding="utf-8"))
reference = json.loads((x / "sheets.json").read_text(encoding="utf-8"))
m = {}
nf = 0
nr = 0
empty_stars = 0


def letter(q):
    return chr(q + 65)


def eq(x, y):
    if isinstance(y, (int, float)):
        return isinstance(x, (int, float)) and math.isclose(x, y, rel_tol=1e-11, abs_tol=1e-8)
    return (x if x is not None else "") == (y if y is not None else "")


def check(sheet, sr, rows, c0=0):
    global nr
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            key = letter(c0 + j) + str(sr + i)
            assert eq(m[sheet].get(key), val), (sheet, key, m[sheet].get(key), val)
            nr += 1


with zipfile.ZipFile(xw) as z:
    assert not z.testzip()
    assert not any("externalLinks" in n or n.startswith("xl/vba") for n in z.namelist())
    sh = ["".join(t.itertext()) for t in ET.fromstring(z.read("xl/sharedStrings.xml"))]
    names = [v.get("name") for v in ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")]
    assert names == list(reference), "Sheet order or names differ from the release."
    assert len(names) == 10 + len(a["figs"]) + len(a["extra"]) + len(a["notes31"])
    for h, name in enumerate(names, 1):
        w = ET.fromstring(z.read("xl/worksheets/sheet%d.xml" % h))
        actual = signature(w, sh)
        assert (
            actual == reference[name]
        ), f"{name}: cell, formula or cached value differs from the reference. Use the original workbook."
        cells = {}
        for c in w.findall(".//{*}c"):
            t = c.get("t", "n")
            key = c.get("r")
            v = c.findtext("{*}v")
            assert t != "e", (name, key, v)
            if c.find("{*}f") is not None:
                nf += 1
                if v is None:
                    assert (
                        t == "str"
                        and c.findtext("{*}f").startswith("IF(")
                        and "Guide!$B$20" in c.findtext("{*}f")
                    )
                    if name in ("Fig 3", "Fig 4"):
                        assert a["figs"][name][int(key[1:]) - 1][-2] >= 0.05
                    elif name == "Holm tests":
                        assert cells["G" + key[1:]] >= 0.05
                    else:
                        assert (
                            cells[
                                letter(ord(key[0]) - 66 - 1 * (name == "Geography tests")) + key[1:]
                            ]
                            >= 0.05
                        ), (name, key)
                    empty_stars += 1
            if v is None:
                continue
            cells[key] = sh[int(v)] if t == "s" else float(v) if t == "n" else v
        m[name] = cells
    check("Holm tests", 1, a["holm"])
    assert len(a["holm"]) == 40 and a["holm"][18][1] == "Change in coverage gap"
    f3 = a["figs"]["Fig 3"]
    assert abs(f3[34][5] - f3[33][5] + f3[30][5]) < 1e-9
    assert f3[34][10] == "coverage_changes.csv" and f3[34][14] == "***"
    sph = a["holm"][1:]
    combined = sorted([r[5] for r in sph])
    pmax = 0
    h = 0
    for start, stop, fg in [(0, 18, "Fig 3"), (18, 39, "Fig 4")]:
        high = 0
        for j, p in enumerate(sorted([row[5] for row in sph[start:stop]])):
            high = min(1, max(high, (stop - start - j) * p))
            pmax = min(1, max(pmax, (39 - h) * combined[h]))
            check(
                "Holm tests",
                47 + h,
                [[fg, j + 1, stop - start - j, p, high, h + 1, 39 - h, combined[h], pmax]],
            )
            h += 1
    for k, v in (a["figs"] | a["notes31"]).items():
        check(k, 1, v)
    for k, v in a["extra"].items():
        check(k, 3, [v["header"]] + v["rows"])
    for k, i, j in [
        ("Further estimates", 2, "supp"),
        ("Pairs", 3, "cells"),
        ("Flows", 3, "flows"),
        ("Planned tests", 11, "primary"),
        ("Planned tests", 5, "adjusted"),
    ]:
        check(k, i, a[j])
    check("Fit and return", 5, [v[1:] for v in a["fit"]], 1)
    check("Fit and return", 16, [v[1:] for v in a["depart"]], 1)
    check("Geography tests", 5, [v[:6] for v in a["geo"]])
    check("Geography tests", 23, a["cuts"])
    check("Geography tests", 5, [[v[-1]] for v in a["geo"]], 7)
    check(
        "Guide",
        52,
        [
            [10595, 7777 / 10595 * 100, 7435 / 10595 * 100, -342 / 10595 * 100, 0.02276, 0.06828],
            [10595, 20.46700589007993, 17.800094194550645, -2.666911695529285, 0.00061, 0.00244],
        ],
        1,
    )
    for j in (0, 1):
        r = a["figs"]["Fig 4"][6 + j]
        check("Guide", 6 + j, [[r[4], r[5], r[6], r[7], r[13], a["figs"]["Fig 4"][8 + j][5]]], 1)
    for j in (0, 1):
        f = a["figs"]["Fig 3"]
        i = 1 + 3 * j
        check("Guide", 59 + j, [[f[i][4], f[i][5], f[i + 1][5], f[i + 2][5], f[8 + j][5]]], 1)
    for j, i in enumerate((17, 20, 23)):
        r = a["figs"]["Fig 4"][i]
        check("Guide", 66 + j, [[r[4], r[5], r[6], r[7], r[13], r[-2]]], 1)
    check("Pairs", 78, [[10595, 460698, 395200, 4737, -342]], 2)
    check("Flows", 28, [[2818, 7777, 548, 1020, 1362, 1807, 10595, 4737, -342]], 1)
    for nm, first, offset, src in [
        ("Human review", 5, 0, "rev"),
        ("Human review", 17, 0, "cross"),
        ("Human review", 25, 0, "ci"),
        ("Human review", 33, 0, "auto"),
        ("Human review", 43, 0, "qa"),
        ("Calibration", 5, 0, "mp"),
        ("Calibration", 21, 0, "sm"),
        ("Calibration", 28, 0, "out"),
        ("Calibration", 41, 0, "tipping"),
        ("Calibration", 52, 0, "op"),
        ("Calibration", 52, 5, "dif"),
        ("Calibration", 56, 1, "miss"),
    ]:
        check(nm, first, a["audit27"][src], offset)
    check("Human review", 17, [[117 / 140], [204 / 224], [36 / 56], [224 / 280], [1]], 9)
    check("Calibration", 23, [[80]], 2)
    check("Calibration", 23, [["No"]], 5)
    assert "unverified" not in str(m).lower()
    check("Calibration", 56, [[10.46848272867884]], 10)
    check("Calibration", 62, a["audit27"]["survey"])
    check("Calibration", 62, [[9.92260686203857]], 9)
    assert (
        len(a["figs"]) == 15
        and len(a["figs"]["Fig S11"]) == 87
        and len(a["notes31"]["N40 Checks"]) == 106
    )
    assert nf == 1676 and nr == 26635 and empty_stars == 149
    for sh in ["Fig 2", "Fig S7", "Fig S8"] + list(a["notes31"]):
        assert sh in names
    assert "pending" not in str(m["Guide"]).lower()
    assert "unreturned" not in str(m["Guide"]).lower()
print(
    json.dumps(
        dict(
            sheets=len(names),
            fingerprinted_cells=sum(v["cells"] for v in reference.values()),
            rows_of_figure_data=sum(len(v) - 1 for v in a["figs"].values()),
            formulas=nf,
            expected_blank_stars=empty_stars,
            comparisons=nr,
            errors=0,
        )
    )
)

# Only a workbook matching every release fingerprint reaches the export step.
# Write values only. The input workbook is never opened for writing.
if len(sys.argv) == 3:
    target = Path(sys.argv[2])
    target.mkdir(exist_ok=False, parents=True)
    for index, name in enumerate(names, 1):
        cells = m[name]
        assert all(c[0].isalpha() and c[1:].isdigit() for c in cells)
        nr = max(int(c[1:]) for c in cells)
        nc = max(ord(c[0]) - ord("A") + 1 for c in cells)
        file = target / f"{index:02d}_{name.replace(' ','_')}.csv"

        def as_value(v):
            if isinstance(v, float) and v.is_integer():
                return int(v)
            if isinstance(v, str) and v.lstrip().startswith(("=", "@", "+", "-")):
                return "'" + v
            return v

        with file.open("w", encoding="utf-8", newline="") as fp:
            csv.writer(fp).writerows(
                [as_value(cells.get(letter(col) + str(row), "")) for col in range(nc)]
                for row in range(1, nr + 1)
            )
    print(f"Exported {len(names)} verified worksheets as values to {target}.")
