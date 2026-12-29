"""Second count of the descriptive numbers and routes, written separately from the analysis scripts.

Uses plain dictionaries instead of table joins, distances on the sphere instead of map points, and no function of this
repository except the paths. Prints every difference from results/sample_by_country.csv, sample_by_field.csv and
regions_by_country.csv, and recounts the hub comparison (C3) and the shares of people who published from home.
"""

import csv
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import RESULTS, people


def rows(name, *columns):
    t = pq.read_table(people(name), columns=list(columns))
    return zip(*[t[c].to_pylist() for c in columns])


def known(x):
    return x is not None and x == x


keys = "a a0 orig host B prevA lastA p0 h0 J period dom field age".split()
mover = {r[0]: dict(zip(keys, r)) for r in rows("movers", *keys)}
home = defaultdict(dict)
for a, y, c, r in rows("confirmed_years", "a", "y", "c", "r"):
    m = mover.get(a)
    if m and c == m["a0"] and m["B"] < y <= m["B"] + 10:
        home[a][y] = r
back = {}
for a, years in home.items():
    L = min((y for y in years if y - 1 in years), default=None)
    if L and mover[a]["B"] <= 2014 and 2 <= L - mover[a]["B"] <= 10:
        back[a] = (L, years[L])
main = [a for a in back if (mover[a]["p0"] or 0) > 0 and (back[a][1] or 0) > 0]

former, new, abroad = defaultdict(set), defaultdict(set), defaultdict(set)
chosen = set(main)
for a, y, i in rows("institution_years", "a", "y", "i"):
    if a in chosen:
        m, L = mover[a], back[a][0]
        if y in (m["prevA"], m["lastA"]):
            former[a].add(i)
        if y == L:
            new[a].add(i)
        if m["B"] <= y <= L - 2:
            abroad[a].add(i)
place = {i: (family, lon, lat) for i, family, lon, lat in rows("institutions", "i", "family", "lon", "lat")}


def group(i):
    return place[i][0] if i in place and known(place[i][0]) else ("own", i)


def metres(i, j):
    p, q = place.get(i), place.get(j)
    if not p or not q or not all(map(known, p[1:] + q[1:])):
        return math.inf
    a, b, c, d = map(math.radians, (p[2], p[1], q[2], q[1]))
    h = math.sin((c - a) / 2) ** 2 + math.cos(a) * math.cos(c) * math.sin((d - b) / 2) ** 2
    return 2 * 6371000 * math.asin(math.sqrt(h))


country, field, route = defaultdict(Counter), defaultdict(Counter), {}
for m in mover.values():
    if m["B"] <= 2014:
        country[m["orig"]]["movers"] += 1
        country[m["orig"]]["movers_known_region"] += (m["p0"] or 0) > 0
for a in back:
    country[mover[a]["orig"]]["returned"] += 1
for a in main:
    m, (L, region) = mover[a], back[a]
    same = m["p0"] == region
    O = same and bool(former[a] & new[a])
    in_group = same and (O or bool({group(i) for i in former[a]} & {group(i) for i in new[a]}))
    in_site = same and (in_group or any(metres(i, j) <= 1 for i in former[a] for j in new[a]))
    route[a] = "O" if O else "A" if same else "D"
    c = country[m["orig"]]
    for k, v in (("both", 1), ("O_group", in_group), ("O_site", in_site), ("late", L - m["B"] >= 6), ("hub", m["h0"])):
        c[k] += int(v)
    c[route[a]] += 1
    field[m["field"]][route[a]] += 1
    field[m["field"]]["n"] += 1

wrong = 0
for name, key, counted in (("sample_by_country.csv", "orig", country), ("sample_by_field.csv", "field", field)):
    for r in csv.DictReader(open(RESULTS / name)):
        k = r.pop(key)
        for column, value in r.items():
            found = counted[k if key == "orig" else int(float(k))][column]
            if int(float(value)) != found:
                wrong += 1
                print("different:", name, k, column, value, found)
hubs, regions = defaultdict(set), defaultdict(set)
for m in mover.values():
    if (m["p0"] or 0) > 0:
        regions[m["orig"], m["period"]].add(m["J"])
        if m["h0"] == 1:
            hubs[m["orig"], m["period"]].add(m["p0"])
for r in csv.DictReader(open(RESULTS / "regions_by_country.csv")):
    k = r["orig"], int(r["period"])
    if regions[k] != {int(float(r["J"]))} or len(hubs[k]) != int(float(r["hub_regions"])):
        wrong += 1
        print("different: regions", k, r)
print("differences from the result tables:", wrong)

# C3 for the identifier rule: every cell counts with the size of its smaller group
cell = defaultdict(lambda: {0: [], 1: []})
for a in main:
    m = mover[a]
    cell[m["orig"], m["period"], m["dom"]][m["h0"]].append(route[a] == "A")
total = weight = 0
for c in cell.values():
    if c[0] and c[1]:
        w = min(len(c[0]), len(c[1]))
        weight += w
        total += w * (sum(c[1]) / len(c[1]) - sum(c[0]) / len(c[0]))
listed = {(r["id"], r["rule"]): float(r["value"]) for r in csv.DictReader(open(RESULTS / "main_comparisons.csv"))}
print("C3, identifier rule: %.4f points, in the table %.4f" % (100 * total / weight, listed["C3.main", "identifier"]))

went_back = [a for a in main if route[a] == "O"]
others = [a for a in main if route[a] != "O"]
share = lambda use, test: 100 * sum(bool(test(a)) for a in use) / len(use)
print("published from home while abroad (percent; compare with published_from_home.csv)")
print("  went back, from the former institution      %.4f" % share(went_back, lambda a: former[a] & new[a] & abroad[a]))
print("  did not go back, from a former institution  %.4f" % share(others, lambda a: former[a] & abroad[a]))
print("  did not go back, from the new institution   %.4f" % share(others, lambda a: new[a] & abroad[a]))
hosts = Counter(mover[a]["host"] for a in main)
print("main sample", len(main), "host countries", len(hosts), "median years", statistics.median(back[a][0] - mover[a]["B"] for a in main))
