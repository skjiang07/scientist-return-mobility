"""Second count for analysis/clean_break.py, written separately from the analysis scripts.

It was written from a description of the definitions and uses no function of this repository except the paths. Counted
again: the return and the main sample, the routes (identifier rule), the institutions that the returnees list in each
year before the year L in which the return is confirmed and between the baseline year B and L-2 or L-3, the people who
list no institution of their country of origin in this interval, and the exact expected shares when destinations are
exchanged within country, period, domain and this status.

Compared with the result tables: every number of yearly_affiliations.csv, affiliations_before_return.csv,
affiliation_records.csv and clean_break_counts.csv; in clean_break.csv the people, the routes, the observed and expected
shares, the excesses, the share due to former institutions and its difference between a group and the others, for every
group under the identifier rule. Not repeated: intervals and P values, the comparison C1, the group and site rules.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import RESULTS, WORK, people

mv = pd.read_parquet(people("movers"), columns=["a", "a0", "orig", "B", "prevA", "lastA", "p0", "J", "period", "dom"])
cy = pd.read_parquet(people("confirmed_years"), columns=["a", "y", "c", "r"])
iy = pd.read_parquet(people("institution_years"), columns=["a", "y", "i"]).drop_duplicates()
ir = pd.read_parquet(WORK / "compact" / "institution_region.pq", columns=["i", "cid"])
assert not mv.a.duplicated().any() and not ir.i.duplicated().any()

# 1. return: the second of the first two years in a row with papers from the country of origin, at most ten years after B
c = cy.merge(mv[["a", "a0", "B"]], on="a")
c = c[(c.y > c.B) & (c.y <= c.B + 10) & (c.c == c.a0)][["a", "y", "r"]].drop_duplicates(["a", "y"])
year_before = c[["a", "y"]].assign(y=c.y + 1, follows=True)
c = c.merge(year_before, on=["a", "y"], how="left")
c = c[c.follows.notna()].sort_values(["a", "y"]).drop_duplicates("a").rename(columns={"y": "L", "r": "p1"})
d = mv.merge(c[["a", "L", "p1"]], on="a")
d["k"] = d.L - d.B

# 2. main sample: left by 2014, back after two to ten years, both regions known, country with at least five regions
m = d[(d.B <= 2014) & (d.k >= 2) & (d.k <= 10) & (d.p0 > 0) & (d.p1 > 0) & (d.J >= 5)].reset_index(drop=True)

# 3. routes: O = back at a former institution, A = same region through another institution, D = another region
m["S"] = m.p0 == m.p1
rec = iy.merge(m[["a", "prevA", "lastA", "L", "B", "a0"]], on="a")
F = rec[(rec.y == rec.prevA) | (rec.y == rec.lastA)][["a", "i"]].drop_duplicates()  # former institutions
N = rec[rec.y == rec.L][["a", "i"]].drop_duplicates()  # institutions of the year of return
m["O"] = m.S & m.a.isin(F.merge(N, on=["a", "i"]).a)
m["A"], m["D"] = m.S & ~m.O, ~m.S
m["route"] = np.where(m.O, "O", np.where(m.A, "A", "D"))
m["timing"] = np.where(m.k <= 5, "early", "later")

# 4. what each listed institution is; an institution without a country is not in the country of origin
rec = rec.merge(ir, on="i", how="left")
rec["unknown"] = rec.cid.isna() | (rec.cid == 0)
rec["home"] = ~rec.unknown & (rec.cid == rec.a0)
rec = rec.merge(F.assign(former=True), on=["a", "i"], how="left").merge(N.assign(new=True), on=["a", "i"], how="left")
rec["former"], rec["new"] = rec.former.eq(True), rec.new.eq(True)
KINDS = {"former_institution": "former", "return_institution": "new", "origin_country": "home"}


def members(route, timing):
    use = pd.Series(True, index=m.index)
    if route == "A or D":
        use &= m.route.isin(["A", "D"])
    elif route != "all":
        use &= m.route == route
    if timing != "all":
        use &= m.timing == timing
    return use


def listings(rows):
    """per person with a record in these rows: is one of the institutions a former one, one of year L, one at home"""
    return rows.groupby("a")[list(KINDS.values())].any()


def percent(count, n):
    return 100 * float(count) / n if n else float("nan")


# 5. each year before L, for the people whose baseline year lies before it
yearly = []
for j in range(1, 10):
    g = listings(rec[rec.L - rec.y == j])
    for timing in ("all", "early", "later"):
        for route in ("O", "A", "D", "all"):
            persons = m.a[members(route, timing) & (m.k > j)]
            n = len(persons)
            if n:
                x = g.reindex(persons.values)
                row = dict(years_before_L=j, timing=timing, route=route, n=n, any_record=percent(x.home.notna().sum(), n))
                row.update({name: percent(x[kind].eq(True).sum(), n) for name, kind in KINDS.items()})
                yearly.append(row)

# 6. the whole interval from B to L-2 and from B to L-3
WINDOWS = (("B to L-2", 2, "none2"), ("B to L-3", 3, "none3"))
interval, records = [], []
for label, lag, flag in WINDOWS:
    inside = rec[(rec.y >= rec.B) & (rec.y <= rec.L - lag)]
    records.append(dict(window=label, records=len(inside), unknown_country=int(inside.unknown.sum())))
    g = listings(inside)
    m[flag] = ~m.a.isin(g.index[g.home])  # lists no institution at home in the interval
    for route in ("O", "A", "D", "A or D", "all"):
        for timing in ("all", "early", "later"):
            persons = m.a[members(route, timing)]
            n, x = len(persons), g.reindex(persons.values)
            row = dict(window=label, route=route, timing=timing, n=n)
            row.update({name: percent(x[kind].eq(True).sum(), n) for name, kind in KINDS.items()})
            row["none_in_origin_country"] = percent(n - x.home.eq(True).sum(), n)
            interval.append(row)

counts = []
for (label, lag, flag), name in zip(WINDOWS, ("clean2", "clean3")):
    for v in (1, 0):
        g = m[m[flag] == bool(v)]
        row = dict(group=f"{name}={v}", n=len(g), O=g.O.sum(), A=g.A.sum(), D=g.D.sum())
        row.update(early=(g.timing == "early").sum(), later=(g.timing == "later").sum(), countries=g.orig.nunique(), median_k=g.k.median())
        counts.append(row)


# 7. expected shares when destinations are exchanged at random within cells (every assignment equally likely)
def expect(cells):
    cell = m.groupby(cells, sort=False).ngroup().rename("cell")
    x = m[["a", "p0", "p1"]].assign(cell=cell.values)
    size = x.groupby("cell").a.transform("size")
    arrivals = x.groupby(["cell", "p1"]).size().rename("arrivals").reset_index().rename(columns={"p1": "p0"})
    region = x.merge(arrivals, on=["cell", "p0"], how="left").arrivals.fillna(0).values / size.values
    f = F.merge(x[["a", "cell"]], on="a")
    n = N.merge(x[["a", "cell"]], on="a").rename(columns={"a": "b"})
    pairs = f.merge(n, on=["cell", "i"])[["a", "b"]].drop_duplicates()  # the destination of b is a former institution of a
    institution = x.a.map(pairs.groupby("a").size()).fillna(0).values / size.values
    return region, institution


estimates = []


def estimate(name, use, region, institution):
    """the numbers of one group; returns the share of the regional excess due to former institutions"""
    g, es, eo = m[use], region[use.values], institution[use.values]
    if not len(g):  # the analysis leaves out a group without people
        return None
    v = {"route.O": 100 * g.O.mean(), "route.A": 100 * g.A.mean(), "route.D": 100 * g.D.mean(), "obs.S": 100 * g.S.mean()}
    v.update({"exp.S": 100 * es.mean(), "exp.O": 100 * eo.mean()})
    v["excess.S"] = v["obs.S"] - v["exp.S"]
    v["excess.O"] = v["route.O"] - v["exp.O"]
    v["excess.A"] = v["excess.S"] - v["excess.O"]
    v["share"] = 100 * (g.O.sum() - eo.sum()) / (g.S.sum() - es.sum())
    estimates.extend(dict(sample=name, id=id, n=len(g), value=value) for id, value in v.items())
    return v["share"]


BASE = ["orig", "period", "dom"]
NONE2, NONE3 = "no affiliation in the origin country, B to L-2", "no affiliation in the origin country, B to L-3"
later = m.timing == "later"
estimate("all", pd.Series(True, index=m.index), *expect(BASE))
for name, use in (
    (NONE2, m.none2),
    (NONE3, m.none3),
    (NONE2 + ", and return after 6 to 10 years", m.none2 & later),
    (NONE2 + ", and return after 2 to 5 years", m.none2 & ~later),
):
    m["status"] = use.values
    region, institution = expect(BASE + ["status"])  # a group and the others are exchanged separately
    inside, others = estimate(name, use, region, institution), estimate("not " + name, ~use, region, institution)
    if inside is not None and others is not None:
        estimates.append(dict(sample=name, id="share.difference", n=len(m), value=inside - others))

# 8. comparison with the result tables
wrong = compared = 0


def compare(table, found, keys, columns, listed=None):
    """every row of the table and of the second count, and every number in the columns"""
    global wrong, compared
    listed = pd.read_csv(RESULTS / f"{table}.csv") if listed is None else listed
    found, listed = (t.set_index(keys)[columns] for t in (pd.DataFrame(found), listed))
    assert found.index.is_unique and listed.index.is_unique
    for key in found.index.union(listed.index):
        if key not in found.index or key not in listed.index:
            wrong += 1
            print("different:", table, key, "is only in the", "table" if key not in found.index else "second count")
            continue
        for column in columns:
            compared += 1
            a, b = float(found.at[key, column]), float(listed.at[key, column])
            if not (abs(a - b) < 1e-6 or (a != a and b != b)):
                wrong += 1
                print("different:", table, key, column, a, b)


compare("yearly_affiliations", yearly, ["years_before_L", "timing", "route"], ["n", "any_record", *KINDS])
compare("affiliations_before_return", interval, ["window", "route", "timing"], ["n", *KINDS, "none_in_origin_country"])
compare("affiliation_records", records, ["window"], ["records", "unknown_country"])
compare("clean_break_counts", counts, ["group"], ["n", "O", "A", "D", "early", "later", "countries", "median_k"])
t = pd.read_csv(RESULTS / "clean_break.csv")
ids = {e["id"] for e in estimates} | {"share.difference"}
compare("clean_break", estimates, ["sample", "id"], ["n", "value"], t[(t.rule == "identifier") & t.id.isin(ids)])

print("main sample", len(m), "routes O, A, D:", int(m.O.sum()), int(m.A.sum()), int(m.D.sum()))
for row, (label, lag, flag) in zip(records, WINDOWS):
    print(f"{label}: {row['records']} affiliation records, {row['unknown_country']} without a country;", end=" ")
    print(f"{int(m[flag].sum())} people list no institution at home")
print("numbers compared:", compared)
print("differences from the result tables:", wrong)
