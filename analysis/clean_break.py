"""Returnees who list no institution in their country of origin between the move and the return ("clean break")
-> results/yearly_affiliations.csv, affiliations_before_return.csv, affiliation_records.csv, clean_break_counts.csv,
   clean_break.csv

Question: is the return to a former institution a real return, or do these people simply keep an affiliation at home
while abroad? Two steps.

1. For every year before the return is confirmed: share of returnees who list (a) a former institution, (b) an
   institution of the year of return, (c) any institution in the country of origin. By route and by early or later return.
2. The main results again for returnees who list NO institution in the country of origin from the baseline year B to
   L-2 (two years before the return is confirmed; L-1 and L are the two confirming years), and for B to L-3.
   Destinations are exchanged within the group itself (country, period, domain, clean or not; for the comparison C1
   field instead of domain).

Added on 31 December 2026, after all other results were known (change 20 of the plan).
"""

from common import *
from routes_and_excess import expected

from settings import WORK

CELL = ["orig", "period", "dom"]
FIELD = ["orig", "period", "field"]
RESULTS.mkdir(parents=True, exist_ok=True)

returned = returns(movers())
d = sample(returned, "main")
d["late"] = (d.k >= 6).astype(int)
S = (d.p0 == d.p1).values
x = institutions(d)
links = {rule: Links(d, x, rule) for rule in THREE}
O = links["identifier"].O & S
d["route"] = np.where(O, "O", np.where(S, "A", "D"))
print("main sample", len(d), d.route.value_counts().to_dict(), flush=True)

# ---------- yearly affiliations of the returnees ----------
region = pd.read_parquet(WORK / "compact" / "institution_region.pq", columns=["i", "cid"])
y = pd.read_parquet(people("institution_years"), columns=["a", "y", "i"]).drop_duplicates()
y = y[y.a.isin(d.a)].merge(d[["a", "a0", "B", "prevA", "lastA", "L"]], on="a").merge(region, on="i", how="left")
y["unknown"] = y.cid.isna() | (y.cid == 0)  # no country in the database: counts as outside the country of origin
y["home"] = y.cid == y.a0
pair = lambda use: y[use][["a", "i"]].drop_duplicates()
former, new = pair((y.y == y.prevA) | (y.y == y.lastA)), pair(y.y == y.L)
y = y.merge(former.assign(former=True), on=["a", "i"], how="left").merge(new.assign(new=True), on=["a", "i"], how="left")
y["former"], y["new"] = y.former.notna(), y.new.notna()
stay = y[(y.y >= y.B) & (y.y <= y.L - 1)].copy()  # the years abroad and the first confirming year
stay["rel"] = stay.y - stay.L
records = []
for label, last in (("B to L-2", 2), ("B to L-3", 3)):
    use = (y.y >= y.B) & (y.y <= y.L - last)
    records.append(dict(window=label, records=int(use.sum()), unknown_country=int((y.unknown & use).sum())))
pd.DataFrame(records).to_csv(RESULTS / "affiliation_records.csv", index=False)
print("saved affiliation_records.csv", records, flush=True)

# the baseline year B is a year abroad by definition, so the yearly shares start with the year after B
flags = stay[stay.y > stay.B].groupby(["a", "rel"])[["former", "new", "home"]].any().reset_index()
flags = flags.merge(d[["a", "route", "late", "k"]], on="a")
t = []
for rel in range(-1, -10, -1):
    for late, label in ((None, "all"), (0, "early"), (1, "later")):
        for route in ("O", "A", "D", "all"):
            people_ = d[(d.k > -rel) & ((d.late == late) if late is not None else True) & ((d.route == route) if route != "all" else True)]
            f = flags[(flags.rel == rel) & flags.a.isin(people_.a)]
            n = len(people_)
            if n == 0:
                continue
            t.append(
                dict(
                    years_before_L=-rel,
                    timing=label,
                    route=route,
                    n=n,
                    any_record=100 * len(f) / n,
                    former_institution=100 * f.former.sum() / n,
                    return_institution=100 * f.new.sum() / n,
                    origin_country=100 * f.home.sum() / n,
                )
            )
pd.DataFrame(t).to_csv(RESULTS / "yearly_affiliations.csv", index=False)
print("saved yearly_affiliations.csv", len(t))


# ---------- any such affiliation from B to L-2 and from B to L-3 ----------
def window(last):
    w = stay[stay.rel <= -last].groupby("a")[["former", "new", "home"]].any()
    return w.reindex(d.a, fill_value=False).reset_index(drop=True)


w2, w3 = window(2), window(3)
t = []
for label, w in (("B to L-2", w2), ("B to L-3", w3)):
    for route in ("O", "A", "D", "A or D", "all"):
        m = d.route.isin(["A", "D"]) if route == "A or D" else (d.route == route) if route != "all" else np.ones(len(d), bool)
        m = np.asarray(m)
        for timing, mm in (("all", m), ("early", m & (d.late == 0).values), ("later", m & (d.late == 1).values)):
            n = int(mm.sum())
            t.append(
                dict(
                    window=label,
                    route=route,
                    timing=timing,
                    n=n,
                    former_institution=100 * w.former[mm].mean(),
                    return_institution=100 * w.new[mm].mean(),
                    origin_country=100 * w.home[mm].mean(),
                    none_in_origin_country=100 * (~w.home[mm]).mean(),
                )
            )
pd.DataFrame(t).to_csv(RESULTS / "affiliations_before_return.csv", index=False)
print("saved affiliations_before_return.csv")
print(pd.DataFrame(t)[lambda q: q.timing == "all"].round(2).to_string(), flush=True)

# ---------- the main results within the groups ----------
d["clean2"], d["clean3"] = (~w2.home).astype(int).values, (~w3.home).astype(int).values
counts = []
for flag in ("clean2", "clean3"):
    for v in (1, 0):
        g = d[d[flag] == v]
        counts.append(
            dict(
                group=f"{flag}={v}",
                n=len(g),
                O=int((g.route == "O").sum()),
                A=int((g.route == "A").sum()),
                D=int((g.route == "D").sum()),
                early=int((g.late == 0).sum()),
                later=int((g.late == 1).sum()),
                countries=g.orig.nunique(),
                median_k=float(g.k.median()),
            )
        )
pd.DataFrame(counts).to_csv(RESULTS / "clean_break_counts.csv", index=False)
print(pd.DataFrame(counts).to_string(), flush=True)

one = np.ones(len(d))


def mean(id, quantity, group, rule, yv, use, **more):
    stat = Stat(d.orig[use], 100 * np.asarray(yv, float)[use], one[use])
    add(id, quantity, group, rule, stat, int(use.sum()), **more)


def block(flag, label):
    """label: text for the group; flag: column of d with 1 (in the group) or 0; None = everyone"""
    keys = CELL if flag is None else CELL + [flag]
    fkeys = FIELD if flag is None else FIELD + [flag]
    sets = [("all", np.ones(len(d), bool))] if flag is None else [(label, (d[flag] == 1).values), ("not " + label, (d[flag] == 0).values)]
    sets = [(name, m) for name, m in sets if m.any()]  # a group without people is left out
    for rule in THREE:
        L_ = links[rule]
        Or = L_.O & S
        es, eo = expected(d, L_, keys)
        xs, xo = S - es, Or - eo
        u, s, e = regional_return(d, L_, fkeys)
        for name, m in sets:
            for r, yv in (("O", Or), ("A", S & ~Or), ("D", ~S)):
                mean(f"route.{r}", "share of returnees by route", name, rule, yv, m, events=int(yv[m].sum()), unit="percent")
            mean("obs.S", "returned to the former region, observed", name, rule, S, m, events=int(S[m].sum()), unit="percent")
            mean("exp.S", "returned to the former region, expected", name, rule, es, m, unit="percent")
            mean("excess.S", "regional excess", name, rule, xs, m)
            mean("exp.O", "returned to a former institution, expected", name, rule, eo, m, unit="percent")
            mean("excess.O", "institutional excess", name, rule, xo, m)
            mean("excess.A", "excess through other institutions of the region", name, rule, xs - xo, m)
            add(
                "share",
                "part of the regional excess due to the former institution",
                name,
                rule,
                Stat(d.orig[m], 100 * xo[m], xs[m]),
                int(m.sum()),
                None,
                "percent",
            )
            um = u & m
            if not um.any():
                continue
            g, o1 = d.orig[um], np.ones(um.sum())
            add(
                "C1",
                "joined another institution: regional return, observed minus expected",
                name,
                rule,
                Stat(g, 100 * (s[um] - e[um]), o1),
                int(um.sum()),
                int(s[um].sum()),
                full=True,
            )
            add(
                "C1.obs",
                "joined another institution: observed regional return",
                name,
                rule,
                Stat(g, 100 * s[um], o1),
                int(um.sum()),
                int(s[um].sum()),
                "percent",
            )
            add("C1.exp", "joined another institution: expected", name, rule, n=int(um.sum()), unit="percent", value=100 * e[um].mean())
            add(
                "C1.ratio",
                "joined another institution: observed divided by expected",
                name,
                rule,
                Stat(g, s[um], e[um]),
                int(um.sum()),
                None,
                "ratio",
                p0=1.0,
            )
        if len(sets) == 2:
            m = (d[flag] == 1).values
            add(
                "share.difference",
                "part due to the former institution, group minus the others",
                label,
                rule,
                Stat(d.orig, 100 * xo * m, xs * m, 100 * xo * ~m, xs * ~m),
                len(d),
                full=True,
            )


block(None, "all")
block("clean2", "no affiliation in the origin country, B to L-2")
block("clean3", "no affiliation in the origin country, B to L-3")
# the strictest group: away for six to ten years and no affiliation at home in between
d["clean2late"] = ((d.clean2 == 1) & (d.late == 1)).astype(int)
d["clean2early"] = ((d.clean2 == 1) & (d.late == 0)).astype(int)
block("clean2late", "no affiliation in the origin country, B to L-2, and return after 6 to 10 years")
block("clean2early", "no affiliation in the origin country, B to L-2, and return after 2 to 5 years")
save("clean_break.csv")
