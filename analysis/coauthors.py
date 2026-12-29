"""Do returnees publish again with co-authors from the time before the move? -> results/coauthors.csv,
results/coauthors_shares.csv

Former local co-author: joint paper in the five years before the first year abroad, written with an address in the
home country, on which the co-author's address lies in the person's former region. Papers with up to 50 authors.
"""

from common import *

CELL = ["orig", "period", "dom"]
d = sample(returns(movers()), "main")
x = institutions(d)
S = (d.p0 == d.p1).values
d = d.merge(pd.read_parquet(people("person_index")), on="a", how="left")
assert d.index0.notna().all()
d["index0"] = d.index0.astype(int)
w = pd.read_parquet(people("papers"), columns=["index0", "wid", "y", "t", "team", "home"])
w = w[w.index0.isin(d.index0)]
j = pd.read_parquet(people("coauthors"), filters=[("index0", "in", d.index0.tolist())])
j = j.merge(w[["index0", "wid", "home"]], on=["index0", "wid"]).merge(d[["index0", "firstH", "p0"]], on="index0")
pair = lambda q: q.index0.to_numpy(np.int64) * 10**11 + q.j.to_numpy(np.int64)
earlier = j[j.y.between(j.firstH - 5, j.firstH - 1) & j.home]
j["local"] = np.isin(pair(j), np.unique(pair(earlier[earlier.reg == earlier.p0])))
j["any"] = np.isin(pair(j), np.unique(pair(earlier)))


def joint(first, last):
    """joint paper with a former local co-author in the years first to last after the return"""
    return d.index0.isin(j.index0[j.local & j.t.between(first, last)]).values


# both years that confirm the return have a paper from home without any earlier co-author
h = w[w.home & w.t.isin([-1, 0])].merge(j[j["any"]][["index0", "wid"]].drop_duplicates().assign(shared=1), on=["index0", "wid"], how="left")
h["free"] = h.shared.isna() & (h.team <= 50)
h = h.groupby(["index0", "t"]).free.max().unstack().fillna(False).astype(bool)
independent = d.index0.isin(h.index[h[-1] & h[0]]).values


def shares(use, y, route, needed="OAD"):
    """mean of y by route in cells with all needed routes; weight of a cell = size of its smallest route"""
    q = d[use].assign(route=route[use], y=np.asarray(y, float)[use])
    q = q[q.route.isin(list(needed))]
    t = q.groupby(CELL + ["route"]).y.agg(["size", "mean"]).unstack().dropna()
    return q, t, t["size"].min(axis=1).values, t.index.get_level_values(0)


def compare(id, quantity, rule, use, y, route, needed="OAD"):
    q, t, m, g = shares(use, y, route, needed)
    level = {r: 100 * (m * t[("mean", r)].values).sum() / m.sum() for r in needed}
    note = "; ".join("%s %.1f (%d of %d)" % (r, level[r], q.y[q.route == r].sum(), (q.route == r).sum()) for r in needed)
    for a, b in ("OA", "OD", "AD"):
        if a in needed and b in needed:
            stat = Stat(g, 100 * m * (t[("mean", a)] - t[("mean", b)]).values, m)
            add(
                f"co.{id}.{a}-{b}",
                f"{quantity}, route {a} minus {b}",
                "main",
                rule,
                stat,
                int(t["size"].sum().sum()),
                note=note,
                full=rule == "identifier",
            )


after, before = joint(1, 5), joint(-4, -2)
early_leavers = (d.B <= 2009).values
long_stay = ((d.k >= 5) & (d.B <= 2011)).values
table = []
for rule in THREE:
    O = Links(d, x, rule).O & S
    route = np.where(O, "O", np.where(S, "A", "D"))
    compare(
        "after5",
        "any joint paper with a former local co-author in years 1-5 after the return, people who left by 2009",
        rule,
        early_leavers,
        after,
        route,
    )
    compare(
        "after5_clean", "same, return confirmed without earlier co-authors in both years", rule, early_leavers & independent, after, route
    )
    what = "joint paper with a former local co-author %s, returned after 5 years or more, left by 2011"
    compare("m4_2", what % "2-4 years before the return", rule, long_stay, before, route, "OA")
    compare("m1_0", what % "in the two years of the return", rule, long_stay, joint(-1, 0), route, "OA")
    compare("p1_3", what % "1-3 years after the return", rule, long_stay, joint(1, 3), route, "OA")
    compare(
        "change",
        "change from 2-4 years before to 1-3 years after",
        rule,
        long_stay,
        joint(1, 3).astype(int) - before.astype(int),
        route,
        "OA",
    )
    if rule == "identifier":
        for version, use in (("all", early_leavers), ("clean", early_leavers & independent)):
            _, t, m, g = shares(use, after, route)
            for r in "OAD":
                stat = Stat(g, 100 * m * t[("mean", r)].values, m)
                table.append(dict(version=version, route=r, value=stat.theta, **dict(zip(("lo", "hi"), stat.ci()))))
save("coauthors.csv")
pd.DataFrame(table).to_csv(RESULTS / "coauthors_shares.csv", index=False)
