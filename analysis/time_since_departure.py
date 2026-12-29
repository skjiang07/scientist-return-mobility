"""Return by time since the move -> results/time_since_departure.csv and results/yearly_rates.csv"""

from common import *

d = movers()
returned = returns(d)
everyone = d[d.B <= 2014]
d = sample(returned, "main")
d["late"], d["S"] = (d.k >= 6).astype(int), d.p0 == d.p1
x = institutions(d)


def late_minus_early(id, quantity, sample, rule, d, keys, y):
    """difference within the cells given by keys; weight of a cell = size of its smaller group"""
    t = d.assign(_y=np.asarray(y, float)).groupby(keys + ["late"])._y.agg(["size", "mean"]).unstack().dropna()
    n0, n1 = t[("size", 0)], t[("size", 1)]
    w = np.minimum(n0, n1).values
    early, late = (100 * t[("mean", j)].values for j in (0, 1))
    stat = Stat(t.index.get_level_values(0), w * (late - early), w)
    note = "early %.1f late %.1f" % ((w * early).sum() / w.sum(), (w * late).sum() / w.sum())
    add(id, quantity, sample, rule, stat, int(n0.sum() + n1.sum()), len(t), note=note)


# people with a single year of papers at home before the return
v = pd.read_parquet(people("confirmed_years"), columns=["a", "y", "c"])
v = v[v.a.isin(d.a)].merge(d[["a", "a0", "B", "L"]], on="a")
single_year = d.a.isin(v.a[(v.c == v.a0) & (v.y > v.B) & (v.y < v.L - 1)])

for rule in RULES:
    links = Links(d, x, rule)
    O = links.O & d.S.values
    for label, keys in {
        "cell": ["orig", "period", "dom"],
        "entry year": ["orig", "B"],
        "entry year and domain": ["orig", "B", "dom"],
        "return year": ["orig", "L"],
        "return year and domain": ["orig", "L", "dom"],
    }.items():
        id = label.replace(" ", "_")
        late_minus_early(
            "time.O." + id, "return to a former institution, late minus early, within the same " + label, "main", rule, d, keys, O
        )
        late_minus_early(
            "time.q." + id, "regional return of the others, late minus early, within the same " + label, "main", rule, d[~O], keys, d.S[~O]
        )
    u = ~single_year.values
    late_minus_early(
        "time.O.no_isolated_year",
        "return to a former institution, late minus early, people without an earlier single home year",
        "main",
        rule,
        d[u],
        ["orig", "period", "dom"],
        O[u],
    )

    # people back in their region: excess return to a former institution, cells of the same former region
    cells = []
    for key, g in d[d.S].groupby(["orig", "period", "dom", "p0", "late"]):
        ids = g.index.values
        cells.append((*key, len(ids), 100 * (links.O[ids].mean() - links.pairs(ids).mean())))
    index = ["orig", "period", "dom", "p0"]
    t = pd.DataFrame(cells, columns=index + ["late", "n", "excess"]).pivot(index=index, columns="late", values=["n", "excess"])
    t = t[(t[("n", 0)] >= 2) & (t[("n", 1)] >= 2)]
    w = np.minimum(t[("n", 0)], t[("n", 1)]).values
    stat = Stat(t.index.get_level_values(0), w * (t[("excess", 1)] - t[("excess", 0)]).values, w)
    note = "early %.2f late %.2f" % tuple((w * t[("excess", j)]).sum() / w.sum() for j in (0, 1))
    add(
        "time.T1",
        "excess return to a former institution among people back in their region, late minus early",
        "main",
        rule,
        stat,
        int(w.sum()),
        len(t),
        full=True,
        note=note,
    )

# all confirmed returnees, also those without a known region: only the institution is needed
r = returned[(returned.B <= 2014) & returned.k.between(2, 10)].reset_index(drop=True)
r["late"] = (r.k >= 6).astype(int)
xr = institutions(r)
for rule in ("identifier", "group"):
    late_minus_early(
        "time.O.all_confirmed",
        "return to a former institution, late minus early, all confirmed returnees",
        "confirmed",
        rule,
        r,
        ["orig", "period", "dom"],
        Links(r, xr, rule).O,
    )
save("time_since_departure.csv")

# returns per 1,000 people still abroad, by route and year since the move
m = everyone.merge(returned[["a", "L", "p1", "k"]], on="a", how="left")
m["placed"] = (m.p0 > 0) & (m.p1 > 0) & (m.J >= 5) & m.L.notna()
table = []
for rule in THREE:
    links = Links(d, x, rule)
    route = pd.Series(np.where(links.O, "O", np.where(d.S, "A", "D")), index=d.a)
    m["route"] = m.a.map(route)
    abroad = len(m)
    for k in range(2, 11):
        q = m[m.k == k]
        c = q.route.value_counts()
        table.append(dict(rule=rule, year=k, at_risk=abroad, returned=len(q), placed=int(q.placed.sum())))
        table[-1].update({r: int(c.get(r, 0)) for r in "OAD"})
        table[-1].update({"rate_" + r: 1000 * c.get(r, 0) / abroad for r in "OAD"})
        abroad -= len(q)
pd.DataFrame(table).to_csv(RESULTS / "yearly_rates.csv", index=False)
