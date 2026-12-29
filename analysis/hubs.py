"""Research hubs and other regions: every route, per returnee and per person who left
-> results/hub_comparisons.csv; possible range when the region of return is unknown -> results/unknown_regions.csv"""

from common import *

everyone = movers()
returned = returns(everyone)
for name in SAMPLES:
    d = sample(returned, name)
    x = institutions(d)
    S = (d.p0 == d.p1).values
    left = everyone[(everyone.p0 > 0) & (everyone.J >= 5) & ((everyone.B <= 2014) if name == "main" else (everyone.B >= 2015))].reset_index(
        drop=True
    )
    for rule in RULES:
        links = Links(d, x, rule)
        O = links.O & S
        A = S & ~O

        def difference(id, quantity, table, y, events=False, **more):
            stat, level, z = hub_difference(table, y)
            add(
                f"{id}.{name}",
                quantity,
                name,
                rule,
                stat,
                len(z),
                int(z._y.sum()) if events else None,
                note="other %.2f hub %.2f" % tuple(level),
                **more,
            )

        difference("hub.O", "hubs minus other regions, return to a former institution", d, O, full=name == "main")
        difference("hub.S", "hubs minus other regions, return to the former region", d, S, full=name == "main")
        difference("hub.AminusO", "hubs minus other regions, route A minus route O", d, A.astype(int) - O.astype(int))
        z, sign, _ = hub_cells(d, A)
        stat = Stat(z.orig, 100 * z._y * z.wt * sign, hub_cells(d, S)[0]._y * z.wt * sign)
        add(
            "hub.share." + name,
            "part of the hub difference in regional return that lies in route A",
            name,
            rule,
            stat,
            len(z),
            None,
            "percent",
        )
        difference("hub.q", "regional return without the former institution, hubs minus other regions", d[~O].reset_index(drop=True), S[~O])
        for route, y in (("A", A), ("O", O), ("S", S)):
            difference(
                "hub.per100." + route,
                f"per 100 people who left, route {route}, hubs minus other regions",
                left,
                left.a.isin(d.a[y]).values,
                events=True,
            )
save("hub_comparisons.csv")

# Confirmed returnees whose region of return is unknown. miss: they may have gone anywhere; possible: only if their
# institutions of the year of return allow the former region.
region = pd.read_parquet(people("institutions"), columns=["i", "rprimary"]).set_index("i").rprimary.to_dict()
r = returned[(returned.B <= 2014) & returned.k.between(2, 10) & (returned.p0 > 0) & (returned.J >= 5)].reset_index(drop=True)
r["late"] = (r.k >= 6).astype(int)
xr = institutions(r)
new = xr[xr.new].groupby("a").i.agg(list).to_dict()
r["O"] = Links(r, xr, "identifier").O
r["known"] = r.p1 > 0
r["A"] = r.known & (r.p0 == r.p1) & ~r.O
r["miss"] = ~r.O & ~r.known
r["possible"] = [bool(m and any(region.get(i, 0) in (0, p) for i in new.get(a, []))) for m, a, p in zip(r.miss, r.a, r.p0)]
left = everyone[(everyone.p0 > 0) & (everyone.J >= 5) & (everyone.B <= 2014)].reset_index(drop=True)
left = left.merge(r[["a", "A", "miss", "possible"]], on="a", how="left").fillna(False)
others = r[~r.O]
table = []
for f in ("miss", "possible"):
    c = others.groupby("late").agg(n=("a", "size"), A=("A", "sum"), u=(f, "sum"))
    lowest, highest = 100 * c.A / c.n, 100 * (c.A + c.u) / c.n
    known = 100 * (others.A[(others.late == 1) & others.known].mean() - others.A[(others.late == 0) & others.known].mean())
    table.append(
        dict(
            quantity="change in regional return without the former institution (raw), late minus early",
            rule=f,
            n=len(others),
            unknown=int(others[f].sum()),
            lower=lowest[1] - highest[0],
            upper=highest[1] - lowest[0],
            known_only=known,
        )
    )
    for quantity, t in (
        ("route A, hubs minus other regions, among all confirmed returnees", r),
        ("route A per 100 people who left, hubs minus other regions", left),
    ):
        z, sign, mass = hub_cells(t, t.A.astype(float))
        observed = (100 * z._y * z.wt * sign).sum() / mass.sum()
        u = 100 * z[f].astype(float) * z.wt
        table.append(
            dict(
                quantity=quantity,
                rule=f,
                n=len(z),
                unknown=int(z[f].sum()),
                lower=observed - u[z.h0 == 0].sum() / mass.sum(),
                upper=observed + u[z.h0 == 1].sum() / mass.sum(),
                known_only=observed,
            )
        )
pd.DataFrame(table).to_csv(RESULTS / "unknown_regions.csv", index=False)
