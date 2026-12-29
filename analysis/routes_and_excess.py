"""Routes of return and the part of the regional excess that the former institution explains
-> results/routes_and_excess.csv

Expected shares: every destination in a cell (country, period, domain) is equally likely for everyone in the cell.
"""

from common import *

CELL = ["orig", "period", "dom"]


def expected(d, links, keys):
    """expected return to the former region and to a former institution"""
    region, institution = np.zeros(len(d)), np.zeros(len(d))
    for _, g in d.groupby(keys):
        i = g.index.values
        institution[i] = links.pairs(i).mean(1)
        region[i] = (g.p0.values[:, None] == g.p1.values[None, :]).mean(1)
    return region, institution


def main():
    returned = returns(movers())
    for name in ALL_SAMPLES:
        d = sample(returned, name)
        d["late"] = (d.k >= 6).astype(int)
        d["S"] = d.p0 == d.p1
        x = institutions(d)
        one, S = np.ones(len(d)), d.S.values

        def mean(id, quantity, rule, y, use=None, **more):
            """mean of y over the people in use, in percent or points"""
            u = np.ones(len(d), bool) if use is None else use
            stat = Stat(d.orig[u], 100 * np.asarray(y, float)[u], one[u])
            add(id, quantity, name, rule, stat, int(u.sum()), **more)

        for rule in RULES:
            links = Links(d, x, rule)
            O = links.O & S
            route = {"O": O, "A": S & ~O, "D": ~S}
            es, eo = expected(d, links, CELL)
            xs, xo = S - es, O - eo
            for r, y in route.items():
                mean(f"route.{r}.{name}", "share of returnees by route", rule, y, events=int(y.sum()), unit="percent")
            for r, y, e in (("S", S, es), ("O", O, eo), ("A", S & ~O, es - eo)):
                mean(f"obs.{r}.{name}", "observed", rule, y, events=int(y.sum()), unit="percent")
                mean(f"exp.{r}.{name}", "expected when destinations are exchanged", rule, e, unit="percent")
                mean(f"excess.{r}.{name}", "observed minus expected", rule, y - e)
            stat = Stat(d.orig, 100 * xo, xs)
            add("share.all." + name, "part of the regional excess due to the former institution", name, rule, stat, len(d), None, "percent")
            z, sign, _ = hub_cells(d, xo)
            stat = Stat(z.orig, 100 * z._y * z.wt, hub_cells(d, xs)[0]._y * z.wt)
            add("share.balanced." + name, "the same, hubs and other regions weighted equally", name, rule, stat, len(z), None, "percent")
            es, eo = expected(d, links, ["orig", "period", "field"])
            stat = Stat(d.orig, 100 * (O - eo), S - es)
            add("share.field." + name, "the same, exchange within field", name, rule, stat, len(d), None, "percent")
            if name != "main":
                continue
            # early and late returnees, exchanged separately
            es, eo = expected(d, links, CELL + ["late"])
            xs, xo = S - es, O - eo
            late = (d.late == 1).values
            for m, label in ((~late, "early"), (late, "late")):
                stat = Stat(d.orig[m], 100 * xo[m], xs[m])
                add(
                    f"share.{label}.main",
                    f"part of the regional excess due to the former institution, {label} return",
                    name,
                    rule,
                    stat,
                    int(m.sum()),
                    None,
                    "percent",
                )
                for r, y in route.items():
                    mean(
                        f"route.{r}.{label}.main",
                        f"share of {label} returnees by route",
                        rule,
                        y,
                        m,
                        events=int(y[m].sum()),
                        unit="percent",
                    )
                mean(f"excess.S.{label}.main", f"return to the former region, observed minus expected, {label}", rule, xs, m)
                mean(f"excess.O.{label}.main", f"return to a former institution, observed minus expected, {label}", rule, xo, m)
            stat = Stat(d.orig, 100 * xo * late, xs * late, 100 * xo * ~late, xs * ~late)
            add(
                "share.change.main",
                "change in the part due to the former institution, late minus early",
                name,
                rule,
                stat,
                len(d),
                full=True,
            )
    save("routes_and_excess.csv")


if __name__ == "__main__":
    main()
