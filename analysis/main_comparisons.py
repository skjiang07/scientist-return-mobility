"""The three main comparisons of the paper, in all samples and under all rules -> results/main_comparisons.csv

C1  Do people who did not go back to a former institution still return to its region more often than expected?
    Expected: destinations exchanged at random within country, period and field, never to a former institution.
C2  Change with time since the move (return after 6-10 against 2-5 years): change of the regional excess minus change
    of the institutional excess, within country, period and field; the smaller group is the weight of a cell.
C3  Return through another institution of the former region (route A): people who had left a research hub minus
    people from other regions, within country, period and domain.
"""

from common import *


def change_with_time(d, links, region_too=True, seed=7):
    """one row per country, period and field with early and late returnees: excess of both kinds, by group"""
    O, S = links.O & (d.p0 == d.p1).values, (d.p0 == d.p1).values
    cells = []
    for q, (key, g) in enumerate(d.groupby(["orig", "period", "field", "late"], sort=True)):
        ids = g.index.values
        institution = O[ids].mean() - links.pairs(ids).mean()  # expected: every destination of the cell equally likely
        rest = ids[~O[ids] & ~links.O[ids]]
        region = np.nan
        if len(rest) >= 2:
            p0, p1 = (d[c].values[rest].astype(np.int64) for c in ("p0", "p1"))
            region = S[rest].mean() - exchange(links.pairs(rest), p0, p1, SWEEPS, BURN, seed + q).mean()
        cells.append((*key, len(rest), 100 * institution, 100 * region))
    t = pd.DataFrame(cells, columns=["orig", "period", "field", "late", "n", "institution", "region"])
    t = t.pivot(index=["orig", "period", "field"], columns="late", values=["n", "institution", "region"])
    t = t[(t[("n", 0)] >= 2) & (t[("n", 1)] >= 2)]
    return t, np.minimum(t[("n", 0)], t[("n", 1)]).values


def main():
    returned = returns(movers())
    for name in ALL_SAMPLES:
        d = sample(returned, name)
        d["late"] = (d.k >= 6).astype(int)
        x = institutions(d)
        S = (d.p0 == d.p1).values
        for rule in RULES:
            links = Links(d, x, rule)
            O = links.O & S if rule == "identifier" else links.O
            A = S & ~O
            print(name, rule, "O", O.sum(), "A", A.sum(), "D", (~S).sum())

            # C1
            u, s, e = regional_return(d, links, ["orig", "period", "field"])
            n, one, g = u.sum(), np.ones(u.sum()), d.orig[u]
            stat = Stat(g, 100 * (s[u] - e[u]), one)
            add(
                "C1." + name,
                "regional return without the former institution, observed minus expected",
                name,
                rule,
                stat,
                n,
                int(s[u].sum()),
                full=True,
            )
            add(
                "C1.obs." + name,
                "observed regional return without the former institution",
                name,
                rule,
                Stat(g, 100 * s[u], one),
                n,
                int(s[u].sum()),
                "percent",
            )
            add("C1.exp." + name, "expected", name, rule, n=n, unit="percent", value=100 * e[u].mean())
            add("C1.ratio." + name, "observed divided by expected", name, rule, Stat(g, s[u], e[u]), n, None, "ratio", p0=1.0)

            # C3
            stat, level, z = hub_difference(d, A)
            v = z._y * z.wt
            add("C3." + name, "route A, hubs minus other regions", name, rule, stat, len(z), int(z._y.sum()), full=True)
            for j, label in ((0, "other"), (1, "hub")):
                h = z.h0 == j
                add(
                    f"C3.{label}.{name}",
                    f"route A, {label} regions",
                    name,
                    rule,
                    Stat(z.orig, 100 * v * h, z.wt * h),
                    int(h.sum()),
                    int(z._y[h].sum()),
                    "percent",
                )
            add(
                "C3.ratio." + name,
                "route A, hubs divided by other regions",
                name,
                rule,
                Stat(z.orig, v * (z.h0 == 1), v * (z.h0 == 0)),
                len(z),
                None,
                "ratio",
                p0=1.0,
            )

            # C2: the second sample can be followed for five years only
            if name == "main":
                t, w = change_with_time(d, links)
                g = t.index.get_level_values(0)
                change = {c: (t[(c, 1)] - t[(c, 0)]).values for c in ("institution", "region")}
                level = lambda c: "early %.2f late %.2f" % tuple((w * t[(c, j)].values).sum() / w.sum() for j in (0, 1))
                stat = Stat(g, w * (change["region"] - change["institution"]), w)
                add(
                    "C2.main",
                    "change in regional excess minus change in institutional excess",
                    name,
                    rule,
                    stat,
                    int(w.sum()),
                    len(t),
                    full=True,
                )
                stat = Stat(g, w * change["region"], w)
                add(
                    "C2.region",
                    "change in regional excess without the former institution, late minus early",
                    name,
                    rule,
                    stat,
                    int(w.sum()),
                    len(t),
                    full=True,
                    note=level("region"),
                )
                rows[-1].update(zip(("lo90", "hi90"), stat.ci(alpha=0.1)))
                stat = Stat(g, w * change["institution"], w)
                add(
                    "C2.institution",
                    "change in institutional excess, late minus early",
                    name,
                    rule,
                    stat,
                    int(w.sum()),
                    len(t),
                    full=True,
                    note=level("institution"),
                )
    save("main_comparisons.csv")


if __name__ == "__main__":
    main()
