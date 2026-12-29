"""Does the larger number of institutions in research hubs explain why more people return through route A?
-> results/number_of_institutions.csv

Active institution: at least ten author-years in the five years before the baseline year B and authors in at least
three of these years. An author-year is one author in one year, divided equally among the institutions of the author.
For every person the active institutions of the former region are counted, without the person's own former ones; under
the group and the site rule groups are counted.
"""

from common import *


class Table:
    """active institutions and their size, by baseline year"""

    def __init__(self):
        self.e = e = pd.read_parquet(people("institutions"), columns=["i", "rprimary", "family", "lon", "lat"])
        s = pd.read_parquet(people("institution_size"))
        first = 1993
        authors = np.zeros((len(e), 2018 - first + 1))
        authors[s.row, s.y - first] = s.authors
        window = {B: authors[:, B - 5 - first : B - first] for B in range(1998, 2020)}
        self.size = {B: w.sum(1) for B, w in window.items()}
        self.active = {B: (w.sum(1) >= 10 - 1e-8) & ((w > 0).sum(1) >= 3) for B, w in window.items()}
        self.row = dict(zip(e.i, range(len(e))))
        self.region, self.family = e.rprimary.to_numpy(int), e.family.to_numpy("int64")
        self.point = np.arange(-len(e) - 10, -10)  # institutions without coordinates have a point of their own
        located = e.lon.notna() & e.lat.notna()
        self.point[located] = same_point(points(e.lon[located], e.lat[located]))

    def others(self, d, x):
        """number and total size of the other active institutions in the former region, by rule"""
        former = x[x.old].groupby("a").i.agg(lambda q: [self.row[i] for i in q if i in self.row]).to_dict()
        families = x[x.old].groupby("a").family.agg(set).to_dict()
        number, size, found = {r: np.zeros(len(d)) for r in THREE}, {r: np.zeros(len(d)) for r in THREE}, {}
        for q, (a, B, region) in enumerate(zip(d.a, d.B, d.p0)):
            if (region, B) not in found:
                found[region, B] = np.flatnonzero((self.region == region) & self.active[B])
            j = found[region, B]
            family = self.family[j]
            keep = {"identifier": ~np.isin(j, former[a])}
            keep["group"] = ~np.isin(family, list(families[a]))
            keep["site"] = keep["group"] & ~np.isin(self.point[j], self.point[former[a]])
            for r in THREE:
                number[r][q] = keep[r].sum() if r == "identifier" else len(np.unique(family[keep[r]]))
                size[r][q] = self.size[B][j][keep[r]].sum()
        return number, size


class Regression:
    """Weighted regression of y on x with an intercept per cell and further controls, clusters = countries.

    The same wild cluster bootstrap as in Stat: null hypothesis imposed, controls estimated again in every draw.
    """

    def __init__(self, y, x, controls, w, cells, country):
        self.g = pd.factorize(country, sort=True)[0]
        self.G = self.g.max() + 1
        self.w = w = np.asarray(w, float)

        def within(v):
            t = pd.DataFrame({"wv": w * np.asarray(v, float), "w": w}).groupby(np.asarray(cells)).transform("sum")
            return np.asarray(v, float) - (t.wv / t.w).values

        self.Z = Z = np.column_stack([within(c) for c in controls]) if controls else np.zeros((len(w), 0))
        self.ZZ = np.linalg.pinv((Z * w[:, None]).T @ Z) if controls else np.zeros((0, 0))
        project = lambda v: v - Z @ (self.ZZ @ ((Z * w[:, None]).T @ v)) if controls else v
        self.x, self.y = project(within(x)), project(within(y))
        self.Sxx = (w * self.x**2).sum()
        self.theta = (w * self.x * self.y).sum() / self.Sxx
        self.xZ = np.zeros((self.G, Z.shape[1]))
        np.add.at(self.xZ, self.g, (w * self.x)[:, None] * Z)
        self.sxx = np.bincount(self.g, w * self.x**2, self.G)

    def drawn(self, null, kind):
        r = self.y - null * self.x
        score = np.bincount(self.g, self.w * self.x * r, self.G)
        zr = np.zeros((self.G, self.Z.shape[1]))
        np.add.at(zr, self.g, (self.w * r)[:, None] * self.Z)
        W = weights(self.G, kind).astype(np.float64)
        b = W @ score / self.Sxx
        q = W * score[None, :] - b[:, None] * self.sxx[None, :]
        if self.Z.shape[1]:
            q -= (W @ zr @ self.ZZ) @ self.xZ.T
        return b * self.Sxx / np.sqrt((q**2).sum(1))

    def se(self):
        e = self.y - self.theta * self.x
        return np.sqrt((np.bincount(self.g, self.w * self.x * e, self.G) ** 2).sum()) / self.Sxx

    def p(self, null=0.0, kind="rademacher"):
        t = abs(self.theta - null) / self.se()
        return (1 + (np.abs(self.drawn(null, kind)) >= t * (1 - 1e-6)).sum()) / (DRAWS + 1)

    ci = Stat.ci


def main():
    returned, table = returns(movers()), Table()
    for name in SAMPLES:
        d = sample(returned, name)
        S = (d.p0 == d.p1).values
        x = institutions(d)
        number, size = table.others(d, x)
        for j, label in ((1, "hub"), (0, "other")):
            n = number["identifier"][d.h0 == j]
            add(
                f"institutions.median.{label}.{name}",
                f"median number of other active institutions in the former region, people from {label} regions",
                name,
                "identifier",
                value=float(np.median(n)),
                n=len(n),
                unit="institutions",
            )
        for rule in THREE:
            links = Links(d, x, rule)
            O = links.O & S
            A = S & ~O
            d["number"], d["size"] = np.log1p(number[rule]), np.log1p(size[rule])
            z, _, _ = hub_cells(d, A)
            cells = z.orig.astype(str) + z.period.astype(str) + "_" + z.dom.astype(str)
            for label, controls in (("none", []), ("number", ["number"]), ("number_size", ["number", "size"])):
                r = Regression(100 * z._y, z.h0, [z[c] for c in controls], z.wt, cells, z.orig)
                lo, hi = r.ci()
                quantity = "hubs minus other regions in route A, held constant: " + (
                    " and ".join(controls) + " of the other active institutions" if controls else "nothing"
                )
                rows.append(
                    dict(
                        id=f"supply.C3.{label}.{name}",
                        quantity=quantity,
                        sample=name,
                        rule=rule,
                        n=len(z),
                        value=r.theta,
                        lo=lo,
                        hi=hi,
                        p=r.p(),
                        unit="points",
                        systems=r.G,
                    )
                )
                print(rows[-1]["id"], rule, "%.2f [%.2f, %.2f]" % (r.theta, lo, hi), flush=True)
            # difference that the exchange of destinations alone would produce
            e = expected_region(d, ~O, ["orig", "period", "dom"], links.pairs, seed=11)
            e = np.where(O, 0, np.where(np.isnan(e), S, e)).astype(float)
            for label, y, quantity in (("expected", e, "when destinations are exchanged"), ("beyond", A - e, "beyond that")):
                stat, _, z = hub_difference(d, y)
                add(f"supply.C3.{label}.{name}", "hubs minus other regions in route A " + quantity, name, rule, stat, len(z))
    save("number_of_institutions.csv")


if __name__ == "__main__":
    main()
