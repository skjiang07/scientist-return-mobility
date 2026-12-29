"""Who is in the samples, and numbers by country. Needs results/main_comparisons.csv.

-> results/sample_by_country.csv, sample_by_field.csv, regions_by_country.csv, sample_numbers.csv,
people_in_comparisons.csv, corrected_p_values.csv, excess_by_country.csv, hub_difference_by_country.csv,
published_from_home.csv
"""

from common import *
from routes_and_excess import expected

estimates = pd.read_csv(RESULTS / "main_comparisons.csv")
b = movers().merge(pd.read_parquet(people("movers"), columns=["a", "host", "age"]), on="a")
returned = returns(b)
left = b[b.B <= 2014]
back = returned[(returned.B <= 2014) & returned.k.between(2, 10)].copy()
d = sample(returned, "main")
x = institutions(d)
S = (d.p0 == d.p1).values
links = {rule: Links(d, x, rule) for rule in RULES}
d["late"] = (d.k >= 6).astype(int)
d["O"], d["A"], d["D"] = links["identifier"].O & S, S & ~links["identifier"].O, ~S
d["O_group"], d["O_site"] = links["group"].O & S, links["site"].O & S


def table(name, t, **more):
    t.to_csv(RESULTS / name, **more)
    print("saved", name, len(t))


# ---------- tables by country, field and region ----------
of = lambda t: t.groupby("orig")
t = {"movers": of(left).size(), "movers_known_region": of(left[left.p0 > 0]).size(), "returned": of(back).size(), "both": of(d).size()}
t.update({c: of(d)[c].sum() for c in ("O", "A", "D", "O_group", "O_site", "late")}, hub=of(d).h0.sum())
table("sample_by_country.csv", pd.DataFrame(t))
table("sample_by_field.csv", d.groupby("field").agg(n=("a", "size"), O=("O", "sum"), A=("A", "sum"), D=("D", "sum")))
known = b[b.p0 > 0]
t = known.groupby(["orig", "period"]).agg(J=("J", "first"), regions_seen=("p0", "nunique"))
t["hub_regions"] = known[known.h0 == 1].groupby(["orig", "period"]).p0.nunique()
table("regions_by_country.csv", t.reset_index(), index=False)

# ---------- single numbers ----------
numbers = []


def put(id, quantity, value, n, unit="people"):
    numbers.append(dict(id=id, quantity=quantity, value=value, n=n, unit=unit))


put("movers.all", "people who left, 1998-2019", len(b), len(b))
put("movers.main", "people who left, 1998-2014", len(left), len(left))
put("movers.known_region", "with a known former region", int((left.p0 > 0).sum()), len(left))
put("returned", "came back within ten years", len(back), len(left))
put("hosts.movers", "host countries, everyone who left", b.host.nunique(), len(b), "countries")
put("hosts.main", "host countries, main sample", d.host.nunique(), len(d), "countries")
for host, share in d.host.value_counts(normalize=True).head(5).items():
    put("host." + host, "had been in " + host, 100 * share, len(d), "percent")
put("age.median", "years since the first paper in B, median", float(d.age.median()), len(d), "years")
put("age.le10", "first paper at most ten years before B", 100 * float((d.age <= 10).mean()), len(d), "percent")
put("k.median", "years until return, median", float(d.k.median()), len(d), "years")
put("hub.main", "left a research hub", int(d.h0.sum()), len(d))
put("sample.early", "returned after 2-5 years", int((d.k <= 5).sum()), len(d))
second = sample(returned, "second")
put("second", "second sample", len(second), len(second))
fast = (returned.B >= 2015) & (returned.k <= 5)
put("second.returned", "left 2015-2019, came back within five years", int(fast.sum()), int((b.B >= 2015).sum()))
apart = lambda t: int((t.lastA - t.prevA > 2).sum())
put("home_years_apart.main", "last two years at home more than two years apart", apart(d), len(d))
put("home_years_apart.movers", "the same, everyone who left", apart(b), len(b))
A = S & ~links["identifier"].O
put(
    "group.inside",
    "returns through route A that stay within one group of organisations",
    100 * (A & links["group"].O).sum() / A.sum(),
    int(A.sum()),
    "percent",
)
e = pd.read_parquet(people("institutions"), columns=["lon", "lat"]).dropna()
shared = pd.Series(same_point(points(e.lon, e.lat))).duplicated(keep=False)
put("institutions.shared_point", "institutions that share their map point with another one", 100 * shared.mean(), len(e), "percent")

# confirmed returnees without a known region: former and new institution are known all the same
back["known"] = (back.p0 > 0) & (back.p1 > 0) & (back.J >= 5)
back["O"] = Links(back.reset_index(drop=True), institutions(back), "identifier").O
put("region.known", "confirmed returnees with a known region before and after", 100 * back.known.mean(), len(back), "percent")
for label, use in (("known", back.known), ("unknown", ~back.known)):
    put(
        "region.old_institution." + label,
        f"returned to a former institution, region {label}",
        100 * back.O[use].mean(),
        int(use.sum()),
        "percent",
    )
for country, g in back.groupby("orig"):
    put("region.known." + country, "confirmed returnees with a known region, " + country, 100 * g.known.mean(), len(g), "percent")

# papers up to the last year at home (at most 50 authors) without any listed institution
import duckdb  # noqa: E402

from settings import PEOPLE  # noqa: E402

w = pd.read_parquet(people("papers"), columns=["a", "wid", "y", "team"])
w = w[w.a.isin(d.a) & (w.team <= 50)]
w = w[w.y <= w.a.map(d.set_index("a").lastA)].drop_duplicates(["a", "wid"])
listed = duckdb.sql(f"select distinct wid from read_parquet('{PEOPLE}/paper_authors/*.pq') semi join w using (wid) where i > 0").df().wid
put(
    "papers.no_institution",
    "papers up to the last year at home that list no institution for any author",
    100 * (~w.wid.isin(listed)).mean(),
    len(w),
    "percent",
)
table("sample_numbers.csv", pd.DataFrame(numbers), index=False)

# ---------- published from an institution at home while still abroad (B to L-2) ----------
y = pd.read_parquet(people("institution_years"), columns=["a", "y", "i"]).drop_duplicates()
r = back[(back.p0 > 0) & (back.p1 > 0)]
y = y[y.a.isin(r.a)].merge(r[["a", "B", "prevA", "lastA", "L"]], on="a")
pick = lambda use: y[use][["a", "i"]].drop_duplicates()
former, new, abroad = pick((y.y == y.prevA) | (y.y == y.lastA)), pick(y.y == y.L), pick(y.y.between(y.B, y.L - 2))
went_back = set(former.merge(new).a) & set(r.a[r.p0 == r.p1])
others = set(r.a) - went_back
t = [
    (
        "former.back",
        "went back to a former institution: had published from it while still abroad",
        set(former.merge(new).merge(abroad).a) & went_back,
        went_back,
    ),
    (
        "former.others",
        "did not go back: had published from a former institution while still abroad",
        set(former.merge(abroad).a) & others,
        others,
    ),
    (
        "new.others",
        "did not go back: had published from an institution of the year of return while still abroad",
        set(new.merge(abroad).a) & others,
        others,
    ),
]
table(
    "published_from_home.csv",
    pd.DataFrame([dict(id=i, quantity=q, value=100 * len(a) / len(n), n=len(n), unit="percent") for i, q, a, n in t]),
    index=False,
)

# ---------- people behind the weighted comparisons, correction for three tests ----------
t = []
for rule in RULES:
    g = d.assign(free=~links[rule].O).groupby(["orig", "period", "field", "late"]).agg(N=("a", "size"), n=("free", "sum")).unstack()
    g = g[(g[("n", 0)] >= 2) & (g[("n", 1)] >= 2)]
    t.append(
        dict(comparison="C2", rule=rule, strata=len(g), people_without_old=int(g["n"].sum().sum()), people_all=int(g["N"].sum().sum()))
    )
    t[-1].update(weight=int(np.minimum(g[("n", 0)], g[("n", 1)]).sum()), systems=g.index.get_level_values(0).nunique())
g = d[S].groupby(["orig", "period", "dom", "p0", "late"]).size().unstack(fill_value=0)
g = g[(g[0] >= 2) & (g[1] >= 2)]
t.append(
    dict(
        comparison="T1",
        rule="all",
        strata=len(g),
        people_all=int(g.sum().sum()),
        weight=int(g.min(axis=1).sum()),
        systems=g.index.get_level_values(0).nunique(),
    )
)
table("people_in_comparisons.csv", pd.DataFrame(t), index=False)
t = estimates[estimates.id.isin(["C1.main", "C2.main", "C3.main"]) & estimates.rule.isin(THREE)].assign(comparison=lambda q: q.id.str[:2])
t = t.pivot(index="comparison", columns="rule", values="p")[list(THREE)]
t["largest"] = t.max(axis=1)
order = t.largest.sort_values(kind="stable")  # Holm: smallest p-value times 3, next times 2, last times 1
t["holm"] = (order * [3, 2, 1]).clip(upper=1).cummax()
table("corrected_p_values.csv", t)

# ---------- by country ----------
excess, gap = [], []
for rule in THREE:
    O = links[rule].O & S
    es, eo = expected(d, links[rule], ["orig", "period", "dom"])
    for country, g in d.groupby("orig"):
        i = g.index.values
        excess.append(dict(rule=rule, orig=country, n=len(i), returned_region=int(S[i].sum())))
        excess[-1].update(excess_region=100 * (S[i] - es[i]).mean(), excess_old=100 * (O[i] - eo[i]).mean())
    z, _, _ = hub_cells(d, S & ~links[rule].O)
    for country, g in z.groupby("orig"):
        level = {h: 100 * (q._y * q.wt).sum() / q.wt.sum() for h, q in g.groupby("h0")}
        n = g.h0.value_counts()
        gap.append(dict(rule=rule, orig=country, n_hub=n[1], n_other=n[0], gap=level[1] - level[0], weight=g.wt[g.h0 == 1].sum()))
table("excess_by_country.csv", pd.DataFrame(excess), index=False)
table("hub_difference_by_country.csv", pd.DataFrame(gap), index=False)
