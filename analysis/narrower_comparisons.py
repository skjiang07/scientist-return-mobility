"""Regional return without the former institution (C1) in narrower comparisons -> results/narrower_comparisons.csv

1. former regions with the same hub status and similar institutions, institutions known from earlier links barred,
   the new institution present in both years of the return;
2. every institution within 10, 25, 50 or 100 km of a former one counts as the same;
3. all three main comparisons for people who left by 2009, who can be followed for ten years or more.
"""

from common import *
from main_comparisons import change_with_time
from number_of_institutions import Table

FIELD = ["orig", "period", "field"]
returned = returns(movers())
d = sample(returned, "main")
d["late"], d["S"] = (d.k >= 6).astype(int), d.p0 == d.p1
x = institutions(d)


def c1(id, quantity, sample, rule, d, e, u, **more):
    """observed minus expected return to the former region for the people in use"""
    s = d.S.values[u]
    stat = Stat(d.orig[u], 100 * (s - e[u]), np.ones(u.sum()))
    add(
        id,
        quantity,
        sample,
        rule,
        stat,
        int(u.sum()),
        int(s.sum()),
        note="observed %.2f expected %.2f" % (100 * s.mean(), 100 * e[u].mean()),
        **more,
    )


# ---------- 1. similar regions, no earlier link ----------
number, size = Table().others(d, x)
d["number"], d["size"] = number["identifier"], size["identifier"]
for c in ("number", "size"):
    d[c + "_half"] = d.groupby(["orig", "period", "h0"])[c].transform(lambda v: (v > v.median()).astype(int))
    d[c + "_band"] = np.floor(np.log2(1 + d[c])).astype(int)  # within a factor of two
half, band = FIELD + ["h0", "number_half", "size_half"], FIELD + ["h0", "number_band", "size_band"]

# groups of organisations known before the move: own ones and those of co-authors
family = pd.read_parquet(people("institutions"), columns=["i", "family"]).set_index("i").family
known = pd.read_parquet(people("links_before"), columns=["a", "i"]).drop_duplicates()
known = known[known.a.isin(d.a) & known.i.isin(family.index)]
known["family"] = known.i.map(family)
person = pd.Series(np.arange(len(d)), index=d.a)
column = {f: k for k, f in enumerate(np.unique(np.r_[known.family, x.family]))}


def matrix(t):
    u = pd.DataFrame({"p": person[t.a].values, "f": t.family.map(column).values}).drop_duplicates()
    return sp.csr_matrix((np.ones(len(u), np.int32), (u.p, u.f)), shape=(len(d), len(column)))


before, new = matrix(known), matrix(x[x.new])
linked = np.asarray(before.multiply(new).sum(1)).ravel() > 0
y = pd.read_parquet(people("institution_years"), columns=["a", "y", "i"])
y = y[y.a.isin(d.a)].merge(d[["a", "L"]], on="a")
both = y[y.y == y.L].merge(y.assign(y=y.y + 1), on=["a", "y", "i"])
stays = d.a.isin(both.a).values

for rule in THREE:
    links = Links(d, x, rule)
    free = ~links.O
    barred = lambda ids: links.pairs(ids) | ((before[ids] @ new[ids].T).toarray() > 0)
    for id, use, keys, bar, what in (
        ("supply", free, half, links.pairs, "similar former regions"),
        ("noties", free & ~linked, FIELD, barred, "no earlier link"),
        ("noties_supply", free & ~linked, half, barred, "no earlier link, similar former regions"),
        ("noties_supply_both", free & ~linked & stays, half, barred, "the same, new institution in both years of the return"),
        ("octave", free & ~linked, band, barred, "no earlier link, former regions within a factor of two"),
        ("octave_all", free & ~linked, band, barred, "the same, also cells with one former region"),
        ("octave_all_both", free & ~linked & stays, band, barred, "the same, new institution in both years of the return"),
    ):
        # an exchange can change the region only if a cell has two former regions; octave_all keeps the other cells
        size_of = d[use].groupby(keys).p0.transform("size" if id.startswith("octave_all") else "nunique")
        use = use & (size_of.reindex(d.index).fillna(0).values > 1)
        e = expected_region(d, use, keys, bar, seed=51)
        c1(f"nestpre.{id}.restricted", what, "main", rule, d, e, ~np.isnan(e))
        plain = expected_region(d, ~np.isnan(e), FIELD, links.pairs, seed=52)
        c1(
            f"nestpre.{id}.plain",
            what + "; the same people with the exchange of the main comparison",
            "main",
            rule,
            d,
            plain,
            ~np.isnan(e) & ~np.isnan(plain),
        )

# ---------- 2. distance ----------
place = pd.read_parquet(people("institutions"), columns=["i", "lon", "lat"]).set_index("i")


def kilometres(a, b):
    a, b = np.radians(a), np.radians(b)
    s = np.sin((a[:, None, 1] - b[None, :, 1]) / 2) ** 2
    s = s + np.cos(a[:, None, 1]) * np.cos(b[None, :, 1]) * np.sin((a[:, None, 0] - b[None, :, 0]) / 2) ** 2
    return 12742 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))


for name in SAMPLES:
    s = sample(returned, name)
    s["S"] = s.p0 == s.p1
    xs = institutions(s)
    links = Links(s, xs, "site")
    xs = xs.merge(place, left_on="i", right_index=True, how="left").drop_duplicates(["a", "i", "old", "new"])
    old = {a: g.to_numpy(float) for a, g in xs[xs.old].drop_duplicates(["a", "i"]).groupby("a")[["lon", "lat"]]}
    now = {a: g.to_numpy(float) for a, g in xs[xs.new].drop_duplicates(["a", "i"]).groupby("a")[["lon", "lat"]]}
    a = s.a.values
    for km in (10, 25, 50, 100) if name == "main" else (50,):

        def near(ids):
            m = links.pairs(ids)
            i = np.repeat(np.arange(len(ids)), [len(old[a[k]]) for k in ids])
            j = np.repeat(np.arange(len(ids)), [len(now[a[k]]) for k in ids])
            h = kilometres(np.concatenate([old[a[k]] for k in ids]), np.concatenate([now[a[k]] for k in ids]))
            u, v = np.where(np.isfinite(h) & (h <= km))
            m[i[u], j[v]] = True
            return m

        own = np.array([near(np.array([k]))[0, 0] for k in range(len(s))])
        e = expected_region(s, ~own, FIELD, near, seed=5)
        c1(
            f"distance.{km}.{name}",
            f"regional return when nothing within {km} km counts, observed minus expected",
            name,
            "site",
            s,
            e,
            ~np.isnan(e),
            full=km == 50,
        )
        u = ~np.isnan(e)
        gap = pd.Series(s.S[u] - e[u]).groupby(s.orig[u].values).sum()
        rows[-1]["note"] += "; positive in %d of %d countries" % ((gap > 0).sum(), len(gap))

# ---------- 3. people who left by 2009 ----------
s = d[d.B <= 2009].reset_index(drop=True)
xs = x[x.a.isin(s.a)]
for rule in RULES:
    links = Links(s, xs, rule)
    sample_name = "main, left by 2009"
    u, observed, e = regional_return(s, links, FIELD, seed=9)
    c1("C1.by2009", "C1 for people who left by 2009", sample_name, rule, s, e, u)
    stat, _, z = hub_difference(s, s.S & ~links.O)
    add("C3.by2009", "C3 for people who left by 2009", sample_name, rule, stat, len(z), int(z._y.sum()))
    t, w = change_with_time(s, links, seed=77)
    change = {c: (t[(c, 1)] - t[(c, 0)]).values for c in ("institution", "region")}
    stat = Stat(t.index.get_level_values(0), w * (change["region"] - change["institution"]), w)
    add("C2.by2009", "C2 for people who left by 2009", sample_name, rule, stat, int(w.sum()), len(t))
save("narrower_comparisons.csv")
