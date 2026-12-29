"""Was the new institution known to the person before the move? -> results/earlier_links.csv

Known: listed on a paper of the person up to the last year at home before the move, as own affiliation or as that of
a co-author, or in the person's profile. All institutions of a group of organisations count together.
"""

from common import *

FIELD = ["orig", "period", "field"]
returned = returns(movers())
family = pd.read_parquet(people("institutions"), columns=["i", "family"]).set_index("i").family
known = pd.read_parquet(people("links_before"))
known = known[known.i.isin(family.index)]
known["family"] = known.i.map(family)

d = sample(returned, "main")
S = (d.p0 == d.p1).values
x = institutions(d)
known = known[known.a.isin(d.a)]
person = pd.Series(np.arange(len(d)), index=d.a)
column = {f: k for k, f in enumerate(np.unique(np.r_[known.family, x.family]))}


def matrix(t):
    u = pd.DataFrame({"p": person[t.a].values, "f": t.family.map(column).values}).drop_duplicates()
    return sp.csr_matrix((np.ones(len(u), np.int32), (u.p, u.f)), shape=(len(d), len(column)))


before, own, new = matrix(known), matrix(known[known.own]), matrix(x[x.new])
linked = np.asarray(before.multiply(new).sum(1)).ravel() > 0
linked_own = np.asarray(own.multiply(new).sum(1)).ravel() > 0


def two_or_more(use):
    """people in use whose cell holds at least two such people"""
    return use & (d[use].groupby(FIELD).a.transform("size").reindex(d.index).fillna(0).values > 1)


for rule in THREE:
    links = Links(d, x, rule)
    u = two_or_more(~links.O)
    e = expected_region(d, u, FIELD, links.pairs, seed=21)
    excess = 100 * (S - e)
    for label, m in (("all", u), ("connected", u & linked), ("not_connected", u & ~linked)):
        what = {
            "all": "everyone without the former institution",
            "connected": "new institution known before the move",
            "not_connected": "new institution not known before the move",
        }[label]
        stat = Stat(d.orig[m], excess[m], np.ones(m.sum()))
        note = "observed %.2f expected %.2f; own earlier affiliation %d" % (100 * S[m].mean(), 100 * e[m].mean(), linked_own[m].sum())
        add(
            f"pretie.{label}.main",
            what + ": regional return, observed minus expected",
            "main",
            rule,
            stat,
            int(m.sum()),
            int(S[m].sum()),
            note=note,
        )
    stat = Stat(d.orig[u], (excess * linked * 100)[u], excess[u])
    add(
        "pretie.part.main",
        "part of the excess that belongs to people whose new institution was known",
        "main",
        rule,
        stat,
        int(u.sum()),
        None,
        "percent",
    )
    # people with an unknown new institution: exchange without and with a bar on known institutions
    m = two_or_more(~links.O & ~linked)
    barred = lambda ids: links.pairs(ids) | ((before[ids] @ new[ids].T).toarray() > 0)
    for label, bar, what in (("before", links.pairs, "allowed"), ("after", barred, "barred")):
        e = expected_region(d, m, FIELD, bar, seed=23)
        stat = Stat(d.orig[m], 100 * (S[m] - e[m]), np.ones(m.sum()))
        note = "observed %.2f expected %.2f" % (100 * S[m].mean(), 100 * e[m].mean())
        add(
            f"pretie.same_people.{label}.main",
            f"new institution not known before the move, known institutions {what} in the exchange",
            "main",
            rule,
            stat,
            int(m.sum()),
            int(S[m].sum()),
            note=note,
            full=label == "after",
        )
save("earlier_links.csv")
