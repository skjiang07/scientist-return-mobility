"""Do papers that appear late under an old address explain the change with time? -> results/late_papers.csv

A paper written before the move can appear years later with the old address and look like an early return to a former
institution. After a real return the institution should be named again on papers of the two years after the year of
return L. People who left by 2012, identifier rule.

  seen again   a paper of L+1 or L+2 names an institution of return for the person: a former institution (route O) or
               an institution of year L (the other routes)
  strict       seen again, and no paper of these two years names an institution in the host country for the person

Correction: early returns to a former institution count only as far as they are seen again as often as expected. The
later returns to a former institution and the returns to new institutions are the yardstick.
Intervals: 9,999 draws of whole countries with replacement, percentiles. Shares are not adjusted for country and field.
"""

import duckdb
from common import *

from settings import PEOPLE, WORK, codes

d = sample(returns(movers()), "main")
d = d[d.B <= 2012].reset_index(drop=True)
d["host"] = d.a.map(pd.read_parquet(people("movers"), columns=["a", "host"]).set_index("a").host)
x = institutions(d)
d["O"] = Links(d, x, "identifier").O & (d.p0 == d.p1).values
d["late"] = d.k >= 6

# institutions named for the person on the papers of the two years after the year of return
later = duckdb.sql(
    f"""
    select distinct w.a, s.i
    from read_parquet('{people("paper_list")}') w join d using (a)
    join read_parquet('{PEOPLE}/paper_authors/*.pq') s on s.wid = w.wid and s.j = w.a
    where w.y - d.L in (1, 2) and s.i > 0
    """
).df()
x["O"] = x.a.map(d.set_index("a").O)
of_return = x[(x.O & x.old) | (~x.O & x.new)][["a", "i"]].drop_duplicates()
country = pd.read_parquet(WORK / "compact" / "institution_region.pq", columns=["i", "cid"]).set_index("i").cid
abroad = later.i.map(country) == later.a.map(d.set_index("a").host).map(codes()[0])
d["again"] = d.a.isin(later.merge(of_return, on=["a", "i"]).a)
d["strict"] = d.again & ~d.a.isin(later.a[abroad])


def resample(d, statistic, **count):
    """statistic of sums over people, with percentiles over draws of countries"""
    names, code = np.unique(d.orig, return_inverse=True)
    k = len(names)
    w = np.random.default_rng(20261224).multinomial(k, [1 / k] * k, size=9999).astype(float)
    total = {name: np.bincount(code, weights=np.asarray(v, float), minlength=k) for name, v in count.items()}
    with np.errstate(invalid="ignore", divide="ignore"):
        drawn = statistic(**{name: w @ v for name, v in total.items()})
    return statistic(**{name: v.sum() for name, v in total.items()}), *np.nanquantile(drawn, [0.025, 0.975])


def share(id, quantity, d, y):
    keep(id, quantity, d, resample(d, lambda y, n: 100 * y / n, y=y, n=np.ones(len(d))), "percent")


def fall(id, quantity, d):
    """share going back to a former institution, later minus early returnees"""

    def difference(o1, n1, o0, n0):
        return 100 * (o1 / n1 - o0 / n0)

    keep(id, quantity, d, resample(d, difference, o1=d.O & d.late, n1=d.late, o0=d.O & ~d.late, n0=~d.late), "points")


def corrected(d, seen):
    """difference after the correction, and the percentage of the difference that remains"""
    groups = dict(o1=d.O & d.late, o0=d.O & ~d.late, x1=~d.O & d.late, x0=~d.O & ~d.late)
    count = {**groups, **{"s" + name: g & seen for name, g in groups.items()}}

    def parts(o1, o0, x1, x0, so1, so0, sx1, sx0):
        ratio = (so0 / o0) / (so1 / o1) / ((sx0 / x0) / (sx1 / x1))
        early, late = o0 / (o0 + x0), o1 / (o1 + x1)
        return late - ratio * early, late - early

    def points(**s):
        return 100 * parts(**s)[0]

    def percent(**s):
        after, before = parts(**s)
        return 100 * after / before

    return resample(d, points, **count), resample(d, percent, **count)


def keep(id, quantity, d, found, unit):
    rows.append(dict(id=id, quantity=quantity, sample="left by 2012", rule="identifier", n=len(d), unit=unit))
    rows[-1].update(zip(("value", "lo", "hi"), found))
    print("%-26s %6.2f [%6.2f, %6.2f] n=%d" % (id, *found, len(d)))


for name, group, text in (("former", d.O, "went back to a former institution"), ("new", ~d.O, "went to another institution")):
    for time, when in (("early", ~d.late), ("late", d.late)):
        q = d[group & when]
        share(f"again.{name}.{time}", f"{text}, {time} returnees: named again on papers within two years", q, q.again)
fall("change.all", "return to a former institution, later minus early returnees", d)
fall("change.strict", "the same, only people named again and without an address in the host country", d[d.strict])
points, percent = corrected(d, d.strict)
keep("change.corrected", "return to a former institution, later minus early returnees, after the strict correction", d, points, "points")
keep("change.remains", "percentage of the difference that remains after the strict correction", d, percent, "percent")
q = d[d.L <= 2009]
keep(
    "change.corrected.to2009", "the same difference after the strict correction, returns up to 2009", q, corrected(q, q.strict)[0], "points"
)
save("late_papers.csv")
