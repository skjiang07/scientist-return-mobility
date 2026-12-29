"""The same question in job histories that people entered in ORCID -> results/orcid_job_histories.csv

Path: job at an institution at home, next job abroad, next job at home again two to ten years after the start of the
job abroad (started 1997-2013). People of the main study are not included. Rows: see prepare/10_orcid_histories.py.
"""

from collections import namedtuple
from itertools import groupby

from common import *

Entry = namedtuple("Entry", "j mode cc b u e v role client")
JOBS = {"faculty", "other", "missing", "postdoctoral"}
DEGREES = {"doctoral", "masters", "bachelors", "other_degree", "no_degree"}
RANK = dict(faculty=0, postdoctoral=1, other=2, missing=3, doctoral=0, masters=1, bachelors=2, other_degree=3, no_degree=4)

start = lambda r: 12 * r.b + (r.u or 6)  # months; June if the month is missing
end = lambda r: 12 * (r.e or 2026) + (r.v or (6 if r.e else 10))


def usable(r):
    """country and possible dates given, at least one year long"""
    dated = 1900 <= r.b <= 2026 and (r.e == 0 or r.b <= r.e <= 2099) and not (r.b == r.e and r.v and r.u and r.v < r.u)
    return bool(dated and r.cc and r.b >= 1950 and (r.e or 2026) >= r.b + 1)


def follows(a, b):
    """b starts after the end of a, at most two years later"""
    after = a.e and (a.e < b.b or (a.e == b.b and (not a.v or not b.u or a.v <= b.u)))
    return bool(after and b.b - a.e <= 2 and (not (a.v and b.u) or start(b) - end(a) <= 24))


def overlap(r, first, last, months=6):
    return min(end(r), last) - max(start(r), first) + 1 >= months


def distinct(entries):
    """usable entries without repeats, in order of time; the better documented version is kept"""
    kept = {}
    quality = lambda x: (x.mode == "id", x.client, -RANK[x.role])
    for x in entries:
        if usable(x):
            key = (x.b, x.u, x.e, x.v, x.j, x.cc)
            if key not in kept or quality(x) > quality(kept[key]):
                kept[key] = x
    return sorted(kept.values(), key=lambda r: (start(r), end(r), r.cc, r.j))


def path(entries):
    """first path home - abroad - home without another job in between.

    A path may also start with a degree at home. Such paths are found here only to decide which path comes first.
    """
    work = distinct(x for x in entries if x.role in JOBS)
    if len(work) < 2:
        return None
    study = distinct(x for x in entries if x.role in DEGREES)
    paths = []
    for n, (abroad, back) in enumerate(zip(work, work[1:])):
        if (
            not (abroad.e and 1997 <= abroad.b <= 2013)
            or not follows(abroad, back)
            or back.j < 0
            or back.cc == abroad.cc
            or not 2 <= back.b - abroad.b <= 10
        ):
            continue
        if any(overlap(x, start(abroad), start(back) + 11) for k, x in enumerate(work) if k not in (n, n + 1)):
            continue
        before = work[n - 1] if n else None
        if n and before.cc == back.cc and before.j >= 0 and follows(before, abroad):
            if not any(overlap(x, end(before) - 11, end(before)) for k, x in enumerate(work) if k not in (n - 1, n, n + 1)):
                paths.append(("job", before, abroad, back))
        degrees = [x for x in study if x.cc == back.cc and x.j >= 0 and follows(x, abroad)]
        degrees = [x for x in degrees if not any(w.cc == x.cc and overlap(w, end(x) - 11, start(abroad) - 1) for w in work)]
        if degrees:
            degrees = [x for x in degrees if end(x) == max(map(end, degrees))]
            if len({x.j for x in degrees}) == 1:
                paths.append(("study", min(degrees, key=lambda x: (RANK[x.role], -start(x))), abroad, back))
    if not paths:
        return None
    kind, before, abroad, back = min(paths, key=lambda p: (start(p[2]), p[0] != "job", -end(p[1])))
    B = abroad.b + 1
    return dict(kind=kind, orig=before.cc, j0=before.j, j1=back.j, k=back.b - abroad.b, B=B, period=int(B >= 2005) + int(B >= 2012))


entries = pd.read_parquet(people("job_histories"))
found = (path([Entry(*r[1:]) for r in g]) for _, g in groupby(entries.itertuples(index=False, name=None), key=lambda r: r[0]))
t = pd.DataFrame([p for p in found if p])
e = pd.read_parquet(people("institutions"), columns=["i", "cc", "kind", "rprimary", "family", "lon", "lat"])
for j in "01":
    assert (e.cc.values[t["j" + j]] == t.orig.values).all()
    for c in ("i", "kind", "rprimary", "family", "lon", "lat"):
        t[c + j] = e[c].values[t["j" + j]]
t = t[(t.kind == "job") & (t.kind0 == "education") & (t.kind1 == "education")].reset_index(drop=True)
t["late"] = (t.k >= 6).astype(int)
S = (t.rprimary0 == t.rprimary1).values
same = {"identifier": (t.i0 == t.i1).values}
same["group"] = same["identifier"] | (t.family0 == t.family1).values
same["site"] = same["group"] | ((np.abs(t.lon0 - t.lon1) < 1e-5) & (np.abs(t.lat0 - t.lat1) < 1e-5)).values
print("people", len(t), "countries", t.orig.nunique(), "early", (t.late == 0).sum(), "late", (t.late == 1).sum())
for rule, O in same.items():
    O = O & S
    everyone = np.ones(len(t), bool)
    for id, y, use, what in (
        ("O", O, everyone, "return to the former employer"),
        ("A", S & ~O, everyone, "another employer in the former region"),
        ("S", S, everyone, "return to the former region"),
        ("q", S, ~O, "former region among those without the former employer"),
    ):
        q = t[use].assign(y=y[use].astype(float)).groupby(["orig", "period", "late"]).y.agg(["size", "mean"]).unstack().dropna()
        w = np.minimum(q[("size", 0)], q[("size", 1)]).values
        early, late = (100 * q[("mean", k)].values for k in (0, 1))
        stat = Stat(q.index.get_level_values(0), w * (late - early), w)
        note = "early %.1f late %.1f; people in all %d" % ((w * early).sum() / w.sum(), (w * late).sum() / w.sum(), use.sum())
        add(
            "orcid." + id,
            what + ", late minus early",
            "ORCID job histories",
            rule,
            stat,
            int(q["size"].sum().sum()),
            note=note,
            full=id == "O",
        )
save("orcid_job_histories.csv")
