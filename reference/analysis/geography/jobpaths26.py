"""Adapted original MIT-licensed analysis/orcid.py. See LICENSE. Add only region and provenance flags."""
from collections import namedtuple
from itertools import groupby

from core26 import *

Entry = namedtuple("Entry", "j mode cc b u e v role client textregion")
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
    return dict(kind=kind, orig=before.cc, loc0=before.textregion, loc1=back.textregion, bothid=before.mode=="id" and back.mode=="id", anyclient=before.client or back.client, j0=before.j, j1=back.j, k=back.b - abroad.b, B=B, period=int(B >= 2005) + int(B >= 2012))
