"""Shared by all analysis scripts: samples, the three rules for "same organisation", random exchange, intervals.

Columns of a table of returnees
  a        author number                       B        baseline year (last year before the move is counted as done)
  orig     country of origin                   L        year of return
  p0, p1   former region, region of return     k        L - B, years until return
  h0       former region is a research hub     late     return after six to ten years (k >= 6)
  period   0: B <= 2004, 1: <= 2011, 2: later  J        number of regions of the country with active authors
  field, dom   main field and domain of the person's papers

Routes of return
  O  to a former institution      A  to another institution in the former region      D  to another region
"""

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from numba import njit
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import t as student

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import RESULTS, people  # noqa: F401

DRAWS = int(os.environ.get("RETURN_DRAWS", 99999))  # wild cluster bootstrap
SWEEPS = int(os.environ.get("RETURN_SWEEPS", 20000))  # random exchange
BURN = int(os.environ.get("RETURN_BURN", 1000))
SAMPLES = ("main", "second")
ALL_SAMPLES = SAMPLES + ("five_years",)
EARTH = 6371000.0  # radius in metres

# An organisation counts as the same if one of the listed keys is shared.
RULES = {
    "identifier": ["i"],  # same OpenAlex institution
    "group": ["family"],  # or same group of organisations (ROR parents and children within a region)
    "site": ["family", "point"],  # or same map point
    "small groups": ["family20"],  # as "group", but groups with more than 20 institutions are not merged
}
THREE = ("identifier", "group", "site")


# ---------- samples ----------
def movers():
    """everyone who left one of the 25 countries"""
    return pd.read_parquet(people("movers"), columns=["a", "a0", "orig", "B", "prevA", "lastA", "p0", "h0", "J", "period", "dom", "field"])


def returns(b):
    """return = second of the first two years in a row with papers at home, at most ten years after B"""
    v = pd.read_parquet(people("confirmed_years"), columns=["a", "y", "c", "r"])
    v = v[v.a.isin(b.a)].merge(b[["a", "a0", "B"]], on="a")
    home = v[(v.c == v.a0) & (v.y > v.B) & (v.y <= v.B + 10)][["a", "y", "r"]].drop_duplicates(["a", "y"])
    years = set(zip(home.a, home.y))
    home = home[[(a, y - 1) in years for a, y in zip(home.a, home.y)]]
    home = home.sort_values("y").drop_duplicates("a").rename(columns={"y": "L", "r": "p1"})
    d = b.merge(home, on="a")
    d["k"] = d.L - d.B
    return d


def sample(d, name):
    """main: left 1998-2014, back within ten years; second: left 2015-2019, back within five years;
    five_years: left 1998-2019, back within five years (overlaps with both)"""
    chosen = {"main": (d.B <= 2014) & d.k.between(2, 10), "second": (d.B >= 2015) & (d.k <= 5), "five_years": d.k <= 5}[name]
    return d[chosen & (d.p0 > 0) & (d.p1 > 0) & (d.J >= 5)].reset_index(drop=True)


def points(lon, lat):
    """position in metres; the straight line is used, which is the distance on the ground for short distances"""
    lon, lat = np.radians(np.asarray(lon, float)), np.radians(np.asarray(lat, float))
    return EARTH * np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]


def same_point(position, metres=1.0):
    """number the map points; positions within one metre of each other share a point"""
    distinct, inverse = np.unique(np.round(position, 3), axis=0, return_inverse=True)
    pairs = cKDTree(distinct).query_pairs(metres, output_type="ndarray")
    graph = sp.csr_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(distinct), len(distinct)))
    return connected_components(graph, directed=False)[1][inverse.ravel()]


def institutions(d):
    """former institutions (both last home years) and institutions of the year of return, with the keys of the rules"""
    e = pd.read_parquet(people("institutions"), columns=["i", "family", "lon", "lat"])
    x = pd.read_parquet(people("institution_years"), columns=["a", "y", "i"])
    x = x[x.a.isin(d.a)].merge(d[["a", "prevA", "lastA", "L"]], on="a").merge(e, on="i", how="left")
    x["family"] = x.family.fillna(-x.i).astype("int64")  # outside the study countries every institution is its own group
    x["old"] = (x.y == x.prevA) | (x.y == x.lastA)
    x["new"] = x.y == x.L
    x = x[x.old | x.new].copy()
    u = x.drop_duplicates("i")[["i", "lon", "lat"]].dropna()
    x["point"] = x.i.map(dict(zip(u.i, same_point(points(u.lon, u.lat))))).fillna(-1).astype("int64")
    size = x.drop_duplicates("i").groupby("family").size()
    x["family20"] = np.where(x.family.isin(size.index[size > 20]), -x.i, x.family)
    return x[["a", "y", "i", "family", "family20", "point", "old", "new"]]


class Links:
    """for one sample and rule: does the institution to which person j returned count as a former one of person i?"""

    def __init__(self, d, x, rule):
        x = x.merge(pd.DataFrame({"a": d.a, "id": np.arange(len(d))}), on="a")
        keys = []
        for c in RULES[rule]:
            q = x[x.point >= 0] if c == "point" else x
            keys.append(q[["id", "old", "new"]].assign(key=c + ":" + q[c].astype(str)))
        keys = pd.concat(keys)
        code, names = pd.factorize(keys.key)

        def matrix(use):
            t = pd.DataFrame({"id": keys.id[use], "c": code[use]}).drop_duplicates()
            return sp.csr_matrix((np.ones(len(t), np.int32), (t.id, t.c)), shape=(len(d), len(names)))

        self.old, self.new = matrix(keys.old.values), matrix(keys.new.values)
        self.O = np.asarray(self.old.multiply(self.new).sum(1)).ravel() > 0  # the person's own return

    def pairs(self, ids):
        """[i, j]: the destination of j is a former institution of i"""
        return (self.old[ids] @ self.new[ids].T).toarray() > 0


# ---------- random exchange ----------
@njit(cache=True)
def exchange(barred, p0, p1, sweeps, burn, seed):
    """Share of random assignments in which person i lands in the own former region.

    Destinations are exchanged among the people of a cell. Assignments that would send somebody to a former
    institution are not allowed (barred). A chain of random swaps and rotations of three moves through the allowed
    assignments.
    """
    np.random.seed(seed)
    n = len(p0)
    at = np.arange(n)
    count = np.zeros(n)
    for s in range(burn + sweeps):
        for _ in range(n):
            if n > 2 and np.random.random() < 0.25:
                i = np.random.randint(n)
                j = np.random.randint(n)
                k = np.random.randint(n)
                if i == j or j == k or i == k or barred[i, at[j]] or barred[j, at[k]] or barred[k, at[i]]:
                    continue
                t = at[i]
                at[i] = at[j]
                at[j] = at[k]
                at[k] = t
            else:
                i = np.random.randint(n)
                j = np.random.randint(n)
                if i == j or barred[i, at[j]] or barred[j, at[i]]:
                    continue
                t = at[i]
                at[i] = at[j]
                at[j] = t
        if s >= burn:
            for i in range(n):
                count[i] += p0[i] == p1[at[i]]
    return count / sweeps


def expected_region(d, use, keys, barred, sweeps=None, seed=1):
    """expected share returning to the former region under random exchange within cells; NaN in cells of one person"""
    e = np.full(len(d), np.nan)
    for q, (_, w) in enumerate(d[use].groupby(keys, sort=True)):
        ids = w.index.values
        if len(ids) < 2:
            continue
        m = barred(ids)
        assert not np.diag(m).any()
        e[ids] = exchange(m, w.p0.values.astype(np.int64), w.p1.values.astype(np.int64), sweeps or SWEEPS, BURN, seed * 100003 + q)
    return e


# ---------- wild cluster bootstrap, clusters = countries of origin ----------
_weights = {}
WEBB = np.array([-(1.5**0.5), -1, -(0.5**0.5), 0.5**0.5, 1, 1.5**0.5], np.float32)


def weights(clusters, kind="rademacher"):
    if (clusters, kind) not in _weights:
        r = np.random.default_rng(20261227 + clusters)
        values = np.array([-1, 1], np.float32) if kind == "rademacher" else WEBB
        _weights[clusters, kind] = r.choice(values, size=(DRAWS, clusters))
    return _weights[clusters, kind]


def by_country(g, *columns):
    q = pd.DataFrame({str(i): np.asarray(c, float) for i, c in enumerate(columns)}).groupby(np.asarray(g)).sum()
    return q.index.values, [q[str(i)].values for i in range(len(columns))]


class Stat:
    """Estimate N/D, or N1/D1 - N0/D0, from sums by country of origin, with test and interval.

    p(): wild cluster bootstrap test with the null hypothesis imposed. ci(): all values that this test does not reject.
    """

    def __init__(self, g, N, D, N0=None, D0=None):
        self.two = N0 is not None
        if self.two:
            self.g, (self.N, self.D, self.N0, self.D0) = by_country(g, N, D, N0, D0)
            k = (self.D != 0) | (self.D0 != 0)
            self.N0, self.D0 = self.N0[k], self.D0[k]
        else:
            self.g, (self.N, self.D) = by_country(g, N, D)
            k = (self.D != 0) | (self.N != 0)
        self.g, self.N, self.D = self.g[k], self.N[k], self.D[k]
        self.G = len(self.g)
        self.theta = self.value(np.ones(self.G, bool))

    def value(self, k):
        return self.N[k].sum() / self.D[k].sum() - (self.N0[k].sum() / self.D0[k].sum() if self.two else 0)

    def scores(self, null):
        """contribution of each country under the null hypothesis, and its share in the denominator"""
        if not self.two:
            total = self.D.sum()
            return [((self.N - null * self.D) / total, self.D / total)]
        r = (self.N.sum() + self.N0.sum() - null * self.D.sum()) / (self.D.sum() + self.D0.sum())
        return [
            ((self.N - (r + null) * self.D) / self.D.sum(), self.D / self.D.sum()),
            ((self.N0 - r * self.D0) / self.D0.sum(), self.D0 / self.D0.sum()),
        ]

    def se(self):
        e = (self.N - self.N.sum() / self.D.sum() * self.D) / self.D.sum()
        if self.two:
            e = e - (self.N0 - self.N0.sum() / self.D0.sum() * self.D0) / self.D0.sum()
        return np.sqrt((e**2).sum())

    def p(self, null=0.0, kind="rademacher"):
        w = weights(self.G, kind)
        u = self.scores(null)
        t = abs(self.theta - null) / self.se()

        def squares(c):
            return (w**2) @ (c**2).astype(np.float32) if kind != "rademacher" else (c**2).sum()

        def project(c):
            return w @ c.astype(np.float32)

        if not self.two:
            c, d = u[0]
            shift = project(c)
            variance = squares(c) - 2 * shift * project(c * d) + shift * shift * (d**2).sum()
        else:
            (c1, d1), (c0, d0) = u
            c = c1 - c0
            a1, a0 = project(c1), project(c0)
            shift = a1 - a0
            variance = squares(c) - 2 * a1 * project(c * d1) + 2 * a0 * project(c * d0)
            variance = variance + a1 * a1 * (d1**2).sum() - 2 * a1 * a0 * (d1 * d0).sum() + a0 * a0 * (d0**2).sum()
        drawn = np.abs(shift) / np.sqrt(np.maximum(variance, 1e-30))
        return (1 + (drawn >= t * (1 - 1e-6)).sum()) / (len(drawn) + 1)

    def ci(self, kind="rademacher", alpha=0.05):
        se = self.se()
        out = []
        for side in (-1, 1):
            a, b = 0.0, 1.0
            while self.p(self.theta + side * b * 2.0 * se, kind) > alpha:
                a = b
                b *= 1.6
                if b > 200:
                    return np.nan, np.nan
            for _ in range(22):
                m = (a + b) / 2
                (a, b) = (m, b) if self.p(self.theta + side * m * 2.0 * se, kind) > alpha else (a, m)
            out.append(self.theta + side * (a + b) * se)
        return tuple(out)

    def jackknife(self):
        """interval and p-value with one country left out at a time, lowest and highest of these estimates"""
        one_out = np.array([self.value(np.arange(self.G) != j) for j in range(self.G)])
        se = np.sqrt((self.G - 1) / self.G * ((one_out - one_out.mean()) ** 2).sum())
        c = student.ppf(0.975, self.G - 1) * se
        return self.theta - c, self.theta + c, 2 * student.sf(abs(self.theta / se), self.G - 1), one_out.min(), one_out.max()

    def effective(self):
        """effective number of countries"""
        m = np.abs(self.D)
        return m.sum() ** 2 / (m**2).sum()


# ---------- comparisons used by several scripts ----------
def hub_cells(d, y):
    """Hub minus other regions within the same country, period and domain.

    Each cell counts with the size of its smaller group. Returns the rows with their weight wt, the sign
    (+1 hub, -1 other) and the weight that enters the denominator.
    """
    keys = ["orig", "period", "dom"]
    w = d.groupby(keys + ["h0"]).size().unstack().dropna().min(axis=1).rename("w")
    x = d.assign(_y=np.asarray(y, float)).merge(w.reset_index(), on=keys)
    x["wt"] = x.w / x.groupby(keys + ["h0"]).a.transform("size")
    return x, np.where(x.h0 == 1, 1, -1), np.where(x.h0 == 1, x.wt, 0)


def hub_difference(d, y, per=100):
    """estimate of hub minus other regions, the levels in both groups, and the rows"""
    x, sign, mass = hub_cells(d, y)
    v = per * x._y * x.wt
    level = [v[x.h0 == j].sum() / x.wt[x.h0 == j].sum() for j in (0, 1)]
    return Stat(x.orig, v * sign, mass), level, x


def regional_return(d, links, keys, seed=1):
    """people who did not go back to a former institution: in use, observed and expected return to the former region"""
    e = expected_region(d, ~links.O, keys, links.pairs, seed=seed)
    return ~np.isnan(e), (d.p0 == d.p1).values, e


# ---------- result tables ----------
rows = []


def add(id, quantity, sample, rule, stat=None, n=None, events=None, unit="points", value=None, p0=0.0, note="", full=False):
    """one line of a result table; lo, hi and p come from the wild cluster bootstrap"""
    r = dict(id=id, quantity=quantity, sample=sample, rule=rule, n=n, events=events, value=stat.theta if stat else value)
    r.update(lo=np.nan, hi=np.nan, p=np.nan, unit=unit, systems=np.nan, note=note)
    if stat:
        r.update(zip(("lo", "hi"), stat.ci()), p=stat.p(p0), systems=stat.G)
        if full:
            r.update(zip(("webb_lo", "webb_hi"), stat.ci("webb")), p_webb=stat.p(p0, "webb"))
            r.update(zip(("jack_lo", "jack_hi", "jack_p", "loo_min", "loo_max"), stat.jackknife()))
            r.update(eff_systems=stat.effective(), positive_systems=np.nan if stat.two else int((stat.N > 0).sum()))
    rows.append(r)
    print(f"{id[:34]:34s} {rule or '':12s} {r['value']:9.3f} [{r['lo']:8.3f}, {r['hi']:8.3f}] p={r['p']:.5f} n={n}", flush=True)
    return r


def save(name):
    """write the lines collected since the last call"""
    RESULTS.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(RESULTS / name, index=False)
    print("saved", name, len(rows))
    rows.clear()
