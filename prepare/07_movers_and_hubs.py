"""Step 7. Active authors by region, research hubs, and the table of movers.

Active authors: authors with one region in a year that a paper of the same year confirms, each counted once per year.
Hubs: in each country the fifth of the regions (rounded up) with the most active authors in the five years before
1998, 2005 and 2012, the first years of the three periods 1998-2004, 2005-2011 and 2012-2019.
Movers: authors of step 4 whose country is confirmed by papers in both last home years, in the first year abroad that
counts (B-1 or B-2) and in B. Kept are the countries with at least 500 movers whose former region is known and at
least five regions with 30 or more of them; these are the 25 countries of settings.ORIGINS.

Writes WORK/compact/active/ (author, year, region, institution), WORK/compact/active_authors.pq,
WORK/people/movers.pq, WORK/people/person_index.pq and results/sample_steps.csv (number of people after each step).
"""

import json
import shutil
import sys
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import ORIGINS, RESULTS, SNAPSHOT, TEMP, WORK, codes, people

COMPACT = WORK / "compact"
PARTS = 64


def active_authors():
    """author-years of all authors with one confirmed region, with the institutions on the confirming papers"""
    db = duckdb.connect()
    db.execute(f"set memory_limit='7GB'; set threads=4; set preserve_insertion_order=false; set temp_directory='{TEMP}'")
    db.execute(f"create temp table named as select i from read_parquet('{COMPACT}/institution_region.pq') where rprimary > 0")
    home = pd.DataFrame([(name[:2], k) for name, k in codes()[1].items() if name[:2] in ORIGINS], columns=["cc", "r"])
    db.register("home", home)
    db.execute("create temp table region as select cc, r::smallint as r from home")
    folder, out = TEMP / "by_author", COMPACT / "active"
    for f in (folder, out):
        shutil.rmtree(f, ignore_errors=True)
        f.mkdir(parents=True)
    split = "format parquet, compression zstd, partition_by (part)"
    db.execute(
        f"""
        copy (select a, y, r, a % {PARTS} as part from read_parquet('{COMPACT}/author_year/*.pq') semi join region using (r)
              where y between 1993 and 2018) to '{folder}/profile' ({split});
        copy (select a, y, r, i, a % {PARTS} as part from read_parquet('{COMPACT}/place/*.pq')) to '{folder}/place' ({split});
        copy (select distinct a, y::smallint as y, a % {PARTS} as part from read_parquet('{COMPACT}/affiliation/*.pq') anti join named using (i)
              where y between 1993 and 2018) to '{folder}/weak' ({split});
        """
    )
    for k in range(PARTS):
        source = lambda name: f"read_parquet('{folder}/{name}/part={k}/*.parquet', hive_partitioning=false)"
        db.execute(
            f"create or replace temp table valid as select p.a, p.y, p.r from {source('profile')} p anti join {source('weak')} w using (a, y)"
        )
        db.execute(
            f"""copy (select distinct a, y, r, i from {source('place')} semi join valid using (a, y, r))
            to '{out}/{k:02d}.pq' (format parquet, compression zstd)"""
        )
    t = db.sql(
        f"""select cc, r as rid, y, count(distinct (a, y)) as authors from read_parquet('{out}/*.pq') join region using (r) group by all order by all"""
    ).df()
    shutil.rmtree(folder)
    t.to_parquet(COMPACT / "active_authors.pq", index=False)
    return t


def hubs(t):
    """by period (0, 1, 2) and region: hub or not; by country and period: number of regions with active authors"""
    hub, count = np.zeros((3, max(codes()[1].values()) + 1), np.int8), {}
    for j, start in enumerate((1998, 2005, 2012)):
        s = t[t.y.between(start - 5, start - 1)].groupby(["cc", "rid"], as_index=False).authors.sum()
        for cc, g in s.sort_values(["authors", "rid"], ascending=[False, True]).groupby("cc"):
            count[cc, j] = len(g)
            hub[j, g.rid[: max(1, int(np.ceil(0.2 * len(g))))]] = 1
    return hub, count


def movers(hub, count):
    m = pd.read_parquet(COMPACT / "first_moves.pq")
    v = pd.read_parquet(people("confirmed_years"))
    profile = pd.read_parquet(COMPACT / "author_years.pq", columns=["a", "y", "c"])

    def at(t, year, column):
        """value of an author-year table for every mover in the given year, 0 if there is no such year"""
        key = t.a.to_numpy() * 10000 + t.y.to_numpy()
        assert (np.diff(key) > 0).all()
        k = m.a.to_numpy() * 10000 + np.asarray(year, np.int64)
        i = np.searchsorted(key, k)
        i[i == len(key)] = 0
        return np.where(key[i] == k, t[column].to_numpy()[i], 0)

    abroad = np.where(at(profile, m.B - 1, "c") == m.h, m.B - 1, m.B - 2)
    confirmed = np.all([at(v, year, "c") > 0 for year in (m.prevA, m.lastA, abroad, m.B)], axis=0)
    r0, r1 = at(v, m.prevA, "r"), at(v, m.lastA, "r")
    name = {k: c for c, k in codes()[0].items()}
    f = pd.read_parquet(COMPACT / "fields.pq")
    domain = {int(i.split("/")[-1]): int(d["id"].split("/")[-1]) for i, d in zip(f.id, f.domain)}
    m["p0"] = np.where((r0 > 0) & (r0 == r1), r1, 0).astype(np.int16)  # former region: the same in both last home years
    m["orig"], m["host"] = m.a0.map(name), m.h.map(name)
    m["field"] = m.a.map(pd.read_parquet(COMPACT / "main_field.pq").set_index("a").f).fillna(0).astype(int)
    m["dom"] = m.field.map(domain).fillna(0).astype(int)
    m["period"] = np.where(m.B <= 2004, 0, np.where(m.B <= 2011, 1, 2))
    m["age"] = m.B - m.firstpub
    m["h0"] = hub[m.period, m.p0]
    files = json.loads((SNAPSHOT / "authors" / "manifest.json").read_text())["files"]
    steps = [("author profiles in the snapshot", sum(x["meta"]["record_count"] for x in files), None)]
    steps.append(("first move from one country to another, baseline year 1998-2019", len(m), m.orig.nunique()))
    m = m[confirmed]
    steps.append(("country confirmed by own papers in the four key years", len(m), m.orig.nunique()))
    known = m[m.p0 > 0]
    many = (known.groupby(["orig", "p0"]).size() >= 30).groupby("orig").sum()
    chosen = known.groupby("orig").size().ge(500) & many.ge(5)
    assert sorted(chosen.index[chosen]) == ORIGINS
    m = m[m.orig.isin(ORIGINS)].reset_index(drop=True)
    steps.append(("countries with 500 people or more and five regions or more with 30 people or more", len(m), len(ORIGINS)))
    RESULTS.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(steps, columns=["step", "people", "countries"]).astype({"countries": "Int64"}).to_csv(
        RESULTS / "sample_steps.csv", index=False
    )
    m["J"] = [count[o, p] for o, p in zip(m.orig, m.period)]
    return m[["a", "a0", "orig", "host", "B", "firstH", "prevA", "lastA", "p0", "h0", "J", "period", "dom", "field", "age"]]


if __name__ == "__main__":
    m = movers(*hubs(active_authors()))
    m.to_parquet(people("movers"), index=False)
    known = m[m.p0 > 0].sort_values("a").reset_index(drop=True)
    known.insert(0, "index0", np.arange(len(known)))
    known[["index0", "a", "firstH"]].to_parquet(people("person_index"), index=False)
    print("movers", len(m), "with a former region", len(known))
