"""Step 8. Institutions of the 25 countries: region, map point, group of organisations, authors per year.

Groups: institutions that the Research Organization Registry (ROR) links as parent and child, directly or through
others, and that lie in the same region (column family).
Size: author-years of the active authors of step 7, divided equally among the institutions on the author's papers of
the year. The movers with a known former region are left out.
Writes WORK/people/institutions.pq and WORK/people/institution_size.pq (row = position in institutions.pq).
"""

import csv
import io
import sys
import zipfile
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import ORIGINS, ROR, TEMP, WORK, people

g = pd.read_parquet(WORK / "compact" / "institution_region.pq")
g = g[g.cc.isin(ORIGINS) & (g.rprimary > 0)].sort_values("i").reset_index(drop=True)
root, listed = {}, set()


def find(x):
    while root.get(x, x) != x:
        root[x] = root.get(root[x], root[x])
        x = root[x]
    return x


with zipfile.ZipFile(ROR / "v2.14-2026-10-06-ror-data.zip") as z:
    with z.open(next(n for n in z.namelist() if n.endswith("csv"))) as f:
        for row in csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig")):
            listed.add(row["id"])
            for relation in row["relationships"].split("; "):
                kind, _, others = relation.partition(": ")
                if kind in ("parent", "child"):
                    for other in others.split(", "):
                        a, b = find(row["id"]), find(other)
                        if other.startswith("http") and a != b:
                            root[max(a, b)] = min(a, b)
group = [find(ror) if ror in listed else f"OA{i}" for ror, i in zip(g.ror, g.i)]
g["family"] = pd.MultiIndex.from_arrays([g.rprimary, group]).factorize(sort=True)[0].astype(np.int32)
g[["i", "cc", "name", "kind", "city", "ror", "rprimary", "family", "lon", "lat"]].to_parquet(people("institutions"), index=False)

db = duckdb.connect()
db.execute(f"set memory_limit='6GB'; set threads=4; set temp_directory='{TEMP}'")
db.register("position", pd.DataFrame(dict(i=g.i, row=np.arange(len(g)))))
db.execute(f"create temp table studied as select a from read_parquet('{people('movers')}') where p0 > 0")
db.execute(
    f"""copy (
    select row, y, sum(share) as authors from (
        select i, y, 1.0 / count(*) over (partition by a, y) as share
        from read_parquet('{WORK}/compact/active/*.pq') anti join studied using (a)) join position using (i)
    group by row, y order by row, y) to '{people('institution_size')}' (format parquet, compression zstd)"""
)
print(
    "institutions",
    len(g),
    "groups",
    g.family.nunique(),
    "author-years",
    db.sql(f"select sum(authors) from read_parquet('{people('institution_size')}')").fetchone()[0],
)
