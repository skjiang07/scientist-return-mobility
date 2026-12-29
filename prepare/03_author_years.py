"""Step 3. One row per author and year: number of works, country and region of the listed institutions.

Country c and region r are numbers from WORK/codes.json. -1 means several, 0 means unknown.
Writes WORK/compact/author_year/*.pq, sorted by author and year.
"""

import sys
from pathlib import Path

import duckdb
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import TEMP, WORK, codes

IN, OUT = WORK / "compact", WORK / "compact" / "author_year"
OUT.mkdir(parents=True, exist_ok=True)
TEMP.mkdir(parents=True, exist_ok=True)
db = duckdb.connect()
db.execute(f"set memory_limit='7GB'; set threads=4; set preserve_insertion_order=false; set temp_directory='{TEMP}'")
country, _ = codes()
db.register("lookup", pd.DataFrame({"cc": list(country), "oc": list(country.values())}))
db.execute(f"create temp table inst as select i, cid, rid from read_parquet('{IN}/institution_region.pq')")

# groups of input files that fit into memory
groups, size = [[]], 0
for f in sorted((IN / "affiliation").glob("*.pq")):
    n = pq.read_metadata(f).num_rows + pq.read_metadata(IN / "output" / f.name).num_rows
    if size + n > 8_000_000 and groups[-1]:
        groups.append([])
        size = 0
    groups[-1].append(f.name)
    size += n
for k, names in enumerate(groups):
    read = lambda folder: f"read_parquet({[str(IN / folder / x) for x in names]})"
    db.execute(
        f"""copy (
        with x as (
            select a, y, coalesce(nullif(cid, 0), oc, 0)::smallint as c, coalesce(rid, 0) as r
            from {read('affiliation')} left join lookup using (cc) left join inst using (i)
            where y between 1800 and 2026),
        place as (
            select a, y,
                (case when min(nullif(c, 0)) <> max(c) then -1 else max(c) end)::smallint as c,
                (case when min(r) = 0 then 0 when min(r) <> max(r) then -1 else max(r) end)::smallint as r
            from x group by a, y),
        output as (select a, y, w from {read('output')} where y between 1800 and 2026)
        select a, y::smallint as y, coalesce(w, 0)::integer as w, coalesce(c, 0)::smallint as c, coalesce(r, 0)::smallint as r
        from output full outer join place using (a, y) order by a, y
        ) to '{OUT}/{k:03d}.pq' (format parquet, compression zstd, row_group_size 200000)"""
    )
print("files", len(groups), "author-years", db.sql(f"select count(*) from read_parquet('{OUT}/*.pq')").fetchone()[0])
