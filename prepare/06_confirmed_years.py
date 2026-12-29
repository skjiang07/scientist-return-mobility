"""Step 6. Which country and region of an author-year does a paper confirm?

The yearly country c and region r of the author profile are kept only if at least one paper of that year puts the
author in the same country (c) or the same region (r). A region also needs a region named by GeoNames for every
institution of that year.
Writes WORK/people/confirmed_years.pq (a, y, c, r) and WORK/compact/main_field.pq (field of most papers, B-3 to B).
"""

import sys
from pathlib import Path

import duckdb

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import TEMP, WORK, people

db = duckdb.connect()
db.execute(f"set memory_limit='5GB'; set threads=4; set temp_directory='{TEMP}'")
db.execute(
    f"""
    create temp table inst as select i, rprimary from read_parquet('{WORK}/compact/institution_region.pq');
    create temp table year as select * from read_parquet('{WORK}/compact/author_years.pq');
    create view paper as select * from read_parquet('{people("paper_list")}');
    create temp table weak as
        select a, y, bool_or(coalesce(rprimary, 0) = 0) as weak
        from read_parquet('{people("institution_years")}') left join inst using (i) group by a, y;
    create temp table proof as
        select p.a, p.y, bool_or(y.c > 0 and y.c = p.c) as country, bool_or(y.r > 0 and y.r = p.r) as region
        from paper p join year y using (a, y) group by p.a, p.y;
    copy (
        select y.a, y.y,
            if(proof.country, y.c, 0)::smallint as c,
            if(proof.country and proof.region and not weak.weak, y.r, 0)::smallint as r
        from year y left join proof using (a, y) left join weak using (a, y) order by y.a, y.y
    ) to '{people("confirmed_years")}' (format parquet, compression zstd);
    copy (
        select a, f from (
            select m.a, p.f, count(distinct p.wid) as n, max(p.y) as last
            from read_parquet('{WORK}/compact/first_moves.pq') m join paper p on m.a = p.a and p.y between m.B - 3 and m.B
            where p.f > 0 group by m.a, p.f)
        qualify row_number() over (partition by a order by n desc, last desc, f) = 1
    ) to '{WORK}/compact/main_field.pq' (format parquet);
    """
)
print(
    "author-years, with country, with region",
    db.sql(f"select count(*), sum((c > 0)::int), sum((r > 0)::int) from read_parquet('{people('confirmed_years')}')").fetchone(),
)
