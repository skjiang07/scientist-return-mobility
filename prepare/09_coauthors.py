"""Step 9. Papers and co-authors of the people who returned to a known region of their former country.

Return: the second of the first two years in a row with papers at home, two to ten years after the baseline year B
(two to five years for B after 2014). t is the year of a paper minus the year of return L.
Papers with more than 50 authors are left out of the second and third table. Writes
- WORK/people/papers.pq: index0, a, wid, y, t, team, home (own address in the former country),
- WORK/people/coauthors.pq: index0, wid, y, t, team, j = co-author, reg = region of the co-author on this paper
  (0 several or unknown),
- WORK/people/links_before.pq: a, i, own = institutions on the person's papers up to the last year at home before the
  move, own or of co-authors, and institutions of the person's own profile up to this year.
"""

import sys
from pathlib import Path

import duckdb

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import PEOPLE, TEMP, people

db = duckdb.connect()
db.execute(f"set memory_limit='6GB'; set threads=4; set temp_directory='{TEMP}'")
db.execute(
    f"""
    create temp table home as
        select v.a, v.y, v.r, m.B, m.a0, m.p0, m.J, m.lastA
        from read_parquet('{people("confirmed_years")}') v join read_parquet('{people("movers")}') m using (a)
        where v.c = m.a0 and v.y > m.B and v.y <= m.B + 10;
    create temp table back as
        select a, y as L, r as p1, B, a0, p0, J, lastA from home semi join (select a, y + 1 as y from home) using (a, y)
        qualify row_number() over (partition by a order by y) = 1;
    create temp table own as
        select i.index0, b.a, w.wid, w.y, (w.y - b.L)::smallint as t, max(w.team) as team, bool_or(w.c = b.a0) as home
        from back b join read_parquet('{people("person_index")}') i using (a) join read_parquet('{people("paper_list")}') w using (a)
        where b.p0 > 0 and b.p1 > 0 and b.J >= 5 and (b.B <= 2014 or b.L - b.B <= 5) and w.y <= b.L + 5
        group by all;
    create temp table shared as select * from read_parquet('{PEOPLE}/paper_authors/*.pq') semi join own using (wid);
    copy (select * from own order by index0, y, wid) to '{people("papers")}' (format parquet, compression zstd);
    copy (
        select o.index0, o.wid, o.y, o.t, o.team, s.j, if(min(s.r) = max(s.r), min(s.r), -1)::smallint as reg
        from own o join shared s using (wid) where o.team <= 50 and s.j <> o.a and s.j > 0 group by all order by all
    ) to '{people("coauthors")}' (format parquet, compression zstd);
    copy (
        select distinct a, i, own from (
            select o.a, s.i, s.j = o.a as own from own o join shared s using (wid) join back b using (a)
            where o.team <= 50 and o.t <= -2 and o.y <= b.lastA and s.i > 0
            union all
            select p.a, p.i, true from read_parquet('{people("institution_years")}') p join back b using (a) where p.y <= b.lastA)
        order by all
    ) to '{people("links_before")}' (format parquet, compression zstd);
    """
)
print("people and papers", db.sql("select count(distinct index0), count(*) from own").fetchone())
print("co-author rows", db.sql(f"select count(*) from read_parquet('{people('coauthors')}')").fetchone()[0])
