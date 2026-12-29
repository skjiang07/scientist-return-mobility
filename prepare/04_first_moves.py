"""Step 4. The first move abroad of every author with a clear record before and after it.

For every author the ten years up to a baseline year B are read. A move from country A to country H needs
- only A, then only H as single countries in these ten years, never both ways,
- H in B and in one of the two years before B; the first year in H is B-1 or B-2,
- two years in A, one directly after the other among the years in A and at most two years apart (for one mover in
  twenty these are not the last two), and the last year in A at most three years before the first year in H,
- no other country and no year with several countries before the ten years, and A as first country of the record.
The earliest baseline year is kept. Moves with B from 1998 to 2019 enter the study.

Writes WORK/compact/first_moves.pq, author_years.pq (all years of these authors, 1989-2024) and
WORK/people/institution_years.pq (author, year, institution).
"""

import sys
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import PEOPLE, TEMP, WORK

COLUMNS = "row B a0 h firstH prevA lastA firstpub".split()


@njit(cache=True)
def first_moves(a, y, c, w):
    out = np.empty((len(a) // 3 + 1, 8), np.int64)
    year = np.zeros((2030, 2), np.int32)  # country and works by calendar year
    n = 0
    lo = 0
    while lo < len(a):
        hi = lo + 1
        while hi < len(a) and a[hi] == a[lo]:
            if y[hi] <= y[hi - 1]:
                raise ValueError("years not in order")
            hi += 1
        first = 0
        several = False
        for z in range(lo, hi):
            if c[z] > 0:
                if first == 0:
                    first = c[z]
                elif c[z] != first:
                    several = True
        if not several:
            lo = hi
            continue
        for z in range(lo, hi):
            year[y[z], 0] = c[z]
            year[y[z], 1] = w[z]
        for z in range(lo + 2, hi):
            t = y[z] + 1  # the ten years are t-10 ... t-1 = B
            h = c[z]
            if t < 1950 or t > 2023 or h <= 0:
                continue
            if year[t - 2, 0] != h and year[t - 3, 0] != h:
                continue
            a0 = 0
            for j in range(t - 10, t):
                if year[j, 0] > 0:
                    a0 = year[j, 0]
                    break
            if a0 <= 0 or a0 == h:
                continue
            fh = last = prev = 0
            direct = True
            two = False
            for j in range(t - 10, t):
                u = year[j, 0]
                if u == a0:
                    if fh > 0:
                        direct = False
                    prev = last
                    last = j
                    if last - prev <= 2:
                        two = True
                elif u == h:
                    if fh == 0:
                        fh = j
                elif u > 0:
                    direct = False
            if not direct or not two or fh - last > 3 or t - fh > 3 or first != a0:
                continue
            clear = True
            firstpub = 0
            for v in range(lo, z + 1):
                if w[v] > 0 and firstpub == 0:
                    firstpub = y[v]
                if y[v] >= t - 10:
                    break
                if c[v] < 0 or (c[v] > 0 and c[v] != a0):
                    clear = False
            if not clear:
                continue
            if firstpub == 0:
                for j in range(t - 10, t):
                    if year[j, 1] > 0:
                        firstpub = j
                        break
            out[n] = np.array([lo, t - 1, a0, h, fh, prev, last, firstpub])
            n += 1
            break  # earliest baseline year only
        for z in range(lo, hi):
            year[y[z], 0] = 0
            year[y[z], 1] = 0
        lo = hi
    return out[:n]


PEOPLE.mkdir(parents=True, exist_ok=True)
found = []
for f in sorted((WORK / "compact" / "author_year").glob("*.pq")):
    t = pq.read_table(f, columns=["a", "y", "c", "w"])
    a, y, c, w = (t[k].to_numpy() for k in ("a", "y", "c", "w"))
    m = pd.DataFrame(first_moves(a, y, c, w), columns=COLUMNS)
    m.insert(0, "a", a[m.pop("row").to_numpy()])
    found.append(m[m.B.between(1998, 2019)])
moves = pd.concat(found).sort_values("a").reset_index(drop=True)
assert moves.a.is_unique
moves.to_parquet(WORK / "compact" / "first_moves.pq", index=False)
db = duckdb.connect()
db.execute(f"set memory_limit='5GB'; set threads=4; set temp_directory='{TEMP}'")
db.register("m", moves[["a"]])
for source, target in (("author_year", WORK / "compact" / "author_years.pq"), ("affiliation", PEOPLE / "institution_years.pq")):
    columns = "a, y, w, c, r" if source == "author_year" else "a, y, i"
    db.execute(
        f"""copy (select {columns} from read_parquet('{WORK}/compact/{source}/*.pq') semi join m using (a)
        where y between 1989 and 2024 order by a, y) to '{target}' (format parquet, compression zstd)"""
    )
print("first moves", len(moves))
