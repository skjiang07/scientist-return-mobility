"""Step 5. Articles, reviews and conference papers of 1989-2024 with the place of every author.

The place of an author on a paper is the country c and the region r that all institutions listed for the author on
this paper share (c: -1 several, 0 unknown; r: 0 several or unknown). r is only given when GeoNames names the region of
every institution.
Writes
- WORK/people/paper_list.pq: author, paper, year, field, number of authors, type, c, r for the authors of step 4,
- WORK/people/paper_authors/*.pq: the authors j of these papers with their region r and their institutions i, one row
  per author and institution; for papers with more than 50 authors only the authors of step 4,
- WORK/compact/place/*.pq: author, year, r, institution for all authors with a place in one of the 25 countries, 1993-2018.
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import ORIGINS, PEOPLE, SNAPSHOT, WORK, WORKS, codes

OUT = WORK / "compact" / "place"
SHARED = PEOPLE / "paper_authors"
TYPES = {"article": 1, "review": 2, "conference-paper": 3}


@njit(cache=True)
def table(ids, values):
    """hash table: institution -> value"""
    size = 2
    while size < len(ids) * 2.4:
        size *= 2
    k, v, mask = np.zeros(size, np.int64), np.zeros(size, np.int64), size - 1
    for z in range(len(ids)):
        h = ((ids[z] * 104729) ^ (ids[z] >> 9)) & mask
        while k[h] != 0 and k[h] != ids[z]:
            h = (h + 1) & mask
        k[h] = ids[z]
        v[h] = values[z]
    return k, v


@njit(cache=True)
def look_up(x, k, v):
    out, mask = np.zeros(len(x), np.int64), len(k) - 1
    for j in range(len(x)):
        h = ((x[j] * 104729) ^ (x[j] >> 9)) & mask
        while k[h] != 0 and k[h] != x[j]:
            h = (h + 1) & mask
        if k[h] == x[j]:
            out[j] = v[h]
    return out


@njit(cache=True)
def place(offset, value):
    """common country and common region of the institutions of each author slot"""
    n = len(offset) - 1
    c, r = np.zeros(n, np.int16), np.zeros(n, np.int16)
    for j in range(n):
        country = region = 0
        gap = weak = False
        for t in range(offset[j], offset[j + 1]):
            cc, reg = value[t] // 10**8, (value[t] // 10000) % 10000
            if cc <= 0:
                gap = True
                continue
            country = cc if country in (0, cc) else -1
            if reg <= 0:
                gap = True
            if value[t] % 10000 == 0:
                weak = True
            region = reg if region in (0, reg) else -1
        c[j] = country
        if country > 0 and region > 0 and not gap and not weak:
            r[j] = region
    return c, r


def number(x, start=22):
    return pc.fill_null(pc.cast(pc.utf8_slice_codeunits(x, start=start), pa.int64()), 0)


def read(path):
    """paper list of the authors of step 4 and places of all authors, from one file of works"""
    t = (
        pq.ParquetFile(path)
        .read(
            columns=[
                "id",
                "publication_year",
                "type",
                "primary_topic",
                "authorships.list.element.author.id",
                "authorships.list.element.institutions.list.element.id",
            ]
        )
        .combine_chunks()
    )
    y = pc.fill_null(t["publication_year"].chunk(0), 0).to_numpy() if len(t) else np.zeros(0, int)
    kind = pc.dictionary_encode(t["type"].combine_chunks())
    kind = np.array([TYPES.get(s, 0) for s in kind.dictionary.to_pylist()] + [0], np.int8)[pc.fill_null(kind.indices, -1).to_numpy()]
    keep = (y >= 1989) & (y <= 2024) & (kind > 0)
    if not keep.any():
        return 0, None
    t = t.filter(pa.array(keep)).combine_chunks()
    authorships = t["authorships"].chunk(0)
    slots = pc.list_flatten(authorships)
    author = number(slots.field("author").field("id")).to_numpy()  # 0 = author without a number
    paper = pc.list_parent_indices(authorships).to_numpy()
    year = y[keep][paper].astype(np.int16)
    institutions = slots.field("institutions")
    institution = number(pc.list_flatten(institutions).field("id")).to_numpy()
    start = institutions.offsets.to_numpy()
    assert start[0] == 0 and start[-1] == len(institution)
    c, r = place(start, look_up(institution, *TABLE))
    # places of all authors
    slot = pc.list_parent_indices(institutions).to_numpy()
    use = HOME[r[slot]] & (year[slot] >= 1993) & (year[slot] <= 2018) & (author[slot] > 0)
    s = slot[use]
    places = pa.table(dict(a=author[s], y=year[s], r=r[s], i=institution[use]))
    duckdb.sql("select distinct a, y, r, i from places").write_parquet(str(OUT / (path.stem + ".pq")), compression="zstd")
    # papers of the authors of step 4
    own = pc.is_in(pa.array(author), value_set=MOVERS).to_numpy(zero_copy_only=False)
    field = number(t["primary_topic"].chunk(0).flatten()[0].flatten()[0], len("https://openalex.org/fields/")).to_numpy()
    p = paper[own]
    wid = number(t["id"].chunk(0)).to_numpy()
    team = np.diff(authorships.offsets.to_numpy())
    shared = np.zeros(len(team), bool)
    shared[p] = True
    shared = (shared & (team <= 50))[paper] | own
    none = np.flatnonzero(shared & (np.diff(start) == 0))
    listed = np.flatnonzero(shared[slot])
    s = np.r_[slot[listed], none]
    shared = pa.table(dict(wid=wid[paper[s]], j=author[s], r=r[s], i=np.r_[institution[listed], np.zeros(len(none), np.int64)]))
    pq.write_table(shared, SHARED / (path.stem + ".pq"), compression="zstd")
    papers = pa.table(
        dict(
            a=author[own],
            wid=wid[p],
            y=year[own],
            f=field[p].astype(np.int8),
            team=team[p].astype(np.int32),
            type=kind[keep][p],
            c=c[own],
            r=r[own],
        )
    )
    return int((author > 0).sum()), papers


def prepare():
    global TABLE, HOME, MOVERS
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    duckdb.sql("set threads=1")
    g = pd.read_parquet(WORK / "compact" / "institution_region.pq")
    TABLE = table(
        g.i.to_numpy(np.int64), g.cid.to_numpy(np.int64) * 10**8 + g.rid.to_numpy(np.int64) * 10000 + g.rprimary.to_numpy(np.int64)
    )
    region = codes()[1]
    HOME = np.zeros(max(region.values()) + 1, bool)
    HOME[[k for name, k in region.items() if name[:2] in ORIGINS]] = True
    HOME[0] = False
    MOVERS = pa.array(pd.read_parquet(WORK / "compact" / "first_moves.pq", columns=["a"]).a)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    SHARED.mkdir(parents=True, exist_ok=True)
    files = sorted(WORKS.glob("[0-9]*.parquet"))
    entities = json.loads((SNAPSHOT / "manifest.json").read_text())["entities"]
    expected = len(next(e["files"] for e in entities if e["entity"] == "works"))
    assert len(files) == expected, f"{len(files)} of {expected} files in {WORKS}: run prepare/00_download_works.py to the end"
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4, initializer=prepare) as pool:
        done = list(pool.map(read, files))
    papers = pa.concat_tables([t for _, t in done if t is not None])
    pq.write_table(papers, PEOPLE / "paper_list.pq", compression="zstd")
    print("files", len(files), "author-paper rows", sum(n for n, _ in done), "of the authors of step 4", len(papers))
