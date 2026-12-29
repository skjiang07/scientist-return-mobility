"""Addresses printed on the papers of the returnees -> ADDRESSES/key_years.pq (private).

Reads five columns of the OpenAlex works table from the public bucket, file by file, and keeps the rows of returnees
with a known region in three years: the last two years at home before the move ("old") and the year of return ("L").
OpenAlex replaces the table with every release; the study used the release of 2026-10-14 and read it on 27 December
2026. By then 25 of the 1,898 files had been replaced; from these, the study used only papers whose authors and assigned
institutions were the same as in the copy made for step 0. That selection is not part of this script; it is not needed
when all steps use one release.

usage: python 01_download_addresses.py [first file] [last file]
key_years.pq is written when all files have been read.
"""

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from pyarrow import fs

sys.path[:0] = [str(Path(__file__).resolve().parents[1]), str(Path(__file__).resolve().parents[1] / "analysis")]
from common import SAMPLES, movers, returns, sample

from settings import ADDRESSES, SNAPSHOT

COLUMNS = [
    "id",
    "publication_year",
    "authorships.list.element.author.id",
    "authorships.list.element.affiliations.list.element.raw_affiliation_string",
    "authorships.list.element.affiliations.list.element.institution_ids.list.element",
]


def number(url):
    return int(url.rsplit("/", 1)[1][1:])


def read(file, authors):
    """rows a, wid, y, raw (printed address), inst (institutions that OpenAlex assigns to it)"""
    out = []
    for g in range(file.metadata.num_row_groups):
        t = file.read_row_group(g, columns=COLUMNS, use_threads=False).combine_chunks()
        listed = t["authorships"].combine_chunks()
        paper = pc.list_parent_indices(listed).to_numpy()
        author = pc.list_flatten(listed)
        hit = np.flatnonzero(pc.is_in(pc.struct_field(author, ["author", "id"]), value_set=authors).to_numpy(zero_copy_only=False))
        works, years = (t[c].take(pa.array(paper[hit])).to_pylist() for c in ("id", "publication_year"))
        for x, work, year in zip(author.take(pa.array(hit)).to_pylist(), works, years):
            for z in x["affiliations"] or [dict(raw_affiliation_string=None, institution_ids=None)]:
                ids = [number(i) for i in z["institution_ids"] or []]
                out.append((number(x["author"]["id"]), number(work), year, z["raw_affiliation_string"], ids))
    return pd.DataFrame(out, columns=["a", "wid", "y", "raw", "inst"])


def main(first=0, last=None):
    returned = returns(movers())
    d = pd.concat([sample(returned, name) for name in SAMPLES])[["a", "prevA", "lastA", "L"]]
    authors = pa.array(["https://openalex.org/A%d" % a for a in d.a])
    manifest = json.loads((SNAPSHOT / "manifest.json").read_text())
    files = next(e["files"] for e in manifest["entities"] if e["entity"] == "works")
    bucket = fs.S3FileSystem(anonymous=True, region="us-east-1")
    (ADDRESSES / "files").mkdir(parents=True, exist_ok=True)

    def get(k):
        path = ADDRESSES / "files" / f"{k:04d}.pq"
        if not path.exists():
            with bucket.open_input_file(files[k]["url"].replace("s3://", "")) as f:
                t = read(pq.ParquetFile(f, pre_buffer=True), authors).merge(d, on="a")
            t["when"] = np.select([(t.y == t.prevA) | (t.y == t.lastA), t.y == t.L], ["old", "L"], "")
            t = t[t.when != ""]
            t[["a", "wid", "y", "when", "raw", "inst"]].to_parquet(path.with_suffix(".part"), compression="zstd", index=False)
            path.with_suffix(".part").rename(path)

    with ThreadPoolExecutor(8) as pool:
        list(pool.map(get, range(len(files))[slice(first, last)]))
    paths = [ADDRESSES / "files" / f"{k:04d}.pq" for k in range(len(files))]
    missing = sum(not p.exists() for p in paths)
    if missing:
        sys.exit(f"{missing} of {len(files)} files have not been read yet, key_years.pq is not written")
    q = pd.concat([pd.read_parquet(p) for p in paths], ignore_index=True)
    q.to_parquet(ADDRESSES / "key_years.pq", compression="zstd", index=False)
    print("files", len(paths), "addresses", len(q), "people", q.a.nunique())


if __name__ == "__main__":
    main(*(int(x) for x in sys.argv[1:3]))
