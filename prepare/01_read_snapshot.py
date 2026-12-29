"""Step 1. Author profiles and institutions of the OpenAlex snapshot -> small columnar files.

Writes WORK/compact/output/*.pq (author, year, number of works), WORK/compact/affiliation/*.pq (author, year,
institution) and WORK/compact/institutions.pq, fields.pq.
"""

import json
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import RELEASE, SNAPSHOT, WORK

pa.set_cpu_count(3)
pa.set_io_thread_count(2)
OUT = WORK / "compact"
MANIFEST = json.loads((SNAPSHOT / "manifest.json").read_text())
assert MANIFEST["date"] == RELEASE


def files(entity):
    for f in next(e["files"] for e in MANIFEST["entities"] if e["entity"] == entity):
        p = SNAPSHOT / f["url"].split("data/parquet/")[1]
        assert p.stat().st_size == f["meta"]["content_length"], p
        yield p, f["meta"]["record_count"]


def number(x):
    """https://openalex.org/A123 -> 123"""
    return pc.cast(pc.utf8_slice_codeunits(x, start=22), pa.int64())


def write(table, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(table, path, compression="zstd", compression_level=2, row_group_size=200000)


for name, columns in {
    "institutions": ["id", "country_code", "type", "display_name", "geo", "ror", "is_super_system", "status", "works_count"],
    "fields": ["id", "display_name", "domain"],
}.items():
    write(pa.concat_tables([pq.ParquetFile(p).read(columns=columns) for p, _ in files(name)]), OUT / (name + ".pq"))

profiles = 0
for k, (path, rows) in enumerate(files("authors")):
    t = (
        pq.ParquetFile(path)
        .read(
            columns=[
                "id",
                "affiliations.list.element.institution.id",
                "affiliations.list.element.institution.country_code",
                "affiliations.list.element.years.list.element",
                "counts_by_year.list.element.year",
                "counts_by_year.list.element.works_count",
            ]
        )
        .combine_chunks()
    )
    assert t.num_rows == rows
    profiles += rows
    author = number(t["id"].chunk(0))
    # one row per author, institution and year
    affiliation = t["affiliations"].chunk(0)
    flat = pc.list_flatten(affiliation)
    years = flat.field("years")
    of_row = pc.list_parent_indices(years)
    institution = flat.field("institution")
    write(
        pa.table(
            dict(
                a=pc.take(author, pc.take(pc.list_parent_indices(affiliation), of_row)),
                y=pc.list_flatten(years),
                i=pc.take(number(institution.field("id")), of_row),
                cc=pc.take(institution.field("country_code"), of_row),
            )
        ),
        OUT / "affiliation" / f"{k:04d}.pq",
    )
    # one row per author and year with publications
    count = t["counts_by_year"].chunk(0)
    flat = pc.list_flatten(count)
    output = pa.table(dict(a=pc.take(author, pc.list_parent_indices(count)), y=flat.field("year"), w=flat.field("works_count")))
    write(output.filter(pc.greater(output["w"], 0)), OUT / "output" / f"{k:04d}.pq")
print("author profiles", profiles)
