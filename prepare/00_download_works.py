"""Step 0. Read six columns of the OpenAlex works table from the public bucket and store them file by file.

The full works table is several hundred gigabytes; the six columns take about 10 GB. Nothing else of the works is
needed. The authors, institutions and fields tables are used as they are: download them with
    aws s3 sync --no-sign-request s3://openalex/data/parquet/authors <RETURN_SNAPSHOT>/authors
and in the same way for institutions and fields, together with manifest.json.
OpenAlex replaces the snapshot with every release. The study used the release of 2026-10-14.
"""

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyarrow.parquet as pq
from pyarrow import fs

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import SNAPSHOT, WORKS

COLUMNS = [
    "id",
    "publication_year",
    "type",
    "primary_topic.field.id",
    "authorships.list.element.author.id",
    "authorships.list.element.institutions.list.element.id",
]


def main(first=0, last=None):
    bucket = fs.S3FileSystem(anonymous=True, region="us-east-1")
    manifest = json.loads((SNAPSHOT / "manifest.json").read_text())
    files = next(e["files"] for e in manifest["entities"] if e["entity"] == "works")
    WORKS.mkdir(parents=True, exist_ok=True)

    def get(k):
        path = WORKS / f"{k:04d}.parquet"
        if not path.exists():
            with bucket.open_input_file(files[k]["url"].replace("s3://", "")) as f:
                t = pq.ParquetFile(f, pre_buffer=True).read(columns=COLUMNS, use_threads=False)
            assert t.num_rows == files[k]["meta"]["record_count"], files[k]["url"]
            pq.write_table(t, path.with_suffix(".part"), compression="zstd")
            path.with_suffix(".part").rename(path)
        return pq.read_metadata(path).num_rows

    with ThreadPoolExecutor(8) as pool:
        rows = list(pool.map(get, range(len(files))[slice(first, last)]))
    print("files", len(rows), "works", sum(rows))


if __name__ == "__main__":
    main(*(int(x) for x in sys.argv[1:3]))
