"""Step 10. Employment and education histories from the public ORCID file, for people outside the main study.

Reads the summaries of the 2026 public data file without unpacking it. Kept are records with at least two jobs in at
least two countries and one job at an institution of the study. Records whose ORCID iD OpenAlex links to a mover of
step 7 are left out. No names, titles or iDs are written.

An organisation is matched by its ROR, GRID or FundRef number, or by its exact name within the country.
Writes WORK/people/job_histories.pq with one row per job or degree:
person (running number), j (row in institutions.pq, -1 if not matched), mode (how it was matched), cc (country),
b, u (start year, month), e, v (end year, month; 0 = open or unknown), role (type of job or degree),
client (entered by an organisation, not by the person). The numbers of records go to results/orcid_records.csv.
"""

import csv
import html
import io
import json
import re
import sys
import unicodedata
import zipfile
from functools import lru_cache
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

try:
    from isal import igzip as gzip  # about three times faster
except ImportError:
    import gzip

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import ORCID, RESULTS, ROR, SNAPSHOT, people

COLUMNS = "person j mode cc b u e v role client".split()
last = lambda s: (s or "").strip().strip("/").split("/")[-1].lower()


@lru_cache(130000)
def plain(name):
    """lower case, letters and digits only; empty for names that are too short to be safe"""
    x = re.sub(r"[\W_]+", "", unicodedata.normalize("NFKC", name).casefold())
    asian = re.search(r"[\u3040-\u30ff\u3400-\u9fff\uac00-\ud7af]", x)
    return x if len(x) >= 6 or (len(x) >= 4 and asian) else ""


class Organisations:
    """number or name of an organisation -> row in institutions.pq; -1 = not in the study, -2 = two candidates"""

    def __init__(self):
        g = pd.read_parquet(people("institutions"))
        self.cc = g.cc.tolist()
        self.countries = set(self.cc)
        self.number, self.name = {}, {}
        row_of = {last(x): j for j, x in enumerate(g.ror) if isinstance(x, str) and x}

        def put(table, key, j):
            table[key] = -2 if table.get(key, j) != j else j

        with zipfile.ZipFile(ROR / "v2.14-2026-10-06-ror-data.zip") as z, z.open(next(n for n in z.namelist() if n.endswith(".csv"))) as f:
            for row in csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig")):
                j = row_of.get(last(row["id"]), -1)
                country = row["locations.geonames_details.country_code"]
                put(self.number, ("ROR", last(row["id"])), j)
                for kind in ("grid", "fundref"):
                    for x in row[f"external_ids.type.{kind}.all"].split(";"):
                        if last(x):
                            put(self.number, (kind.upper(), last(x)), j)
                names = [row["names.types.ror_display"]]
                for kind in ("alias", "label"):
                    names += [re.sub(r"^[A-Za-z_0-9-]+:\s*", "", x.strip()) for x in row["names.types." + kind].split(";")]
                for x in map(plain, names):
                    if x:
                        put(self.name, (country, x), j)
        for j, (country, x) in enumerate(zip(g.cc, g.name)):
            if isinstance(x, str) and plain(x):
                put(self.name, (country, plain(x)), j)

    def find(self, scheme, value, country, name):
        if country not in self.countries:
            return -1, "out"
        if scheme in ("ROR", "FUNDREF", "GRID") and value:
            j = self.number.get((scheme, last(value)))
            if j is not None:
                if j < 0:
                    return -1, "unmapped_id"
                return (j, "id") if self.cc[j] == country else (-1, "country")
            if scheme == "ROR":
                return -1, "unknown_ror"
        if not plain(name):
            return -1, "short"
        j = self.name.get((country, plain(name)), -1)
        if j == -2:
            return -1, "ambiguous"
        return (j, "name") if j >= 0 and self.cc[j] == country else (-1, "unmapped")


ROLES = [
    (
        "secondary",
        r"visit|honorar|guest|adjunct|emerit|volunt|affiliat|extern(al|o|e)|part.time|part time|invited|associé|convidad|兼职|兼任|客座|访问|名誉",
    ),
    ("postdoctoral", r"post.?doc|post.?dout|pos.?doc|pós.?dout|博士后|postdoc|research fellow"),
    ("training", r"ph\.? ?d|student|intern\b|trainee|doctoral|doctorant|candida|residen[ct]|研究生"),
    ("faculty", r"prof|lecturer|faculty|staff|tenure|chair|enseignant|docent|enseign|maître|maitre|associate director|准教|助教|教授"),
]
DEGREES = [
    ("post_training", r"post.{0,4}(doc|dout)|pós.{0,3}(doc|dout)|pos.{0,3}doc|博士后|博士後"),
    (
        "doctoral",
        r"ph\.?\s*d\.?\b|doctor of philosophy|d\.?\s*phil\b|doctorate|doctoral|doctorant|doctorado|doutorado|dottorato|doctorat|doctor in |doktorat|dr\.\s*(rer|ing)|博士|박사",
    ),
    ("masters", r"master|m\.?\s*sc\.?\b|maitrise|maestría|mestrado|magister|硕士|碩士|修士"),
    ("bachelors", r"bachelor|b\.?\s*sc\.?\b|licencia|laurea|baccala|学士|學士"),
]
ROLES, DEGREES = ([(k, re.compile(p)) for k, p in t] for t in (ROLES, DEGREES))


@lru_cache(64000)
def role(title):
    x = " ".join(unicodedata.normalize("NFKC", title).split()).strip()[:300].casefold()
    return next((k for k, p in ROLES if p.search(x)), "other") if x else "missing"


@lru_cache(64000)
def degree(title):
    x = unicodedata.normalize("NFKC", title).casefold().strip()
    return next((k for k, p in DEGREES if p.search(x)), "other_degree") if re.sub(r"[\W_]+", "", x) else "no_degree"


def part(s, tag):
    j = s.find(b"<common:" + tag + b">")
    return s[j + 9 + len(tag) : s.find(b"<", j + 9 + len(tag))] if j >= 0 else b""


def text(s, tag):
    x = part(s, tag).decode("utf8", "replace")
    return (html.unescape(x) if "&" in x else x).strip()


def date(s, tag):
    j = s.find(b"<common:" + tag)
    if j < 0:
        return 0, 0
    s = s[j : s.find(b"</common:" + tag, j)]
    y, m = part(s, b"year"), part(s, b"month")
    return int(y) if y.isdigit() and len(y) <= 4 else 0, int(m) if m.isdigit() and len(m) <= 2 else 0


def entries(record, kind, organisations, classify):
    """all <kind>-summary entries of a record"""
    a = record.find(b"<activities:" + kind + b"s")
    b = record.find(b"</activities:" + kind + b"s>", a)
    out = []
    if a < 0 or b < 0:
        return out
    opening, closing = b"<" + kind + b":" + kind + b"-summary", b"</" + kind + b":" + kind + b"-summary>"
    a = record.find(opening, a, b)
    while a >= 0:
        e = record.find(closing, a, b)
        s = record[a:e]
        country = text(s, b"country")
        j, mode = organisations.find(
            text(s, b"disambiguation-source"), text(s, b"disambiguated-organization-identifier"), country, text(s, b"name")
        )
        out.append(
            (
                j,
                mode,
                country,
                *date(s, b"start-date"),
                *date(s, b"end-date"),
                classify(text(s, b"role-title")),
                b"<common:source-client-id" in s,
            )
        )
        a = record.find(opening, e, b)
    return out


def linked_ids():
    """ORCID iDs that OpenAlex gives for the movers"""
    movers = pa.array(pd.read_parquet(people("movers"), columns=["a"]).a)
    out = set()
    for f in json.loads((SNAPSHOT / "authors" / "manifest.json").read_text())["files"]:
        t = (
            pq.ParquetFile(SNAPSHOT / f["url"].split("/parquet/")[1])
            .read(columns=["id", "orcid", "ids.observed_orcids.list.element"])
            .combine_chunks()
        )
        t = t.filter(pc.is_in(pc.cast(pc.utf8_slice_codeunits(t["id"], start=22), pa.int64()), value_set=movers))
        for a, b in zip(t["orcid"].to_pylist(), t["ids"].combine_chunks().field("observed_orcids").to_pylist()):
            out.update(x.split("/")[-1].strip().upper() for x in [a, *(b or [])] if x)
    return out


def files(stream):
    """name and content of every file in the tar archive, read from start to end"""
    while True:
        head = stream.read(512)
        if len(head) < 512 or head[0] == 0:
            return
        size = int(head[124:136].strip(b"\0 ") or b"0", 8)
        content = stream.read((size + 511) // 512 * 512)
        if head[156:157] == b"0":
            yield head[:100].rstrip(b"\0").decode(), content[:size]


def main(limit=None):
    organisations, study = Organisations(), linked_ids()
    print("organisation numbers", len(organisations.number), "names", len(organisations.name), "iDs of movers", len(study), flush=True)
    rows, records, left_out, kept = [], 0, 0, 0
    with gzip.open(ORCID / "ORCID_2026_10_summaries.tar.gz", "rb") as archive:
        for name, record in files(io.BufferedReader(archive, 1 << 20)):
            if not name.endswith(".xml"):
                continue
            records += 1
            if limit and records > limit:
                break
            if name[-23:-4] in study:
                left_out += 1
                continue
            if record.count(b"<employment:employment-summary") < 2:
                continue
            jobs = entries(record, b"employment", organisations, role)
            if len({x[2] for x in jobs if x[2] and 1900 <= x[3] <= 2026}) < 2 or not any(x[0] >= 0 for x in jobs):
                continue
            rows += [(kept, *x) for x in jobs + entries(record, b"education", organisations, degree)]
            kept += 1
    t = pd.DataFrame.from_records(rows, columns=COLUMNS)
    t = t.astype(dict(person="int32", j="int32", b="int16", u="int8", e="int16", v="int8", client=bool))
    t.to_parquet(people("job_histories"), compression="zstd", index=False)
    counted = {"records in the file": records, "left out, linked to a mover": left_out, "kept": kept, "jobs and degrees of these": len(t)}
    print(counted)
    if not limit:
        RESULTS.mkdir(parents=True, exist_ok=True)
        pd.Series(counted, name="number").rename_axis("quantity").to_csv(RESULTS / "orcid_records.csv")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else None)
