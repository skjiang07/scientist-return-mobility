"""All folders used by the scripts. Set the environment variables or edit the defaults below."""

import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def _folder(variable, default):
    return Path(os.environ.get(variable, default)).expanduser()


# --- source files (public, not part of this repository) ---
RAW = _folder("RETURN_RAW", ROOT / "raw")
SNAPSHOT = _folder("RETURN_SNAPSHOT", RAW / "openalex" / "parquet")  # authors/, institutions/, fields/, manifest.json
WORKS = _folder("RETURN_WORKS", RAW / "works")  # 0000.parquet ... from prepare/00_download_works.py
GEOGRAPHY = _folder("RETURN_GEOGRAPHY", RAW / "geography")  # GeoNames, NUTS and geoBoundaries files
ROR = _folder("RETURN_ROR", RAW / "ror")  # v2.14-2026-10-06-ror-data.zip
ORCID = _folder("RETURN_ORCID", RAW / "orcid")  # ORCID_2026_10_summaries.tar.gz

# --- files with one row per person, year or paper: private, never share them ---
WORK = _folder("RETURN_WORK", ROOT / "work")
TEMP = WORK / "temporary"
PEOPLE = _folder("RETURN_PEOPLE", WORK / "people")
ADDRESSES = _folder("RETURN_ADDRESSES", WORK / "addresses")

# --- aggregate results ---
RESULTS = _folder("RETURN_RESULTS", ROOT / "results")
FIGURES = _folder("RETURN_FIGURES", ROOT / "figures" / "output")

RELEASE = "2026-10-14"
ORIGINS = "AT AU BR CA CH CN DE ES FI FR GR IL IN IR IT JP KR MY NL NZ PL PT RU SE US".split()


def people(name):
    """Path of a private file, for example people('movers')."""
    return str(PEOPLE / (name + ".pq"))


def codes():
    """Numbers used for countries and regions in the private files."""
    c = json.loads((WORK / "codes.json").read_text())
    return c["country"], c["region"]
