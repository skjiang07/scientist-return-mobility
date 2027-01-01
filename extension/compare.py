"""Compare private prediction outputs to the 41 public aggregate tables. Read only."""

import argparse
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PREFIX = "paper/tables/"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        return reader.fieldnames, list(reader)


def equivalent(left, right):
    if left == right:
        return True
    try:
        return math.isclose(float(left), float(right), abs_tol=1e-7, rel_tol=1e-7)
    except (TypeError, ValueError):
        return False


def compare(folder):
    if not __debug__:
        raise RuntimeError("Run without -O.")
    names = [
        line.split("  ", 1)[1]
        for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    ]
    files = [ROOT / name for name in names if name.startswith(PREFIX) and name.endswith(".csv")]
    assert len(files) == 41
    cells = rows = identical = 0
    for public in files:
        candidate = folder / public.name
        if not candidate.is_file() or candidate.is_symlink():
            raise FileNotFoundError(f"Expected a regular aggregate file named {public.name}")
        names, expected = read(public)
        schema, actual = read(candidate)
        assert schema == names, public.name
        if public.name == "nested_by_country.csv":
            # Only the thresholded rows enter the public comparison.
            actual = [row for row in actual if int(row["n"]) >= 10]
            assert all(int(row["n"]) >= 10 for row in expected)
        assert len(actual) == len(expected), f"Row count differs for {public.name}"
        rows += len(actual)
        identical += int(expected == actual)
        for i, (reference, record) in enumerate(zip(expected, actual, strict=True), start=2):
            assert list(record) == names and None not in record.values(), (public.name, i)
            for key in names:
                if not equivalent(reference[key], record[key]):
                    # Never print field values from a private directory.
                    raise AssertionError(f"Mismatch in {public.name}, row {i}, column {key}")
                cells += 1
    print(f"Matched {len(files)} aggregate tables, {rows} rows and {cells} fields.")
    print(f"Tables identical as text after CSV parsing and the disclosure filter: {identical}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tables",
        required=True,
        type=Path,
        help="Private tables directory produced by extension/rerun.py",
    )
    compare(parser.parse_args().tables.resolve())
