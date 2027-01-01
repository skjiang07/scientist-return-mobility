"""Fingerprints of the visible reference cells, including formulas and cached values."""

import hashlib
import json


def signature(sheet, shared_strings):
    rows = []
    count = 0
    for cell in sheet.findall(".//{*}c"):
        value = cell.findtext("{*}v")
        kind = cell.get("t", "n")
        formula = cell.findtext("{*}f")
        if value is None and formula is None:
            continue
        if kind == "s":
            value = shared_strings[int(value)]
        elif kind == "n" and value is not None:
            value = float(value)
        count += int(formula is not None)
        rows.append([cell.get("r"), kind, value, formula])
    encoded = json.dumps(sorted(rows), separators=(",", ":"), allow_nan=False).encode()
    return {"cells": len(rows), "formulas": count, "sha256": hashlib.sha256(encoded).hexdigest()}
