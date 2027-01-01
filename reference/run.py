"""Entry points for the independent, offline checks. No confidential files required."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sys
import subprocess

ROOT = Path(__file__).resolve().parent
CURRENT = ROOT / "current"
PLOTS = {"OriginComparisons": "FigS4", "HubComparisons": "FigS5"}
NAMES = {f"Fig{i}" for i in range(1, 5)} | {f"FigS{i}" for i in range(1, 9)}


def run(script: str, *args) -> None:
    env = {k: v for k, v in os.environ.items() if not k.startswith("RETURN_")}
    env.update(MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    subprocess.run([sys.executable, "-B", str(ROOT / script), *map(str,args)],
                   cwd=ROOT, env=env, check=True)


def rows(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f))


def check() -> None:
    run("current/scripts/replication31.py")
    run("current/exchange_check/verify_aggregate.py")
    reference = CURRENT/"aggregate"
    t = list(csv.DictReader((reference/"specialty.csv").read_text().splitlines()))
    for r in t:
        ex = float(r["observed"]) - float(r["expected"])
        assert math.isclose(ex, float(r["value"]), abs_tol=1e-7)
        contribution = float(r["effect_changers"]) * int(r["flips"])/int(r["n"])
        assert math.isclose(ex, contribution, abs_tol=1e-7)
    print("Verified observed, expected and variable-status contributions for all",len(t),"restrictions.")
    for s in ("main_comparisons", "earlier_links"):
        src = ROOT.parent / "results" / f"{s}.csv"
        assert rows(src) == rows(reference/src.name), s
    print("Cross-checked the baseline inputs.")
    run("current/scripts/support_check.py")
    print("PASS. These checks verify saved aggregate inputs. They do not refit individual models.")


def content_hash(page) -> str:
    # FreeType versions alter kerning and a few leader-line endpoints.
    # Keep the labels, colours and drawing operations for a second check.
    labels = [(s["text"], s["font"], round(s["size"], 3), s["color"])
              for block in page.get_text("dict")["blocks"]
              for line in block.get("lines", []) for s in line["spans"]]
    paths = [(p["type"],p["color"],p["fill"],p["width"],[e[0] for e in p["items"]])
             for p in page.get_drawings()]
    encoded = json.dumps([labels,paths],separators=(",",":"),ensure_ascii=False)
    return hashlib.sha256(encoded.encode()).hexdigest()


def draw() -> None:
    import pymupdf
    from matplotlib import font_manager
    for w in ("normal", "bold"):
        font_manager.findfont(font_manager.FontProperties(family="Arial",weight=w),
                              fallback_to_default=False)
    for script in ("charts/draw_main", "charts/draw_si", "charts/draw_s6", "scripts/draw31"):
        run("current/"+script+".py")
    target = ROOT / "outputs/figures"
    target.mkdir(parents=True,exist_ok=True)
    expected = json.loads((CURRENT/"reference_renders.json").read_text())
    matched, pip_matched, verified = 0, 0, set()
    for filename, ref in expected.items():
        folder = CURRENT / ("figs" if filename in {"Fig2","FigS7","FigS8"} else "charts/output")
        canonical = PLOTS.get(filename, filename)
        if canonical not in NAMES or canonical in verified:
            raise ValueError(canonical)
        verified.add(canonical)
        src = folder / (filename+".pdf")
        with pymupdf.open(src) as doc:
            assert len(doc) == 1
            page = doc[0]
            fonts = [t[3] for t in page.get_fonts()]
            assert fonts and all("Arial" in t for t in fonts) and not page.get_images()
            pix = page.get_pixmap(matrix=pymupdf.Matrix(2,2))
            assert (pix.width,pix.height)==(ref["width"],ref["height"])
            assert content_hash(page) == ref["content"], f"Inspect labels and vector operations in {canonical}"
            pixel_hash = hashlib.sha256(pix.samples).hexdigest()
            matched += int(pixel_hash == ref["render144"])
            pip_matched += int(pixel_hash == ref["pip_render144"])
            if pixel_hash not in (ref["render144"], ref["pip_render144"]):
                print(canonical,"differs from both reference renders. Check the renderer and Arial versions.")
        for ext in (".pdf",".png"):
            shutil.copyfile(folder / (filename+ext),target / (canonical+ext))
    assert verified == NAMES
    print("Created 12 intermediate renders in",target)
    print("Labels and drawing operations verified for all",len(verified),"figures.")
    print("Exact 144 dpi pixel matches to the original build:", matched, "of", len(verified))
    print("Exact 144 dpi pixel matches to the pip build:", pip_matched, "of", len(verified))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O to enable the checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task",choices=("check","figures"))
    opt=parser.parse_args()
    if opt.task=="check":
        check()
    elif opt.task=="figures":
        draw()
