"""Standard-library regression tests for the public release."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from paper.multiplicity import holm, stars
from paper.workbook.fingerprints import signature


class NumericalTests(unittest.TestCase):
    def test_holm_with_ties_and_cap(self):
        self.assertEqual(holm([0.2, 0.01, 0.01, 0.9]), [0.4, 0.04, 0.04, 0.9])
        self.assertEqual(holm([1, 0.8, 0.9]), [1, 1, 1])
        self.assertEqual(holm([0.02, 0.013, 0.011]), [0.033, 0.033, 0.033])
        self.assertEqual(holm([]), [])

    def test_display_thresholds_are_strict(self):
        self.assertEqual([stars(q) for q in (0, 0.001, 0.01, 0.05)], ["***", "**", "*", ""])

    def test_formula_change_with_same_value_is_detected(self):
        def get(formula):
            text = f'<worksheet><c r="B3"><f>{formula}</f><v>5</v></c></worksheet>'
            return signature(ET.fromstring(text), [])

        self.assertNotEqual(get("A2+A3"), get("A2+A4"))

    def test_country_prediction_thresholds(self):
        def rows(file):
            with (ROOT / "paper" / file).open(encoding="utf-8-sig", newline="") as f:
                return list(csv.DictReader(f))

        released = rows("tables/nested_by_country.csv")
        self.assertTrue(all(int(r["n"]) >= 10 for r in released))
        selected = {
            r["origin"]
            for r in released
            if r["mode"] == "pre" and r["stage"] == "org_minus_reg" and int(r["n"]) >= 30
        }
        plotted = {r["Group or specification"] for r in rows("figure_data/Fig_S10.csv")}
        self.assertEqual(len(selected), 17)
        self.assertEqual(plotted, selected)

    def test_probability_examples(self):
        with (ROOT / "paper/figure_data/Multiplicity.csv").open(
            encoding="utf-8-sig", newline=""
        ) as f:
            ledger = list(csv.DictReader(f))
        examples = [
            v
            for v in (ROOT / "docs/source-data.md").read_text(encoding="utf-8").splitlines()
            if v.startswith("| Figure ")
        ]
        keys = [
            "Hub minus other excess",
            "Excess gap, initial exchange",
            "Change in coverage gap",
            "Relative gain difference (pp)",
            "Local, main",
        ]
        self.assertEqual(len(examples), len(keys))
        for line, name in zip(examples, keys, strict=True):
            (r,) = [v for v in ledger if v["Comparison"] == name]
            panel, raw, within, pooled, mark = [v.strip() for v in line.strip("|").split("|")]
            self.assertTrue(panel.startswith("Figure " + r["Panel"] + ","))
            for value, column in [
                (raw, "Raw P"),
                (within, "Holm within"),
                (pooled, "Holm across 39"),
            ]:
                precision = len(value.partition(".")[2])
                self.assertEqual(value, f"{float(r[column]):.{precision}f}")
            self.assertEqual(mark.strip(chr(96)) if mark != "None" else "", r["Figure stars"])


class ReleaseTests(unittest.TestCase):
    def test_article_numbering_and_sheet_counts(self):
        file = ROOT / "paper/workbook/data.json"
        b = json.loads(file.read_text(encoding="utf-8"))
        names = {f"Fig {i}" for i in range(1, 5)} | {f"Fig S{i}" for i in range(1, 12)}
        self.assertEqual(set(b["figs"]), names)
        sheets = json.loads(file.with_name("sheets.json").read_text(encoding="utf-8"))
        self.assertEqual(len(sheets), 42)
        self.assertEqual(sum(q["formulas"] for q in sheets.values()), 1676)
        self.assertEqual(sum(q["cells"] for q in sheets.values()), 21801)
        guide = (ROOT / "docs/crosswalk.md").read_text(encoding="utf-8")
        for name in names:
            self.assertIn(f"figure_data/{name.replace(' ','_')}.csv", guide)

    def test_cluster_contributions_have_no_location_labels(self):
        path = ROOT / "reference/current/exchange_check/01_exchanges/country_totals.csv"
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            self.assertEqual(reader.fieldnames, ["key", "n", "contribution"])
            self.assertEqual(len({r["key"] for r in reader}), 12)

    def test_documentation_links(self):
        for folder in (
            "",
            "docs",
            "reference",
            "reference/docs",
            "extension",
            "observability",
            "results",
        ):
            for path in (ROOT / folder).glob("*.md"):
                for dest in re.findall(
                    r"\[[^\]]+\]\(([^)\s]+)\)", path.read_text(encoding="utf-8")
                ):
                    ref = urlsplit(dest)
                    if ref.scheme or ref.netloc:
                        continue
                    target = (path.parent / unquote(ref.path)).resolve() if ref.path else path
                    with self.subTest(page=path.name, link=dest):
                        self.assertTrue(target.is_relative_to(ROOT) and target.exists(), dest)
                        if ref.fragment and target.is_file() and target.suffix == ".md":
                            headings = re.findall(
                                r"^#+\s+(.+)$", target.read_text(encoding="utf-8"), flags=re.M
                            )
                            anchors = {
                                re.sub(r"[^\w -]", "", s.lower()).replace(" ", "-")
                                for s in headings
                            }
                            self.assertIn(unquote(ref.fragment), anchors)

    def test_bad_invocations_fail_early(self):
        with tempfile.TemporaryDirectory() as tmp:
            for args in [
                ["-O", "run.py", "check"],
                ["run.py", "figures", "--out", tmp],
                ["run.py", "workbook", "--file", str(Path(tmp) / "absent.xlsx")],
            ]:
                with self.subTest(args=args):
                    result = subprocess.run(
                        [sys.executable, "-B", *args], cwd=ROOT, capture_output=True
                    )
                    self.assertNotEqual(result.returncode, 0)
            self.assertEqual(list(Path(tmp).iterdir()), [])


if __name__ == "__main__":
    unittest.main()
