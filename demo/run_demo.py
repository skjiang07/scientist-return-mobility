"""Run the analysis on invented people and compare the results with demo/expected_output.csv.

usage: python demo/run_demo.py [folder for the files; default: demo/output]
The number of random draws is small, so the demo takes about half a minute. The numbers have no meaning outside the demo.
"""

import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "output").resolve()
EXPECTED = HERE / "expected_output.csv"
STEPS = [  # the scripts of one line do not depend on each other
    ["demo/invented_people"],
    ["analysis/narrower_comparisons", "analysis/main_comparisons", "analysis/routes_and_excess", "analysis/hubs"]
    + ["analysis/time_since_departure", "analysis/interval_coverage", "analysis/number_of_institutions"]
    + ["analysis/earlier_links", "analysis/coauthors", "analysis/orcid", "analysis/late_papers", "analysis/clean_break"],
    ["analysis/sample_description"],
    ["checks/recount", "checks/recount_clean_break", "figures/make_figures Fig1 Fig2 Fig3 FigS1 FigS3"]
    + ["figures/affiliations_before_return"],
]
env = dict(os.environ, RETURN_WORK=str(OUT / "work"), RETURN_RESULTS=str(OUT / "results"), RETURN_FIGURES=str(OUT / "figures"))
for name in ("RETURN_PEOPLE", "RETURN_ADDRESSES"):
    env.pop(name, None)
env.update(RETURN_DRAWS="999", RETURN_SWEEPS="1000", RETURN_BURN="200", RETURN_DATASETS="100", OPENBLAS_NUM_THREADS="1")


def run(step):
    name, *arguments = step.split()
    begin = time.time()
    done = subprocess.run([sys.executable, str(HERE.parent / (name + ".py")), *arguments], env=env, capture_output=True, text=True)
    print("%-36s %5.1f s  %s" % (name, time.time() - begin, "FAILED" if done.returncode else "ok"), flush=True)
    return done


begin = time.time()
for steps in STEPS:
    with ThreadPoolExecutor(4) as pool:
        for done in pool.map(run, steps):
            if done.returncode:
                sys.exit(done.stderr)
            if "recount" in done.args[1]:
                print(done.stdout)
                if "differences from the result tables: 0" not in done.stdout:
                    sys.exit("The recount does not agree with the result tables.")

found = []
for path in sorted((OUT / "results").glob("*.csv")):
    t = pd.read_csv(path)
    if {"id", "value"} <= set(t):
        t = t.assign(table=path.stem, rule=t.rule if "rule" in t else "")
        if t.duplicated(["id", "rule"]).any():  # the same estimate for several groups of people, named in "sample"
            t = t.assign(id=t.id + " | " + t["sample"])
        found.append(t.reindex(columns=["table", "id", "rule", "n", "value", "lo", "hi"]))
found = pd.concat(found).round(6)
found.to_csv(OUT / "output.csv", index=False)
print("all steps finished in %.0f seconds; %d estimates in %s" % (time.time() - begin, len(found), OUT / "output.csv"))
if EXPECTED.exists():
    read = lambda path: pd.read_csv(path).fillna({"rule": ""})
    both = read(OUT / "output.csv").merge(read(EXPECTED), on=["table", "id", "rule"], how="outer", suffixes=("", "_"))
    columns = ("n", "value", "lo", "hi")
    missing = int(both.value.isna().sum() + both.value_.isna().sum() + sum((both[c].isna() != both[c + "_"].isna()).sum() for c in columns))
    largest = {c: round(float((both[c] - both[c + "_"]).abs().max()), 6) for c in columns}
    print("missing estimates:", missing, "| largest differences from the expected output:", largest)
    if missing or max(largest.values()) >= 1e-3:
        sys.exit("The results differ from the expected output.")
    print("DEMO PASSED")
