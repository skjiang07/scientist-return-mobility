"""Joins the answers of the AI model with the key -> ADDRESSES/model.csv (private), results/reader_quality.csv

Answers: ADDRESSES/cases/answers_N.csv with the columns case and code (instructions_for_model.txt).
S and R count as the same organisation, D as different organisations, N as not readable. The first reading of a case
gives the outcome, the second one the agreement. Returns to a former institution and to another region show how well
both readers work, because the answer is known for them.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import ADDRESSES, RESULTS, people

OUTCOME = {"S": "same", "R": "same", "D": "different", "N": "not readable"}
key = pd.read_csv(ADDRESSES / "cases_key.csv")
answers = pd.concat([pd.read_csv(f) for f in sorted((ADDRESSES / "cases").glob("answers_*.csv"))])
answers["code"] = answers.code.str.strip().str.upper()
assert answers.case.is_unique and set(answers.case) == set(key.case) and answers.code.isin(list(OUTCOME)).all()
t = key.merge(answers, on="case")
t["outcome"] = t.code.map(OUTCOME)
first, second = t[t.repeat == 0], t[t.repeat == 1]
first.loc[first.route == "A", ["a", "outcome", "code"]].to_csv(ADDRESSES / "model.csv", index=False)


def kappa(x, y):
    kinds = sorted(set(x) | set(y))
    m = pd.crosstab(pd.Categorical(x, kinds), pd.Categorical(y, kinds), dropna=False).values / len(x)
    chance = (m.sum(1) * m.sum(0)).sum()
    return (np.trace(m) - chance) / (1 - chance)


rows = []


def put(reader, measure, y, unit="percent"):
    rows.append(dict(reader=reader, measure=measure, value=100 * np.mean(y) if unit == "percent" else y, unit=unit))
    rows[-1]["n"] = len(y) if unit == "percent" else None


r = pd.read_parquet(ADDRESSES / "readings.pq").merge(pd.read_parquet(people("movers"), columns=["a", "B"]), on="a")
r = r[r.B <= 2014]  # main sample
known = r[r.route != "A"]
put("program", "return to a former institution: it or its group is named in the year of return", r.former_group_L[r.route == "O"])
put(
    "program",
    "return to another region: a former institution or its group is named in the year of return",
    r.former_group_L[r.route == "D"],
)
put("program", "address in the year of return names the institution assigned to it, both routes", known.new_L)
put("program", "address before the move names the former institution, both routes", known.former_before)
for route, right, what in (
    ("O", "same", "return to a former institution: read as the same organisation"),
    ("D", "different", "return to another region: read as different organisations"),
):
    z = first[first.route == route].outcome
    put("model", what, z == right)
    put("model", what + ", of the readable cases", z[z != "not readable"] == right)
both = second.merge(first[["a", "outcome"]], on="a", suffixes=("_2", "_1"))
put("model", "cases read twice with the same outcome", both.outcome_1 == both.outcome_2)
put("model", "kappa of the two readings", kappa(both.outcome_1, both.outcome_2), "kappa")
put("model", "returns through another institution that were read", int((first.route == "A").sum()), "cases")
RESULTS.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows).to_csv(RESULTS / "reader_quality.csv", index=False)
print(pd.DataFrame(rows).round(2).to_string(index=False))
