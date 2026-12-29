"""Cases for the AI model -> ADDRESSES/cases/batch_N.txt and ADDRESSES/cases_key.csv (private).

A case shows the printed home-country addresses of one person before the move and in the year of return, at most five
for each side, and nothing else: no person, route, region, hub status, identifier or institution name of the database.
All returns through another institution are included, mixed with up to 200 returns to a former institution and 200
returns to another region. 210 cases are given twice, in different batches.
"""

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parents[1]), str(Path(__file__).resolve().parents[1] / "analysis")]
from importlib import import_module

from program import plain, words

from settings import ADDRESSES, people

BATCHES, MOST = 7, 5
COUNTRIES = {
    "US": ["usa", "united states", "u s a", "u.s.a", "u.s.", "united states of america"],
    "GB": ["united kingdom", "england", "scotland", "wales", "northern ireland", "uk", "u.k."],
    "CN": ["china", "p r china", "prc", "p.r. china", "people's republic of china"],
    "JP": ["japan"],
    "DE": ["germany", "deutschland", "frg"],
    "FR": ["france"],
    "IN": ["india"],
    "CA": ["canada"],
    "IT": ["italy", "italia"],
    "ES": ["spain", "espana"],
    "RU": ["russia", "russian federation", "ussr"],
    "BR": ["brazil", "brasil"],
    "PT": ["portugal"],
    "CH": ["switzerland", "schweiz", "suisse"],
    "AU": ["australia"],
    "NL": ["netherlands", "the netherlands", "holland"],
    "KR": ["korea", "south korea", "republic of korea"],
    "SE": ["sweden", "sverige"],
    "PL": ["poland", "polska"],
    "FI": ["finland"],
    "AT": ["austria", "osterreich"],
    "MY": ["malaysia"],
    "GR": ["greece"],
    "IR": ["iran"],
    "IL": ["israel"],
    "NZ": ["new zealand"],
    "other": (
        "taiwan|hong kong|singapore|belgium|denmark|norway|ireland|mexico|argentina|chile|colombia|turkey|egypt|south africa|"
        "saudi arabia|pakistan|thailand|vietnam|indonesia|philippines|ukraine|czech republic|czechia|hungary|romania|bulgaria|"
        "serbia|croatia|slovenia|slovakia|estonia|latvia|lithuania|iceland|luxembourg|cuba|peru|venezuela|nigeria|kenya|tunisia|"
        "algeria|morocco|jordan|lebanon|qatar|united arab emirates|kuwait|bangladesh|sri lanka|nepal|kazakhstan|armenia|"
        "georgia republic|cyprus|macau|macao|puerto rico|uruguay"
    ).split("|"),
}
PATTERN = {
    c: re.compile(r"(?<![a-z])(?:%s)(?![a-z])" % "|".join(re.escape(n) for n in sorted(names, key=len, reverse=True)))
    for c, names in COUNTRIES.items()
}


def countries(address):
    address = plain(address).lower()
    return {c for c, p in PATTERN.items() if p.search(address)}


def clean(address):
    """without e-mail and web addresses, telephone numbers, ORCID iDs and the words in front of "is with", "are at" """
    s = re.sub(r"\S+@\S+", "", address.replace("#TAB#", " "))
    s = re.sub(r"(?i)https?://\S+|www\.\S+", "", s)
    s = re.sub(r"(?i)\be-?mail:?.*$", "", s)
    s = re.sub(r"(?i)\b(tel|fax|phone|telephone)\b[\s.:]*[+()\d\s\-/.]{6,}", "", s)
    s = re.sub(r"^.{0,200}?\b(?:is|are|was|were)\s+(?:with|at|affiliated with)\s+(?:the\s+)?", "", s)
    s = re.sub(r"(?i)\borcid\b\S*", "", s)
    return re.sub(r"\s+", " ", s).strip(" ;,.")


def pick(q, home, country):
    """home-country addresses: the most frequent one of every assigned institution first, then the most frequent others"""
    rows = []
    for address, assigned in zip(q.raw, q.inst):
        if not isinstance(address, str) or not address.strip():
            continue
        at_home = [i for i in assigned if country.get(i) == home]
        if len(assigned) and not at_home:
            continue
        if not len(assigned):
            printed = countries(address)
            if printed and home not in printed:
                continue
        text = clean(address)
        if len(text) >= 4:
            rows.append((frozenset(words(text)), text[:230], at_home[0] if at_home else 0))
    if not rows:
        return []
    t = (
        pd.DataFrame(rows, columns=["words", "text", "i"])
        .groupby("words")
        .agg(text=("text", "first"), i=("i", "first"), n=("text", "size"))
    )
    t = t.sort_values("n", ascending=False, kind="stable").reset_index(drop=True)
    first = t.drop_duplicates("i")
    return pd.concat([first, t.drop(first.index)]).text.tolist()[:MOST]


def main():
    d, _ = import_module("02_read_with_program").everyone()
    q = pd.read_parquet(ADDRESSES / "key_years.pq")
    q = q[q.a.isin(d.a)]
    use = pd.concat([d[d.route == "A"]] + [d[d.route == k].sample(600, random_state=5) for k in "OD"])
    country = pd.read_parquet(people("institutions"), columns=["i", "cc"]).set_index("i").cc.to_dict()
    home = dict(zip(use.a, use.orig))
    text = {}
    for (a, when), g in q[q.when.isin(["old", "L"]) & q.a.isin(use.a)].groupby(["a", "when"]):
        text[a, when] = pick(g, home[a], country)
    use = use[[bool(text.get((a, "old"))) and bool(text.get((a, "L"))) for a in use.a]]
    rng = np.random.default_rng(20261228)
    use = pd.concat([use[use.route == "A"]] + [use[use.route == k].head(200) for k in "OD"])
    use = use.sample(frac=1, random_state=9).reset_index(drop=True)
    use["case"], use["batch"], use["repeat"] = rng.permutation(np.arange(1000, 1000 + len(use))), np.arange(len(use)) % BATCHES, 0
    again = use.sample(min(210, len(use) // 3), random_state=10).copy()
    again["case"], again["repeat"] = rng.permutation(np.arange(6000, 6000 + len(again))), 1
    again["batch"] = (again.batch + 1 + rng.integers(0, BATCHES - 1, len(again))) % BATCHES
    cases = pd.concat([use, again]).sample(frac=1, random_state=12)
    cases[["case", "batch", "repeat", "a", "route", "h0"]].to_csv(ADDRESSES / "cases_key.csv", index=False)
    (ADDRESSES / "cases").mkdir(exist_ok=True)
    for k, g in cases.groupby("batch"):
        side = lambda a, when: "\n".join("  - " + s for s in text[a, when])
        blocks = ["CASE %04d\n before:\n%s\n after:\n%s\n" % (c, side(a, "old"), side(a, "L")) for c, a in zip(g.case, g.a)]
        (ADDRESSES / "cases" / f"batch_{k}.txt").write_text("\n".join(blocks), encoding="utf-8")
        print("batch", k, "cases", len(g))


if __name__ == "__main__":
    main()
