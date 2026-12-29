"""Invented scientists in the file layout of the study, so that the analysis can be tried without the data.

Everything is drawn at random; no record comes from a real person. Twelve countries with eight regions each, two of
them research hubs. Built in:
  return to a former institution    42% after 2-5 years, 28% after 6-10 years
  the others                        10% (hubs: 18%) go to the former region on purpose, the rest to any region
Writes the private files that prepare/ makes from the source data (WORK/people, WORK/compact, WORK/codes.json).
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import ORIGINS, PEOPLE, WORK

rng = np.random.default_rng(2026)
MOVERS, HISTORIES = 9000, 1500
COUNTRIES, HOSTS, REGIONS = ORIGINS[:12], ["GB", "SG", "HK"], 8
FIELDS = {11: 1, 13: 1, 17: 3, 22: 3, 27: 4, 33: 2}  # field: domain


def save(name, t, folder=PEOPLE):
    path = folder / (name + ".pq")
    path.parent.mkdir(parents=True, exist_ok=True)
    t.to_parquet(path, index=False)


# ---------- institutions ----------
code = {c: n + 1 for n, c in enumerate(COUNTRIES + HOSTS)}
region_code, e = {}, []
for c in COUNTRIES:
    centre = rng.uniform((-60, -30), (60, 55))
    for r in range(REGIONS):
        number = region_code[f"{c}.{r + 1:02d}"] = len(region_code) + 1
        middle = centre + rng.uniform(-6, 6, 2)
        for k in range(12 if r < 2 else 5):
            lon, lat = middle + rng.normal(0, 0.3, 2)
            e.append(dict(cc=c, rprimary=number, hub=int(r < 2), k=k, lon=lon, lat=lat))
e = pd.DataFrame(e)
e.insert(0, "i", 1000 + np.arange(len(e)))
first = e.groupby("rprimary").i.transform("first")
e["family"] = np.where(e.k == 1, first, e.i) - 1000  # the first two institutions of a region form a group
twin = e.k == 3  # the fourth stands at the same place as the third
e.loc[twin, ["lon", "lat"]] = e.loc[e.k == 2, ["lon", "lat"]].to_numpy()
e["name"], e["city"], e["kind"], e["ror"] = "Institution " + e.i.astype(str), "City " + e.rprimary.astype(str), "education", None
save("institutions", e[["i", "cc", "name", "kind", "city", "ror", "rprimary", "family", "lon", "lat"]])
in_region = {r: g.to_numpy() for r, g in e.groupby("rprimary").i}
hub = e.groupby("rprimary").hub.first()
abroad = {c: 900000 + 10 * n for n, c in enumerate(HOSTS)}  # five institutions in every host country
place = pd.concat(
    [pd.DataFrame(dict(i=e.i, cid=e.cc.map(code))), pd.DataFrame([dict(i=abroad[c] + k, cid=code[c]) for c in HOSTS for k in range(5)])]
)
save("institution_region", place, WORK / "compact")
(WORK / "codes.json").write_text(json.dumps(dict(country=code, region=region_code)))
years = np.arange(1993, 2019)
size = rng.lognormal(np.where(e.hub == 1, 1.6, 1.1), 0.9)
row, y = np.repeat(np.arange(len(e)), len(years)), np.tile(years, len(e))
save("institution_size", pd.DataFrame(dict(row=row, y=y, authors=size[row] * rng.uniform(0.7, 1.3, len(row)))))


# ---------- people ----------
def draw_institution(region, barred=()):
    return rng.choice([i for i in in_region[region] if i not in barred])


def draw_region(country):
    use = e[e.cc == country].rprimary.to_numpy()  # as likely as its number of institutions
    return rng.choice(use)


people, confirmed, listed = [], [], []
for a in range(1, MOVERS + 1):
    c = COUNTRIES[rng.choice(12, p=np.arange(12, 0, -1) / 78)]
    host, B = rng.choice(HOSTS), int(rng.integers(1998, 2020))
    p0 = draw_region(c)
    old = [draw_institution(p0)] + ([draw_institution(p0)] if rng.random() < 0.3 else [])
    k = int(rng.choice(np.arange(2, 11), p=np.arange(9, 0, -1) / 45)) if rng.random() < 0.5 else None
    if k and (B + k > 2024 or (B > 2014 and k > 5)):
        k = None
    p1 = new = None
    if k:
        if rng.random() < (0.42 if k <= 5 else 0.28):
            p1, new = p0, old[0]
        else:
            p1 = p0 if rng.random() < 0.10 + 0.08 * hub[p0] else draw_region(c)
            new = draw_institution(p1, old)
    field = int(rng.choice(list(FIELDS)))
    known = [p if rng.random() > 0.06 else 0 for p in (p0, p1 or 0)]  # some regions cannot be told
    m = dict(a=a, a0=code[c], orig=c, host=host, B=B, firstH=B - 1, prevA=B - 3, lastA=B - 2, p0=known[0])
    m.update(h0=int(hub[p0]) if known[0] else 0, J=REGIONS, period=int(B >= 2005) + int(B >= 2012), dom=FIELDS[field], field=field)
    people.append(dict(m, age=int(rng.integers(3, 25)), k=k, p1=known[1], old=old, new=new))
    end = B + k if k else min(B + 3, 2025)
    confirmed += [(a, y, code[c], known[0]) for y in (B - 3, B - 2)]
    confirmed += [(a, y, code[host], 0) for y in range(B - 1, end - 1 if k else end)]
    listed += [(a, B - 3, old[0])] + [(a, B - 2, i) for i in old]
    listed += [(a, y, abroad[host] + a % 5) for y in range(B - 1, end - 1 if k else end)]
    if k:
        confirmed += [(a, y, code[c], known[1]) for y in (end - 1, end)]
        listed += [(a, y, new) for y in (end - 1, end)]
        if rng.random() < 0.4 and k > 3:
            listed.append((a, end - 2, new))  # first paper from the new place while still abroad
b = pd.DataFrame(people)
save("movers", b.drop(columns=["k", "p1", "old", "new"]).astype(dict(p0="int16", h0="int8")))
save("confirmed_years", pd.DataFrame(confirmed, columns=["a", "y", "c", "r"]))
save("institution_years", pd.DataFrame(listed, columns=["a", "y", "i"]).drop_duplicates())
known = b[b.p0 > 0].reset_index(drop=True)
save("person_index", pd.DataFrame(dict(index0=known.index, a=known.a, firstH=known.firstH)))

# ---------- papers of the people who came back ----------
papers, authors, links = [], [], set()
wid = 0
colleague = lambda region: int(10**6 + 100 * region + rng.integers(40))
seat = {}  # institution of every colleague
for index0, p in known[known.k.notna() & (known.p1 > 0)].iterrows():
    L = int(p.B + p.k)
    earlier = [colleague(p.p0) for _ in range(4)]
    again = 0.5 if p.new in p.old else 0.3 if p.p1 == p.p0 else 0.1  # share of papers with an earlier colleague
    stays = rng.random() < 0.88  # the others publish from the host country again after the year of return
    for y in range(p.lastA - 3, min(L + 5, 2024) + 1):
        for _ in range(rng.integers(1, 3)):
            wid += 1
            home = y <= p.lastA or L - 1 <= y <= (2024 if stays else L)
            region = p.p0 if y <= p.lastA else p.p1 if home else 0
            own = p.old[0] if y <= p.lastA else p.new if home else abroad[p.host] + p.a % 5
            others = {rng.choice(earlier)} if y <= p.lastA or rng.random() < again else set()
            others |= {colleague(region) if region else int(2 * 10**6 + rng.integers(500)) for _ in range(rng.integers(1, 4))}
            row = dict(index0=index0, a=p.a, wid=wid, y=y, t=y - L, team=len(others) + 1, home=home, c=code[p.orig if home else p.host])
            papers.append(dict(row, r=region, f=p.field, type=1))
            authors.append((wid, p.a, region, own))
            for j in others:
                r = (j - 10**6) // 100 if j < 2 * 10**6 else 0
                i = seat.setdefault(j, draw_institution(r) if r else abroad["GB"])
                authors.append((wid, j, r, i))
                if y <= p.lastA:
                    links.add((p.a, i, False))
    links |= {(p.a, i, True) for i in p.old}
w = pd.DataFrame(papers)
s = pd.DataFrame(authors, columns=["wid", "j", "r", "i"])
save("papers", w[["index0", "a", "wid", "y", "t", "team", "home"]])
save("paper_list", w[["a", "wid", "y", "f", "team", "type", "c", "r"]])
save("0000", s, PEOPLE / "paper_authors")
t = w[["index0", "a", "wid", "y", "t", "team"]].merge(s, on="wid")
save("coauthors", t[t.a != t.j].rename(columns={"r": "reg"})[["index0", "wid", "y", "t", "team", "j", "reg"]])
save("links_before", pd.DataFrame(sorted(links), columns=["a", "i", "own"]))

# ---------- job histories of other people: a job at home, a job abroad, a job at home ----------
jobs = []
for person in range(HISTORIES):
    c = COUNTRIES[rng.integers(12)]
    region, left, k = draw_region(c), int(rng.integers(1997, 2014)), int(rng.integers(2, 11))
    j0 = draw_institution(region)
    j1 = j0 if rng.random() < (0.40 if k <= 5 else 0.27) else draw_institution(region if rng.random() < 0.2 else draw_region(c))
    for j, cc, b0, b1 in ((j0 - 1000, c, left - 4, left), (-1, rng.choice(HOSTS), left, left + k), (j1 - 1000, c, left + k, 0)):
        jobs.append((person, j, "id" if j >= 0 else "none", cc, b0, 9, b1, 8 if b1 else 0, "faculty", False))
save("job_histories", pd.DataFrame(jobs, columns="person j mode cc b u e v role client".split()))
print("invented people", len(b), "returned", int(b.k.notna().sum()), "papers", len(w), "job histories", HISTORIES)
