"""Check article results against the released aggregate tables. Standard library only."""

from pathlib import Path
import csv, hashlib, json, math, shutil, subprocess, sys, tempfile

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "reference"
P = ROOT / "paper"


def run(s, *argv):
    subprocess.run([sys.executable, "-B", str(s), *map(str, argv)], cwd=ROOT, check=True)


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def row(file, **key):
    rows = [
        v
        for v in read(P / "tables" / (file + ".csv"))
        if all(v[k] == str(x) for k, x in key.items())
    ]
    assert len(rows) == 1, (file, key)
    return rows[0]


def same(x, y):
    if x == y or (x in ["", None] and y in ["", None]):
        return
    assert math.isclose(float(x), float(y), abs_tol=2e-8, rel_tol=1e-9), (x, y)


def sig(p):
    return "*" * sum(float(p) < c for c in [0.05, 0.01, 0.001]) if p not in ["", None] else ""


def verify():
    note = (ROOT / "extension/docs/plan.md").read_bytes()
    assert (
        hashlib.sha256(note).hexdigest()
        == "feed6a17e51b1cc7698f271359248834c3113a29cbbf015d402a58d6a43de2e1"
    )
    book = json.loads((P / "workbook/data.json").read_text())
    values = 0
    for name, expected in {**book["figs"], **book["notes31"]}.items():
        f = name.replace(" ", "_") + ".csv"
        source = P / "figure_data" / f
        with source.open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.reader(stream))
        assert len(rows) == len(expected), (name, len(rows), len(expected))
        for j, (record, tab) in enumerate(zip(rows, expected)):
            assert len(record) == len(tab), (name, j)
            for x, y in zip(record, tab):
                same(x, y)
            if j and tab[13] not in [None, ""]:
                q = tab[-2] if name in ("Fig 3", "Fig 4") else tab[13]
                assert (tab[14] or "") == sig(q), (name, j, q, tab[14])
        values += len(rows) - 1
    assert len(book["figs"]) == 15 and len(book["notes31"]) == 11 and values == 1273
    assert sum(len(v) - 1 for v in book["figs"].values()) == 695
    check_sources(book)
    check_routes(book)
    with tempfile.TemporaryDirectory() as temp:
        run(ROOT / "observability/notes/source_data.py", temp)
        for f in ["Fig_S11.csv", "N40_Checks.csv"]:
            assert read(Path(temp) / f) == read(P / "figure_data" / f)
    print(
        "Verified the 86 points in Supplementary Fig. 11 and the denominators and exchanges in Tables 79 and 80."
    )

    # Verify the step-down adjustment by evaluating each ordered envelope
    # directly, independently of the sorted running maximum in multiplicity.py.
    def envelope(ps, p):
        return min(1.0, max(q * sum(x >= q for x in ps) for q in ps if q <= p))

    tests = read(P / "figure_data/Multiplicity.csv")
    assert len(tests) == 39 and sum(v["Panel"][0] == "3" for v in tests) == 18
    # Audit the paired estimate, uncertainty and P against the saved cluster test.
    (paired,) = [
        x
        for x in read(REF / "current/aggregate/coverage_changes.csv")
        if x["pool"] == "main" and x["criterion"] == "3"
    ]
    full, equal, delta = [
        x for x in book["figs"]["Fig 3"] if x[0] == "3e" and x[13] not in ("", None)
    ]
    same(delta[5], equal[5] - full[5])
    for i, k in [(4, "n"), (5, "value"), (6, "lo"), (7, "hi"), (13, "p")]:
        same(delta[i], paired[k])
    assert delta[10] == "coverage_changes.csv" and delta[2] == "Equal minus all"
    allraw = [float(v["Raw P"]) for v in tests]
    for rec, excel in zip(tests, book["holm"][1:], strict=True):
        for k, z in zip(rec.values(), excel, strict=True):
            same(k, z)
        subset = [float(x["Raw P"]) for x in tests if x["Panel"][0] == rec["Panel"][0]]
        aligned = book["figs"]["Fig " + rec["Panel"][0]][int(rec["Worksheet row"]) - 1]
        assert aligned[0] == rec["Panel"]
        same(rec["People"], aligned[4])
        same(rec["Estimate"], aligned[5])
        p = float(rec["Raw P"])
        assert abs(p - float(aligned[13])) < 1.0e-14
        for ps, label, i in [(subset, "Holm within", -2), (allraw, "Holm across 39", -1)]:
            h = envelope(ps, p)
            assert abs(h - float(rec[label])) < 1.0e-13 and abs(h - float(aligned[i])) < 1.0e-13
        assert sig(rec["Holm within"]) == rec["Figure stars"] == aligned[14]
    with tempfile.TemporaryDirectory() as td:
        for f in ("Fig_3.csv", "Fig_4.csv"):
            shutil.copyfile(P / "figure_data" / f, Path(td) / f)
        run(P / "multiplicity.py", td)
        assert read(Path(td) / "Multiplicity.csv") == tests
    print(
        "Verified 18 regional and 21 prediction tests, the combined family and Supplementary Note 39."
    )
    for rec in read(P / "New_estimates.csv"):
        key = dict(v.split("=", 1) for v in rec["Selection"].split(", "))
        r = row(Path(rec["Source"]).stem, **key)
        for name, key0 in [
            ("Estimate", "value"),
            ("Lower", "lo"),
            ("Upper", "hi"),
            ("P (two-sided)", "p"),
        ]:
            same(rec[name], r[key0])
        if rec["Source"] == "conditional_route_contrast.csv":
            same(
                rec["People"],
                sum(
                    int(row("conditional_effects", route=route, weighting="people", **key)["n"])
                    for route in ("Au", "Du")
                ),
            )
        else:
            same(rec["People"], r["n"] if "n" in r else int(r["early_n"]) + int(r["later_n"]))
        assert rec["Stars"] == sig(r["p"])
        if rec["P (Holm)"]:
            same(rec["P (Holm)"], r["p_holm"])

    def stage(key):
        return row("nested_stage", mode="pre", spec="main", group="all", stage=key)

    for key in ["base", "extended", "value"]:
        same(
            float(stage("home")[key]) + float(stage("other_region_weighted")[key]),
            stage("region")[key],
        )
        same(float(stage("region")[key]) + float(stage("organization")[key]), stage("joint")[key])

    def contrast(scale):
        return row(
            "nested_contrast",
            mode="pre",
            spec="main",
            group="all",
            left="organization",
            right="region",
            scale=scale,
        )

    for t in ["region", "organization", "joint", "home", "other_region_weighted"]:
        y = stage(t)
        gain = float(y["base"]) - float(y["extended"])
        same(gain * 1000, y["value"])
        same(100 * gain / float(y["base"]), y["relative_pct"])
    for key, scale in [("value", "per1000"), ("relative_pct", "relative_pct")]:
        same(
            float(stage("organization")[key]) - float(stage("region")[key]),
            contrast(scale)["value"],
        )
    for i, denom in [("located", "reference"), ("per_departure", "main")]:

        def route(o):
            return float(row("four_endpoints", sample=i, pool=denom, outcome=o)["value"])

        same(route("A") + route("O"), route("local"))
    total = row("nested_dispersion", mode="pre", stage="org_minus_reg")
    assert (int(total["n"]), int(total["countries"]), int(total["countries_positive"])) == (
        3041,
        25,
        21,
    )
    same(total["mean"], contrast("per1000")["value"])
    detail = read(P / "tables/nested_by_country.csv")
    assert all(int(t["n"]) >= 10 for t in detail)
    release = [r for r in detail if r["mode"] == "pre" and r["stage"] == "org_minus_reg"]
    assert len(release) == 20 and sum(int(r["n"]) for r in release) == 3018
    c = [r for r in release if int(r["n"]) >= 30]
    assert len(c) == 17 and [r["origin"] for r in c if float(r["mean_gain"]) <= 0] == ["AU"]
    f3 = read(P / "figure_data/Fig_3.csv")
    f4 = read(P / "figure_data/Fig_4.csv")
    for j in (0, 3):
        same(float(f3[j]["Estimate"]) - float(f3[j + 1]["Estimate"]), f3[j + 2]["Estimate"])
        same(float(f3[j]["Estimate"]) / float(f3[j + 1]["Estimate"]), f3[7 + j // 3]["Estimate"])
    same(float(f3[2]["Estimate"]) - float(f3[5]["Estimate"]), f3[6]["Estimate"])
    same(float(f3[7]["Estimate"]) / float(f3[8]["Estimate"]), f3[9]["Estimate"])
    assert float(f3[6]["Lower"]) > 0 and float(f3[9]["Upper"]) < 1
    assert [int(r["People"]) for r in f4[16:]] == [670, 290, 172, 2373, 961, 755, 3043]
    for j, route in enumerate(["Au", "Du"]):
        for i, rule in enumerate(["standard", "no_contact", "time"]):
            a = row(
                "conditional_effects",
                route=route,
                weighting="people",
                rule=rule,
                metric="log",
                comparison="true_over_peer",
            )
            v = f4[16 + 3 * j + i]
            x, y = [
                float(
                    row("conditional_performance", route=route, rule=rule, method=k)[
                        "negative_log_prob"
                    ]
                )
                for k in ("expected", "joint")
            ]
            same(1000 * (x - y), a["value"])
            for dest, base in [
                ("Estimate", "value"),
                ("Lower", "lo"),
                ("Upper", "hi"),
                ("P (two-sided)", "p"),
            ]:
                same(v[dest], a[base])
    same(float(f4[16]["Estimate"]) - float(f4[19]["Estimate"]), f4[22]["Estimate"])
    assert abs(float(f4[19]["Estimate"]) - float(f4[10]["Estimate"])) > 0.000001
    plotted = read(P / "figure_data/Fig_S10.csv")
    for x, y in zip(sorted(c, key=lambda r: -int(r["n"])), plotted, strict=True):
        assert x["origin"] == y["Group or specification"]
        same(x["mean_gain"], y["Estimate"])
        same(x["n"], y["People"])
    for group, n in [("dom", 4), ("period", 3)]:
        rr = [
            v
            for v in read(P / "tables/nested_subgroups.csv")
            if v["stage"] == "org_minus_reg" and v["group"] == group
        ]
        assert len(rr) == n and all(float(z["value"]) > 0 for z in rr)
        assert sum(int(z["n"]) for z in rr) == 3041
    for cohort, counts in [("main", [670, 2371]), ("later", [172, 755])]:
        assert [
            int(row("spatial_support", mode="pre", pool=cohort, route=route)["n"])
            for route in ("Au", "Du")
        ] == counts
    ledger = read(P / "New_estimates.csv")
    assert len(ledger) == 132 and {int(r["SI table"]) for r in ledger} == set(range(63, 74))
    print(
        "Verified",
        values,
        "Source Data rows across 26 sheets and 132 estimates in Supplementary Tables 63 to 73.",
    )
    print(
        "Verified the shared sample (3,041), the separate route models (3,043) and the 17-country plot."
    )


def check_sources(book):
    """All named figure and note inputs must resolve to the checked-in data."""
    sources = {}
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if not name.endswith(".csv") or name.startswith(
            ("paper/figure_data/", "reference/current/legacy_panels/")
        ):
            continue
        sources.setdefault(Path(name).name, set()).add(digest)
    references = set()
    illustration = 0
    for key, sheet in {**book["figs"], **book["notes31"]}.items():
        col = sheet[0].index("Aggregate source")
        for r in sheet[1:]:
            name = r[col]
            if name == "Illustration":
                assert key == "Fig S7" and r[0] == "S7a" and r[3] == "Example"
                illustration += 1
                continue
            assert name in sources and len(sources[name]) == 1, (key, name)
            references.add(name)
    assert illustration == 16
    print(
        f"Resolved {len(references)} aggregate sources for the 26 figure and comparison sheets. The 16 cells in S7a form an illustration."
    )


def check_routes(book):
    """Resolve people, denominators, exchange rules and the three planned comparisons."""
    results = ROOT / "results"
    sample = {
        r["id"]: float(r["value"])
        for r in read(results / "sample_numbers.csv")
        if r["unit"] == "people"
    }
    main = row("base_flow", pool="main")
    f1 = read(P / "figure_data/Fig_1.csv")
    counts = [int(float(z["Estimate"])) for z in f1 if z["Panel"] == "1a"]
    assert counts == [int(main[k]) for k in "OAD"] == [4060, 1798, 4737]
    assert sum(counts) == int(main["resolved"]) == 10595
    assert sample["movers.main"] == 83957 and sample["returned"] == 18666
    assert sample["movers.known_region"] == int(main["departures"]) == 62959
    observed = 100 * counts[0] / sum(counts[:2])
    assert round(observed, 1) == 69.3
    for rule in ("identifier", "group", "site"):
        ref = {r["id"]: r for r in read(results / "routes_and_excess.csv") if r["rule"] == rule}
        for r in f1:
            if r["Rule"].lower() != rule:
                continue
            label = r["Record or column"].split(" / ")[0]
            if label in ref:
                src = ref[label]
                same(r["Estimate"], src["events" if r["Unit"] == "people" else "value"])
        if rule == "identifier":
            same(
                float(ref["excess.S.main"]["value"]),
                float(ref["excess.O.main"]["value"]) + float(ref["excess.A.main"]["value"]),
            )
            share = (
                100 * float(ref["excess.O.main"]["value"]) / float(ref["excess.S.main"]["value"])
            )
            assert round(share, 1) == 89.9
    years = {
        int(k["year"]): k for k in read(results / "yearly_rates.csv") if k["rule"] == "identifier"
    }
    assert set(years) == set(range(2, 11))
    remaining = sample["movers.main"]
    for yr, k in sorted(years.items()):
        assert remaining == int(k["at_risk"]) and sum(int(k[r]) for r in "OAD") == int(k["placed"])
        remaining -= int(k["returned"])
    assert sample["movers.main"] - remaining == sample["returned"]
    assert sum(int(q["placed"]) for q in years.values()) == sum(counts)
    p2 = [r for r in read(P / "figure_data/Fig_2.csv") if r["Panel"] == "2a"]
    assert len(p2) == 36
    for r in p2:
        src = years[int(r["Group or specification"].split()[-1])]
        typ = r["Record or column"]
        num = (
            (int(src["returned"]) - int(src["placed"]))
            if typ == "returned minus placed"
            else int(src[typ[-1]])
        )
        same(r["People"], src["at_risk"])
        same(r["Estimate"], 1000 * num / int(src["at_risk"]))
    # Primary tests are a different family from the 39 exploratory comparisons.
    prim = {(q["id"], q["rule"]): q for q in read(results / "main_comparisons.csv")}
    assert len(book["primary"]) == 9 and len(book["adjusted"]) == 3
    for key, rule, n, est, lo, hi, p, stars in book["primary"]:
        r = prim[(key[:2] + ".main", rule.lower())]
        for col, v in zip(["n", "value", "lo", "hi", "p"], [n, est, lo, hi, p], strict=True):
            same(r[col], v)
        assert stars == sig(p)
    for r in read(P / "figure_data/T1_Exchange.csv"):
        q = prim[(r["Record or column"], r["Rule"].lower())]
        same(q["value"], r["Estimate"])
        same(q["n"], r["People"])
    tests = read(results / "corrected_p_values.csv")
    for r, b in zip(tests, book["adjusted"], strict=True):
        assert r["comparison"] == b[0][:2]
        for j, k in enumerate(["identifier", "group", "site", "largest", "holm"], 1):
            same(r[k], b[j])
        raw = [float(r[k]) for k in ("identifier", "group", "site")]
        same(max(raw), r["largest"])
        v = [float(a["largest"]) for a in tests]
        same(max(u * sum(w >= u for w in v) for u in v if u <= max(raw)), r["holm"])
        assert sig(r["holm"]) == b[-1]
    # Changing the denominator cannot change the implied excess count.
    bridge = read(ROOT / "observability/results/scale_bridge.csv")
    assert len(bridge) == 18
    for level in ("dom", "field"):
        for rule in ("identifier", "group", "site"):
            block = {r["benchmark"]: r for r in bridge if r["cell"] == level and r["rule"] == rule}
            for r in block.values():
                same(float(r["observed_pct"]) - float(r["expected_pct"]), r["excess_pp"])
                same(float(r["excess_pp"]) * int(r["n"]) / 100, r["equivalent_n"])
            a = block["all routes exchanged"]
            b = block["former returns fixed"]
            c = block["eligible outside former"]
            same(a["observed_n"], b["observed_n"])
            same(b["equivalent_n"], c["equivalent_n"])
            if level == "field":
                same(c["n"], prim[("C1.main", rule)]["n"])
                same(c["excess_pp"], prim[("C1.main", rule)]["value"])
            else:
                ex = next(
                    r
                    for r in read(results / "routes_and_excess.csv")
                    if r["rule"] == rule and r["id"] == "excess.A.main"
                )
                same(a["excess_pp"], ex["value"])
    clean = {r["group"]: r for r in read(results / "clean_break_counts.csv")}
    screens = {r["group"]: r for r in read(ROOT / "observability/results/corroboration_counts.csv")}
    for k in ["n", "O", "A", "D", "early", "later"]:
        same(clean["clean2=1"][k], screens["no_listing"][k])
        assert int(screens["no_listing"][k]) == sum(
            int(screens[z][k])
            for z in ("no_postbaseline_year", "no_corroboration", "unknown_country", "at_least_one")
        )
    print(
        "Verified Fig. 1, annual risk sets in Fig. 2, Table 1 and the two exchange denominators in Supplementary Table 80."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify()
