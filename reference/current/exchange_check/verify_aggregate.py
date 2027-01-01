"""Recheck all reported primary comparisons using only the supplied aggregates (standard library).
This checks pooled estimates, simulated tails, delete-one-country and enumerated sign tests.
It does not reconstruct people, read worksheets, or run the original constrained assignment solver.
"""

import csv, itertools, math, statistics, hashlib
from pathlib import Path

BASE = Path(__file__).resolve().parent


def data(name):
    with (BASE / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def close(x, y, atol=0.0000001):
    assert abs(float(x) - float(y)) < atol, (x, y)


def avg(vals):
    return sum(vals) / len(vals)


def qtile(x, p):
    v = sorted(x)
    f = (len(v) - 1) * p
    i = int(f)
    return v[i] + (f - i) * (v[i + 1] - v[i])


def exact_sign(x, share):
    # Include denominators in countries whose country score is zero. Use sign symmetry for two tails.
    k = [i for i, v in enumerate(x) if abs(v) > 1e-11]
    ss = sum(y * y for y in x)
    s2 = sum(y * y for y in share)

    def statistic(u, v):
        return abs(u) / math.sqrt(max(1e-32, ss - 2 * u * v + u * u * s2))

    observed = statistic(sum(x), sum(y * w for y, w in zip(x, share)))
    count = 0
    for signs in itertools.product((-1, 1), repeat=len(k) - 1):
        a = [x[i] * y for i, y in zip(k, (1,) + signs)]
        count += statistic(sum(a), sum(xj * share[i] for xj, i in zip(a, k))) >= observed * (
            1 - 1.0e-6
        )
    return count / (2 ** (len(k) - 1))


def verify():
    totals = 0
    for record in data("01_exchanges/estimates.csv"):
        if record["sample"] != "all":
            continue
        key = "_".join(record[k] for k in ("pool", "shuffle", "draws"))
        dm = "../aggregate/draws_" + key + ".csv"
        vals = [float(d["artificial_excess_pp"]) for d in data(dm)]
        assert len(vals) == int(record["draws"])
        close(avg(vals), record["art"])
        close(qtile(vals, 0.025), record["draw_p025"])
        close(qtile(vals, 0.975), record["draw_p975"])
        close(statistics.stdev(vals) / math.sqrt(len(vals)), record["mean_MCSE"])
        real = float(record["actual"])
        coarse = float(record["coarse"])
        obs = float(record["obs"])
        close(real - avg(vals), record["delta"])
        close(obs - real, record["expected_real"])
        close(sum(v <= real + 1e-8 for v in vals), record["n_left"])
        close(coarse - real, float(record["loss_fixed_real"]) + float(record["loss_retained_real"]))
        close(
            coarse - avg(vals), float(record["loss_fixed_art"]) + float(record["loss_retained_art"])
        )
        ct = [g for g in data("01_exchanges/country_totals.csv") if g["key"] == key]
        assert sum(int(g["n"]) for g in ct) == int(record["N"])
        x = [float(g["contribution"]) for g in ct]
        w = [int(g["n"]) / int(record["N"]) for g in ct]
        close(sum(x), record["delta"])
        delete = [(sum(x) - a) / (1 - b) for a, b in zip(x, w)]
        close(min(delete), record["loo_min"])
        close(max(delete), record["loo_max"])
        close(exact_sign(x, w), record["exact_p"])
        totals += 1
        print(
            "%-29s N=%4s  real=%7.4f  mean=%7.4f  paired=%+8.4f  wild p=%7.5f  enumerated=%7.5f"
            % (
                key,
                record["N"],
                real,
                avg(vals),
                sum(x),
                float(record["wild_p"]),
                float(record["exact_p"]),
            )
        )
    assert totals == 12
    for name in ["opportunities", "home_regions", "other_regions", "paired_regions"]:
        for d in data("../aggregate/" + name + ".csv"):
            close(float(d["H"]) - float(d["U"]), d["value"], 0.00001)
    for d in data("../aggregate/return_associations.csv"):
        if d["specification"] == "balanced":
            close(float(d["raw_many"]) - float(d["raw_fewer"]), d["value"])
    print(
        "Verified 12 sets of partitions and all reported identities for the exposure and route tables."
    )


if __name__ == "__main__":
    verify()
