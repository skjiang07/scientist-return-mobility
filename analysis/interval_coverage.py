"""How often does the interval of the wild cluster bootstrap contain the true value? -> results/interval_coverage.csv

Simulation with the real number and weights of the countries in the three main comparisons, for four assumptions about
the noise. For comparison: the interval from the normal distribution. The script first repeats the three comparisons of
main_comparisons.py to get these weights.
"""

import common
import main_comparisons
from common import *

DATASETS = int(os.environ.get("RETURN_DATASETS", 4000))
rng = np.random.default_rng(20261228)
signs = rng.integers(0, 2, (1999, 30)) * 2.0 - 1
DESIGNS = {  # share of the noise within and between countries, heavy tails
    "noise inside systems": (1, 0, False),
    "half and half": (0.5**0.5, 0.5**0.5, False),
    "differences between systems": (0, 1, False),
    "half and half, heavy tails": (0.5**0.5, 0.5**0.5, True),
}


def coverage(D, theta, se, inside, between, heavy):
    G, T = len(D), D.sum()
    s2, tau = se**2 * T, se * T / np.sqrt((D**2).sum())
    w = signs[:, :G]
    wild = normal = 0
    for _ in range(DATASETS):
        z = rng.standard_t(4, G) / 2**0.5 if heavy else rng.normal(size=G)
        n = theta * D + inside * rng.normal(size=G) * np.sqrt(D * s2) + between * tau * D * z
        u = n - theta * D
        t = abs(u.sum()) / np.sqrt(((n - n.sum() / T * D) ** 2).sum())
        q = w @ u
        d = q / T
        v = (u**2).sum() - 2 * d * (w @ (u * D)) + d * d * (D**2).sum()
        wild += np.mean(np.abs(q) / np.sqrt(np.maximum(v, 1e-30)) >= t * (1 - 1e-9)) >= 0.05
        normal += t < 1.96
    return 100 * wild / DATASETS, 100 * normal / DATASETS


if __name__ == "__main__":
    RESULTS.mkdir(parents=True, exist_ok=True)
    # collect the estimates of the three comparisons without intervals
    found = {}

    def keep(id, quantity, sample, rule, stat=None, *more, **other):
        found[id, rule] = stat
        common.rows.append({})

    main_comparisons.add, main_comparisons.save = keep, lambda name: None
    main_comparisons.Stat.ci = lambda *a, **k: (0.0, 0.0)
    main_comparisons.ALL_SAMPLES = ("main",)
    main_comparisons.main()
    out = []
    for id in ("C1.main", "C2.main", "C3.main"):
        for rule in THREE:
            stat = found[id, rule]
            D = np.abs(stat.D)
            for name, design in DESIGNS.items():
                wild, normal = coverage(D, stat.theta, stat.se(), *design)
                out.append(dict(comparison=id[:2], rule=rule, systems=stat.G, effective_systems=round(stat.effective(), 1), design=name))
                out[-1].update(datasets=DATASETS, coverage_wild=wild, coverage_normal=normal)
    pd.DataFrame(out).to_csv(RESULTS / "interval_coverage.csv", index=False)
    print(pd.DataFrame(out).groupby("design")[["coverage_wild", "coverage_normal"]].agg(["min", "max"]))
