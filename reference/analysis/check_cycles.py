"""Independent check of the exchange support using directed cycles.

An allowed permutation is a union of cycles. The diagonal is always allowed.
A nonzero sum of edge gains along a cycle is necessary and sufficient for a
change in the total number local. This check avoids the optimization routine
and never estimates a probability.
"""
from __future__ import annotations
import os
import sys
import argparse
from itertools import permutations
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def cycle_check(allowed, local):
    n = len(allowed)
    assert allowed.shape == local.shape and allowed.diagonal().all()
    reach = allowed.copy()
    for k in range(n):
        reach |= reach[:, k:k+1] & reach[k:k+1, :]
    feasible = allowed & reach.T
    gain = local.astype(int) - local.diagonal().astype(int)[:,None]
    people = (feasible & (gain!=0)).any(axis=1)
    # Each feasible component is strongly connected. A consistent potential
    # implies a zero sum along every cycle by cancellation.
    potential = {}
    for i in range(n):
        if i in potential:
            continue
        potential[i] = 0
        active = [i]
        while active:
            a = active.pop()
            for b in np.flatnonzero(feasible[a]):
                value = potential[a] + gain[a,b]
                if b not in potential:
                    potential[b] = value
                    active.append(b)
                elif potential[b] != value:
                    return people, True
    return people, False


def toy():
    rng = np.random.default_rng(824761)
    iterations = 0
    for n in range(2,8):
        rows = np.arange(n)
        possible = np.array(list(permutations(rows)))
        for _ in range(30):
            a = rng.random((n,n)) < rng.uniform(.15,.95)
            np.fill_diagonal(a, True)
            y = rng.random((n,n)) < .38
            p, varies = cycle_check(a, y)
            perms = possible[np.all(a[rows,possible],axis=1)]
            result = y[rows,perms]
            assert np.array_equal(p,(result!=y.diagonal()[None,:]).any(axis=0))
            assert varies == (np.ptp(result.sum(axis=1))>0)
            iterations += 1
    print("Validated cycle criteria on", iterations, "enumerated examples.")


def check(w):
    if w.is_relative_to(ROOT) or not (w/"estimates.ok").is_file():
        raise SystemExit("Choose a private work directory after the estimates stage.")
    os.environ.update(T=str(w),S=str(w),R=str(w),P=str(w),NUMBA_CACHE_DIR=str(w/"numba"))
    sys.path.insert(0,str(ROOT/"analysis/topics"))
    from stats24 import Study, scheme
    obj = Study("main")
    d = obj.d
    keep = d[(~d.identifier)&(~d.linked)&(d.papers>0)]
    fine = scheme["Fb"]
    keep = keep[keep.groupby(fine).a.transform("size")>=2]
    assert len(keep)==3532
    rows=[]
    for _,g in keep.groupby(scheme["Fh"],sort=True):
        pair = obj.pair(g.index.values,"identifier")
        local = pair[4]
        allowed = obj.allowed(pair,"bar",True)
        coarse,_ = cycle_check(allowed,local)
        vr = total = 0
        for group in g.groupby(["number_band","size_band"]).indices.values():
            ix = np.ix_(group,group)
            varied, changed = cycle_check(allowed[ix],local[ix])
            assert np.all(~varied|coarse[group])
            vr += int(varied.sum())
            total += len(group) if changed else 0
        rows.append([len(g),int(coarse.sum()),vr,total])
    prior = pd.read_csv(w/"private/cells_main.csv")
    np.testing.assert_array_equal(prior[["n","coarse_v","real_v","agg_change_n"]].values,np.asarray(rows))
    print("Checked all", len(rows), "pre-split cells and their supply subgroups.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    os.umask(0o077)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,help="If omitted, check only the synthetic examples.")
    args=p.parse_args()
    toy()
    if args.work is not None:
        check(args.work.resolve())
