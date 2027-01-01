"""Sharp extrema for the observed local-return gap over permitted assignments.

This is a post hoc design check. It keeps the people, weights, profile-matching
rule and destination margins fixed. Extrema are not sampling intervals and
do not bound any causal effect. The algorithm never reads private assessments.
"""
from __future__ import annotations
from pathlib import Path
import os
import sys
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching

ROOT = Path(__file__).resolve().parent.parent


def optimum(allowed, local, maximize):
    # Maximizing matches is equivalent to minimizing nonmatches. Feasibility
    # of the observed allocation ensures a complete solution in both cases.
    cost = np.asarray(~local if maximize else local, dtype=np.int64)
    n = len(allowed)
    r,c = linear_sum_assignment(np.where(allowed, cost, n+1))
    assert len(r)==n and allowed[r,c].all()
    # Independent sparse solver. Forbidden edges are omitted completely.
    # Add one to all admissible costs to avoid storing explicit sparse zeros.
    i,j = min_weight_full_bipartite_matching(csr_matrix(allowed*(cost+1)))
    assert len(i)==n and allowed[i,j].all()
    assert int(local[r,c].sum()) == int(local[i,j].sum())

    # Certificate of optimality. A reassignment is a union of directed
    # cycles among holders of the chosen destinations. A strictly cheaper
    # assignment exists exactly when there is a negative-cost cycle.
    assert np.array_equal(r,np.arange(n))
    distance = np.where(allowed[:,c],cost[:,c]-cost[r,c][:,None],np.inf)
    for k in range(n):
        distance = np.minimum(distance, distance[:,k:k+1]+distance[k:k+1,:])
    assert (np.diag(distance)==0).all()
    return int(local[r,c].sum())


def run(work: Path):
    if not __debug__ or work.is_relative_to(ROOT) or not (work/"profiles.ok").is_file():
        raise SystemExit("Run the profiles stage and leave assertions enabled.")
    os.umask(0o077)
    os.environ.update(S=str(work),T=str(work),P=str(work),R=str(work),
                      NUMBA_CACHE_DIR=str(work/"numba"))
    sys.path.insert(0,str(ROOT/"analysis/topics"))
    from stats24 import Study, scheme
    study = Study("main")
    d = study.d
    eligible = d[(~d.identifier)&(~d.linked)&(d.papers>0)]
    x = eligible[eligible.groupby(scheme["Fb"]).a.transform("size")>=2]
    assert len(x)==3532
    results=[]
    ref=pd.read_csv(ROOT/"current/aggregate/direct_gap.csv")
    # Always restrict to the original 3,532 first. Balancing only reweights
    # whole field and hub cells. The contrast does not couple their allocations.
    for label,scope in [("field","field"),("domain","dom")]:
        keys=["orig","period",scope]
        freq=x.groupby(keys+["h0"]).a.size().unstack().dropna()
        mass=freq.min(axis=1)
        standard=ref.query("groups==@label and pool=='main'").set_index("stat")
        assert len(mass)==standard.loc["obs","strata"]
        for spec,expected in [("Fh","expected_hub"),("Fb","expected_supply")]:
            acc={h:np.zeros(4) for h in [1,0]}
            n=0
            for _,g in x.groupby(scheme[spec],sort=True):
                assert (g[keys].nunique()==1).all()
                key=tuple(g.iloc[0][keys])
                if key not in mass.index:
                    continue
                n+=len(g)
                h=int(g.iloc[0].h0)
                weight=mass[key]/freq.loc[key,h]/mass.sum()
                pair=study.pair(g.index.values,"identifier")
                local=pair[4].astype(bool)
                allowed=study.allowed(pair,"bar",True)
                assert np.all(allowed.diagonal())
                lo=optimum(allowed,local,False)
                hi=optimum(allowed,local,True)
                obs=int(np.trace(local))
                assert lo<=obs<=hi
                acc[h]+=weight*100*np.array([len(g),lo,obs,hi])
            H,U=acc[1],acc[0]
            assert n==standard.loc["obs","N"]
            np.testing.assert_allclose([H[0],U[0],H[2],U[2]],
                [100,100,standard.loc["obs","H"],standard.loc["obs","U"]])
            row=standard.loc[expected]
            assert H[1]<=row.H<=H[3] and U[1]<=row.U<=U[3]
            results.append(dict(balance=label,rule=spec,n=n,strata=len(mass),
                mass_per_arm=int(mass.sum()),min_hub_pct=H[1],max_hub_pct=H[3],
                min_other_pct=U[1],max_other_pct=U[3],
                min_gap_pp=H[1]-U[3],expected_gap_pp=row.delta,
                observed_gap_pp=H[2]-U[2],max_gap_pp=H[3]-U[1]))
    out=pd.DataFrame(results)
    out.to_csv(work/"table/panel_c_limits.csv",index=False,float_format="%.12g")
    print(out.round(5).to_string(index=False))
    path=ROOT/"current/aggregate/panel_c_limits.csv"
    if path.exists():
        pd.testing.assert_frame_equal(out,pd.read_csv(path),check_dtype=False,rtol=1e-7,atol=1e-7)
        print("Verified both endpoints by two solvers and a cycle certificate.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",required=True,type=Path)
    run(parser.parse_args().work.resolve())
