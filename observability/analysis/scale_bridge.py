"""Compare the denominators and exchange pools behind the two parts of Figure 1.
No additional models, inferential tests or changes to the primary analysis.
"""
from common import (pd,np,Links,movers,returns,institutions,THREE,sample,
                    regional_return,RESULTS,SWEEPS,BURN)
from routes_and_excess import expected
from pathlib import Path

assert (SWEEPS,BURN)==(20000,1000)
d=sample(returns(movers()),"main")
x=institutions(d)
s=d.p0.eq(d.p1).values
reference=Path(__file__).resolve().parents[2]/"results"
c1=pd.read_csv(reference/"main_comparisons.csv").query('id=="C1.main"').set_index("rule")
xs=pd.read_csv(reference/"routes_and_excess.csv").query('id=="excess.A.main" and sample=="main"').set_index("rule")
rows=[]
for key in ("dom","field"):
    keys=["orig","period",key]
    for rule in THREE:
        rel=Links(d,x,rule)
        o=s & rel.O
        a=s & ~rel.O
        assert (o==rel.O).all()
        es,eo=expected(d,rel,keys)
        any_est=es-eo
        # Each O record is kept with its own person and cannot contribute to A.
        # A singleton outside O keeps its actual record and contributes zero excess.
        u,r,e=regional_return(d,rel,keys)
        fixed_est=np.where(u,e,a.astype(float))
        assert not (o&u).any()
        assert np.allclose((a-fixed_est).sum(),(r[u]-e[u]).sum(),atol=1e-9)
        for scenario,mask,mu in (
            ("all routes exchanged",np.ones(len(d),bool),any_est),
            ("former returns fixed",np.ones(len(d),bool),fixed_est),
            ("eligible outside former",u,fixed_est)):
            observed=100*a[mask].mean()
            expected_a=100*mu[mask].mean()
            rows.append(dict(rule=rule,cell=key,benchmark=scenario,n=int(mask.sum()),
                        observed_n=int(a[mask].sum()),observed_pct=observed,expected_pct=expected_a,
                        excess_pp=observed-expected_a,equivalent_n=float((a-mu)[mask].sum())))
        if key=="field":
            assert int(u.sum())==c1.loc[rule,"n"]
            assert abs(rows[-1]["excess_pp"]-c1.loc[rule,"value"])<1e-9
        if key=="dom":
            assert abs(rows[-3]["excess_pp"]-xs.loc[rule,"value"])<1e-9
tab=pd.DataFrame(rows)
RESULTS.mkdir(exist_ok=True,parents=True)
tab.to_csv(RESULTS/"scale_bridge.csv",index=False)
print(tab[tab.rule=="identifier"].round(4).to_string(index=False))
