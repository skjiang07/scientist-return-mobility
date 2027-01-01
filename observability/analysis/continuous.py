"""Observation opportunities among returnees with no recorded origin-country affiliation.

Use with the root analysis/ directory on PYTHONPATH. No individual rows are written.
The procedure uses the existing country bootstrap and exchange algorithms unchanged.
"""
from common import (pd, np, Stat, Links, movers, returns, institutions, THREE, sample,
                    regional_return, RESULTS, people, DRAWS, SWEEPS, BURN)
from routes_and_excess import expected
from settings import WORK

assert (DRAWS, SWEEPS, BURN) == (99999, 20000, 1000)
RESULTS.mkdir(parents=True, exist_ok=True)
d = sample(returns(movers()), "main")
assert len(d) == d.a.nunique() == 10595
raw = pd.read_parquet(people("institution_years"), columns=["a","y","i"]).drop_duplicates()
inst = pd.read_parquet(WORK/"compact"/"institution_region.pq", columns=["i","cid"])
f = raw.merge(d[["a","B","L","a0"]], on="a", validate="m:1")
f = f[(f.y>=f.B)&(f.y<=f.L-2)].merge(inst, on="i", how="left", validate="m:1")
assert len(f) == 73519
f["home"] = f.cid.eq(f.a0)
f["missing"] = f.cid.isna() | (f.cid <= 0)
assert f.missing.sum()==641
no = ~d.a.isin(f.loc[f.home,"a"])
known = ~d.a.isin(f.loc[f.missing,"a"])
assert no.sum()==3466
proof = pd.read_parquet(people("confirmed_years"), columns=["a","y","c"])
y = proof.merge(d[["a","B","L","a0"]], on="a",validate="m:1")
y = y[(y.y>y.B)&(y.y<=y.L-2)&(y.c>0)&(y.c!=y.a0)]
# Every corroborated country-year must also have an affiliation record there.
assert len(y.merge(f[["a","y","cid"]].drop_duplicates(),left_on=["a","y","c"],right_on=["a","y","cid"]))==len(y)
ny = d.a.map(y.groupby("a").y.nunique()).fillna(0).astype(int)
assert ny.le(d.k-2).all()
some = no & known & ny.ge(1)
full = some & d.k.ge(4) & ny.eq(d.k-2)
masks = [("no_listing",no),("at_least_one",some),("every_year_min_two",full)]
omitted = [("no_postbaseline_year",no & (d.k==2)),
           ("no_corroboration",no & (d.k>=3) & (ny==0)),
           ("unknown_country",no & (ny>=1) & ~known)]
assert sum((x.astype(int) for _,x in omitted+[masks[1]])).eq(no.astype(int)).all()
L = {r:Links(d,institutions(d),r) for r in THREE}
S = (d.p0==d.p1).values
O = L["identifier"].O & S
assert (O.sum(), S.sum()) == (4060,5858)
out = []
for name,m in masks + omitted:
    g = d[m]
    out.append(dict(group=name,n=len(g),countries=g.orig.nunique(),early=int((g.k<=5).sum()),
                    later=int((g.k>5).sum()),O=int(O[m].sum()),A=int((S & ~O)[m].sum()),D=int((~S)[m].sum())))
pd.DataFrame(out).to_csv(RESULTS/"corroboration_counts.csv",index=False)
print(pd.DataFrame(out).to_string(index=False),flush=True)

def ci(g, vals, denom=None):
    v = Stat(g,100*vals,np.ones(len(g)) if denom is None else denom)
    return v.theta,*v.ci()

# As with clean_break.py keep all returnees in the master file when defining the
# institutional rule (in particular the connected components for co-location).
out = []
for name,m in masks:
    d["test"] = m.astype(int)
    for rule, links in L.items():
        es,eo = expected(d,links,["orig","period","dom","test"])
        sel = m.values
        so = S & links.O
        xs,xo = S - es, so - eo
        g = d.orig[m]
        share,lo,hi = ci(g,xo[sel],xs[sel])
        # Adding the exact time to the comparison cells can create singleton cells.
        et,ot = expected(d,links,["orig","period","dom","test","k"])
        denom = (S-et)[sel].mean()
        st = 100*(so-ot)[sel].mean()/denom
        t = d[m].groupby(["orig","period","dom","k"]).size()
        u,obs,e = regional_return(d,links,["orig","period","field","test"])
        j = u & sel
        ex,cl,ch = ci(d.orig[j],(obs-e)[j])
        out.append(dict(group=name,rule=rule,n=int(sel.sum()),countries=g.nunique(),
                 observed_S=100*S[sel].mean(),expected_S=100*es[sel].mean(),
                 observed_O=100*so[sel].mean(),expected_O=100*eo[sel].mean(),
                 xS=100*xs[sel].mean(),xO=100*xo[sel].mean(),share=share,share_lo=lo,share_hi=hi,
                 lag_xS=100*denom,lag_xO=100*(so-ot)[sel].mean(),lag_share=st,
                 lag_singletons=int((t==1).sum()),outside_O=int((sel&~links.O).sum()),
                 eligible=int(j.sum()),eligible_countries=d.orig[j].nunique(),
                 observed=100*obs[j].mean(),expected=100*e[j].mean(),
                 C1=ex,C1_lo=cl,C1_hi=ch))
z = pd.DataFrame(out)
z.to_csv(RESULTS/"corroboration.csv",index=False)
print(z.round(3).to_string(index=False))
