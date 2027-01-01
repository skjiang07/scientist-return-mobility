"""Second construction of masks and unrestricted exchanges. Repeat restricted exchanges
with another seed. Unlike the main scripts, build the identifier match from sets.
Run after analysis/scale_bridge.py and analysis/continuous.py.
"""
from common import (pd,np,Links,movers,returns,institutions,THREE,sample,
                    regional_return,RESULTS,people)
from settings import WORK
d=sample(returns(movers()),"main")
start=pd.read_parquet(people("institution_years"),columns=["a","y","i"]).drop_duplicates()
rgn=pd.read_parquet(WORK/"compact"/"institution_region.pq",columns=["i","cid"]).set_index("i").cid.to_dict()
raw=start[start.a.isin(d.a)]
ev=raw.groupby(["a","y"]).i.agg(frozenset).to_dict()
z=pd.read_parquet(people("confirmed_years"))
verified=z[z.a.isin(d.a)].set_index(["a","y"]).c.to_dict()
ids=[]
for row in d.itertuples():
    def fetch(y):return ev.get((row.a,y),frozenset())
    base=fetch(row.prevA)|fetch(row.lastA)
    dest=fetch(row.L)
    countries={rgn.get(i,0) for y in range(row.B,row.L-1) for i in fetch(y)}
    yrs=range(row.B+1,row.L-1)
    covered=sum(verified.get((row.a,y),0)>0 and verified.get((row.a,y),0)!=row.a0 for y in yrs)
    a=row.a0 not in countries
    b=a and all(cid>0 for cid in countries) and covered>0
    c=b and len(yrs)>=2 and covered==len(yrs)
    ids.append((base,dest,a,b,c,a and len(yrs)==0,a and len(yrs)>0 and covered==0,a and covered>0 and not b))
tags=["no_listing","at_least_one","every_year_min_two","no_postbaseline_year","no_corroboration","unknown_country"]
q=pd.DataFrame(ids,columns=["old","new"]+tags)
at=pd.read_csv(RESULTS/"corroboration_counts.csv").set_index("group")
cont=pd.read_csv(RESULTS/"corroboration.csv").set_index(["group","rule"])
bridge=pd.read_csv(RESULTS/"scale_bridge.csv").set_index(["rule","cell","benchmark"])
old=np.array([bool(x.intersection(y)) for x,y in zip(q.old,q.new)])
local=d.p0.eq(d.p1).values
for f in tags:
    m=q[f].values
    assert (at.loc[f]==[m.sum(),d.orig[m].nunique(),(d.k[m]<=5).sum(),(d.k[m]>=6).sum(),old[m].sum(),(m&local&~old).sum(),(m&~local).sum()]).all()
d["all"]=True
for f in tags[:3]:d[f]=q[f]
L=institutions(d)
extremes=[]
for rule in THREE:
    links=Links(d,L,rule)
    assert (links.O<=local).all()
    if rule=="identifier":assert np.array_equal(links.O,old)
    for tag in ["all"]+tags[:3]:
        m=d[tag]
        for subkey in [["dom"],["field"]] if tag=="all" else [["dom"],["dom","k"]]:
            se=oe=0
            for _,g in d[m].groupby(["orig","period",*subkey]):
                i=g.index.values
                H=links.pairs(i)
                G=np.equal.outer(g.p0.values,g.p1.values)
                assert not np.any(H&~G),(rule,tag,subkey)
                if rule=="identifier":
                    H2=np.array([[bool(x.intersection(y)) for y in q.new.values[i]] for x in q.old.values[i]])
                    assert np.array_equal(H,H2)
                se+=G.sum()/len(g)
                oe+=H.sum()/len(g)
            if tag=="all":
                row=bridge.loc[(rule,subkey[0],"all routes exchanged")]
                assert abs(row.expected_pct-100*(se-oe)/len(d))<1e-9
            else:
                row=cont.loc[(tag,rule)]
                key="lag_share" if len(subkey)>1 else "share"
                assert abs(row[key]-100*(links.O[m].sum()-oe)/(local[m].sum()-se))<1e-9
        for key in (["dom","field"] if tag=="all" else ["field"]):
            cols=["orig","period",key]+([tag] if tag!="all" else [])
            u,s,e=regional_return(d,links,cols,seed=37)
            j=u&m.values
            gain=100*(s[j]-e[j]).mean()
            if tag=="all":
                a=bridge.loc[(rule,key,"eligible outside former")]
                ref=a.excess_pp
                b=bridge.loc[(rule,key,"former returns fixed")]
                assert j.sum()==a.n and abs(a.excess_pp*a.n-b.excess_pp*b.n)<1e-9
            else:
                row=cont.loc[(tag,rule)]
                ref=row.C1
                assert j.sum()==row.eligible
            extremes.append(abs(gain-ref))
print("All counts and all unrestricted means checked. No cross-region institutional pairs.")
print("Maximum absolute change (pp) over", len(extremes),"conditional estimates using a different seed:",max(extremes))
assert max(extremes)<0.1
