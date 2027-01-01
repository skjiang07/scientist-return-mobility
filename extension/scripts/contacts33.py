"""Address the moving boundary of 'unlinked'. L-based outcomes are retrospective checks."""
from paths33 import *
from predcore33 import BASE,FLAGS
from predict33 import Suite
from collections import defaultdict
import duckdb

def events():
    d=pop("analysis")
    db=duckdb.connect()
    db.execute("set threads=4;set memory_limit='5GB'")
    db.register("z",d[["index0","a","B","lastA","L","placed"]])
    db.execute(f"""create temp table papers as
      select r.index0,r.a,h.wid,h.y from read_parquet('{PEO}/paper_list.pq') h join z r using(a)
      where h.y>r.lastA and (h.y<=r.B or (r.placed=1 and h.y<=r.L-2)) group by all having max(h.team)<=50;
      create temp table shared as select wid,i,j from read_parquet('{PEO}/paper_authors/*.pq')
         semi join papers using(wid) where i>0;""")
    x=db.sql(f"""select index0,family, min(y) filter(where own) as first_self, min(y) filter(where not own) as first_co,
                 min(y) as first_seen from
     (select h.index0,s.i,h.y,s.j=h.a as own from papers h join shared s using(wid)
      union all select r.index0,h.i,h.y,true from read_parquet('{PEO}/institution_years.pq') h join z r using(a)
      where h.y>r.lastA and (h.y<=r.B or (r.placed=1 and h.y<=r.L-2)))
       join read_parquet('{PEO}/institutions.pq') using(i) group by all order by index0,family""").df().fillna(9999)
    db.close()
    x["B"]=x.index0.map(d.B)
    u=x[x.index0.isin(d.index0[d.placed==1])][["index0","family"]]
    test=pop("extended_links")
    assert len(test)==len(u) and len(u.merge(test,validate="1:1"))==len(u)
    store("events",x)
    log("new links and verified subset",len(x),len(u))
    inst=pd.concat([pd.read_parquet(EXT/("inst_"+p+".pq")) for p in ("main","second")])
    targets=inst[inst.new][["a","family"]].drop_duplicates().merge(d[["index0","a"]],on="a")
    hit=targets.merge(x,on=["index0","family"])
    seen=hit.groupby("index0")[["first_self","first_co","first_seen"]].min()
    for nm in seen.columns:d[nm]=d.index0.map(seen[nm]).fillna(9999).astype(int)
    yes=d.Au.eq(1);y=d.first_seen
    d["departure_year"]=d.lastA
    evs={"pre_host":y<d.firstH,"through_B":y<=d.B,"after_B":(y>d.B)&(y<=d.L-2),
        "at_confirm":y<=d.L-2,"own":d.first_self<=d.L-2,
        "co_only":(d.first_self>d.L-2)&(d.first_co<=d.L-2),"by_B_own":d.first_self<=d.B,
        "by_B_co_only":(d.first_self>d.B)&(d.first_co<=d.B),
        "lag3":y<=d.L-3,"lag4":y<=d.L-4}
    for nm,m in evs.items():
        d["hit_"+nm]=(yes&m).astype(int)
        d["clear_"+nm]=(yes&~m).astype(int)
    d["contact_balance"]=d.hit_at_confirm-d.clear_at_confirm
    d["new_any"]=(d.Au.eq(1)&(d.first_seen<9999)).astype(int)
    align(d.hit_at_confirm,d.hit_own+d.hit_co_only)
    align(d.hit_through_B,d.hit_by_B_own+d.hit_by_B_co_only)
    align(d.hit_at_confirm,d.hit_through_B+d.hit_after_B)
    align(d.hit_at_confirm,d.new_any)
    store("timing",d)
def coverage():
    d=pop("timing")
    x=pop("events");prev=pop("previous");pt=pop("port")
    z=prev.groupby("index0").family.agg(set).to_dict()
    b=x[x.first_seen<=x.B].groupby("index0").family.agg(set).to_dict()
    all=x.groupby("index0").family.agg(set).to_dict()
    fam=pd.read_parquet(PEO/"institutions.pq",columns=["family","rprimary"]).groupby("family").rprimary.first().to_numpy()
    port=pt.groupby("index0").spec.agg(list).to_dict()
    donors=np.load(PRIV/"donors.npy")[:,0]
    rows=[]
    for y,g in d.groupby("firstH"):
        with np.load(RAW/"stocks/main"/(str(y)+".npz")) as tab:
            ok=(tab["n"]>=3)&(tab["y"]>=2)
            key=tab["key"][ok];f=key&131071;t=key>>17
        lookup=defaultdict(set)
        for r,k,j in zip(fam[f].tolist(),t.tolist(),f.tolist()):lookup[r,k].add(j)
        for u in g.itertuples():
            i=u.index0;r=u.p0
            prior=z[i]
            byB=prior|b.get(i,set())
            long=prior|all.get(i,set())
            def score(j,blocked):
                return int(any(len(lookup.get((r,k),set())-blocked)>=2 for k in port.get(j,[])))
            B=score(i,byB);at_L=score(i,long)
            assert 0<=at_L<=B<=u.T and score(i,prior)==u.T
            mean_peer=np.nan
            if u.placed and u.nd_peer:
                mean_peer=np.mean([score(j,byB) for j in donors[i] if j>=0])
            rows.append(dict(index0=i,T_B=B,T_L2=at_L,p_B=mean_peer,byB_local=len([j for j in byB-prior if fam[j]==r])))
    d=d.merge(pd.DataFrame(rows),on="index0",validate="1:1")
    store("timing2",d)
    log("recalculated coverage",len(d))

METRICS=["Au","hit_pre_host","hit_through_B","hit_by_B_own","hit_by_B_co_only","clear_through_B",
        "hit_after_B","hit_at_confirm","hit_own","hit_co_only","clear_lag4","clear_lag3","clear_at_confirm","contact_balance"]
def models():
    d=pop("timing2")
    rows=[];summary=[];raws=[];dif=[]
    historical()
    from supply24 import RegressionFast
    for name,m in [("t57",d.main&d.placed.eq(1)),("dep",d.main&d.profiled.eq(1)),("early",d.main&d.placed.eq(1)&d.k.le(5)),
                   ("late_return",d.main&d.placed.eq(1)&d.k.ge(6)),("later",~d.main&d.placed.eq(1))]:
        a=selected(d,m)
        for v in ["T","T_B","T_L2"]:
            if name=="dep" and v=="T_L2":continue
            b=balanced(a,var=v)
            summary.append(dict(sample=name,exposure=v,n=len(b),n_input=len(a),g=b.orig.nunique(),
                         n_T_input=a["T"].sum(),n_changed=(a["T"]!=a[v]).sum(),Au=b.Au.sum(),
                         Au_clear_B=b.clear_through_B.sum(),Au_clear_L2=b.clear_at_confirm.sum(),
                         n_co_only=b.hit_co_only.sum(),n_own=b.hit_own.sum(),n_after_B=b.hit_after_B.sum()))
            e,dd,wt=fit(b,v,CONTROL,KEY,METRICS,check=True)
            e["count"]=e.outcome.map(b[METRICS].sum())
            e["avg_low"]=e.outcome.map((100*b[b[v]==0][METRICS].mul(b.loc[b[v]==0,"w"],axis=0)).sum()/b.loc[b[v]==0,"w"].sum())
            e["avg_high"]=e.outcome.map((100*b[b[v]==1][METRICS].mul(b.loc[b[v]==1,"w"],axis=0)).sum()/b.loc[b[v]==1,"w"].sum())
            rows.append(e.assign(sample=name,exposure=v))
            if v=="T" and name in ["t57","dep"]:
                for outcome in ["hit_at_confirm","clear_at_confirm","clear_through_B","hit_co_only","hit_own",
                               "hit_through_B","hit_after_B","contact_balance","clear_lag3"]:
                    reg=RegressionFast(100*b[outcome],b[v],[b[c] for c in CONTROL],b.w,b.cell,b.orig)
                    lo,hi=reg.ci()
                    raws.append(dict(sample=name,outcome=outcome,n=len(b),value=reg.theta,lo=lo,hi=hi,p=reg.p()))
    agg("timed_coverage",pd.concat(rows,ignore_index=True))
    agg("timed_sample",summary)
    log(agg("timed_wild",raws).query("sample=='t57'").round(3).to_string(index=False))

def predict_contact():
    s=Suite("timed")
    d=pop("timing2");u=selected(d,d.placed.eq(1)&d.main)
    if "T_B" not in FLAGS:FLAGS.append("T_B")
    for nm,v,peer,targets in [("base","T","p_peer",["clear_through_B","clear_at_confirm","hit_at_confirm"]),
                                ("through_B","T_B","p_B",["clear_through_B"])]:
        b=balanced(u,var=v)
        q=selected(b,b[peer].notna())
        tests=[("true_over_expected","expected","joint")]
        x={"expected":BASE+[peer],"joint":BASE+[peer,v]}
        for y in targets:s.fit(nm,q,y,extra=(x,tests))
    s.save()
if __name__=="__main__":
    if len(sys.argv)==1 or "data" in sys.argv:events();coverage()
    if len(sys.argv)==1 or "model" in sys.argv:models()
    if len(sys.argv)==1 or "pred" in sys.argv:predict_contact()
