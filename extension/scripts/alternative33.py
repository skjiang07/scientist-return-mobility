"""How broad are unlinked families? How dispersed is given topic coverage across them?"""
from diversity33 import *
from exposure33 import stock
from collections import defaultdict,Counter
def compute():
    d=pop("analysis")
    p=pop("port")
    past=pop("previous").groupby("index0").family.agg(set).to_dict()
    entities=pd.read_parquet(PEO/"institutions.pq",columns=["family","rprimary","cc"])
    e=entities.groupby("family").first()
    fr=e.rprimary.to_numpy(int);fc=pd.factorize(e.cc)[0]
    port=defaultdict(list)
    for i,t,w in p[["index0","spec","share"]].itertuples(index=False,name=None):
        port[i].append((t,w))
    out=[]
    for y,g in d.groupby("firstH"):
        groups,high,nat,reg,breadth,width=stock(y,fr,len(fr),fc)
        totalwidth=np.bincount(fr,weights=width,minlength=fr.max()+1)
        for u in g.itertuples():
            i=u.index0
            rr=u.p0
            prev=past[i]
            f=[j for j in prev if fr[j]==rr and breadth[j]>0]
            n=u.nqual-len(f)
            personal=defaultdict(float)
            for t,w in port[i]:
                for org in sorted(groups.get((rr,t),set())-prev):personal[org]+=w
            assert len(personal)==u.distinct_organizations
            total=sum(personal.values())
            assert abs(total-u.n_unlinked)<1.e-6
            eq=total**2/sum(b*b for b in personal.values()) if personal else np.nan
            free_width=(totalwidth[rr]-sum(width[j] for j in f))/n if n else np.nan
            matched_width=sum(width[j]*w for j,w in personal.items())/total if total else np.nan
            out.append(dict(index0=i,free_number=n,free_width=np.log2(free_width),match_width=np.log2(matched_width),
                            effective_options=eq,spread=np.log2(eq),highest_match=max(personal.values(),default=0)))
    z=pd.DataFrame(out).sort_values("index0").reset_index(drop=True)
    assert (z.free_number>=0).all()
    align(np.log1p(z.free_number),d.log_avail)
    assert ((z.effective_options-1).dropna()>-1e-8).all()
    assert ((z.effective_options-d.distinct_organizations).dropna()<1.e-8).all()
    store("dispersal",z)
    log("computed matched concentration",len(z))
def model():
    var=pop("dispersal");out=[];checks=[];summary=[]
    for designation,base in [("returnees",frame()),("departures",get_dep()),("later",frame("later"))]:
        d=base.merge(var,on="index0",validate="1:1")
        Y=DEPART if designation=="departures" else Y0
        for v in ["free_width","match_width","spread"]:
            if v=="free_width":q=d[d.free_number>=2]
            if v=="match_width":q=d[d.any1==1]
            if v=="spread":q=d[d.distinct_organizations>=2]
            assert np.isfinite(q[v]).all()
            q=q.copy()
            summary.append(dict(sample=designation,metric=v,n=len(q),G=q.orig.nunique(),
             mean=q[v].mean(),q10=q[v].quantile(.10),q50=q[v].median(),q90=q[v].quantile(.9)))
            for FE,K in [("country_field_period",["orig","field","period"]),("region_field_period",KEY)]:
                if v=="spread" and "p0" not in K:continue
                t=unit(q[q.groupby(K)[v].transform("std").gt(1.e-7)])
                if len(t)<100 or t.orig.nunique()<8:continue
                t,year=dummies_year(t)
                controls=CONTROL[:-1]+year+["log_avail","log_old_size","old_edu","old_count_log","log_coa","log_coalocal",
                         "log_known_local","logteam","dominance","logyears","hostgap","gap","log_outside"]
                if "p0" not in K:controls+=["h0"]
                candidates=[("scale",[])]
                if v=="free_width":candidates.append(("plus_coverage",["T","old_cov","log_free_inc"]))
                if v=="match_width":candidates.append(("plus_coverage",["T","old_cov","log_n_unlinked","log_distinct","coverage"]))
                if v=="spread":candidates.extend([("same_total",["old_cov","coverage","log_n_unlinked"]),
                            ("same_number_total",["old_cov","coverage","log_n_unlinked","log_distinct"])])
                for model,extra in candidates:
                    e,_,_=fit(t,v,controls+extra,K,Y,check=True)
                    out.append(e.assign(sample=designation,measure=v,adjustment=model,FE=FE))
        for key,mask,v in [("one_vs_zero",d["T"].eq(0),"any1"),("two_vs_one",d.any1.eq(1),"T"),
                         ("two_vs_zero",d["T"].eq(1)|d.any1.eq(0),"T")]:
            q=balanced(d,var=v,restriction=mask)
            if len(q)<80 or q.orig.nunique()<8:continue
            e,_,_=fit(q,v,CONTROL,KEY,Y,check=True)
            checks.append(e.assign(sample=designation,exposure=key))
    agg("option_measures",pd.concat(out,ignore_index=True))
    agg("option_distribution",summary)
    log(agg("option_thresholds",pd.concat(checks,ignore_index=True)).query(
         "sample=='returnees' and outcome in ('Au','A','O','local')")[["exposure","outcome","n","value","lo","hi"]].round(3).to_string(index=False))
if __name__=="__main__":
    if len(sys.argv)==1 or "data" in sys.argv:compute()
    if len(sys.argv)==1 or "model" in sys.argv:model()
