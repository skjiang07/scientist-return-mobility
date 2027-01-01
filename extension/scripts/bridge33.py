"""Separating shorter follow-up from changing cohorts and prior affiliations."""
from paths33 import *

def common_weights(b,c):
    K=["orig","p0","field"]
    def masses(d):return d.groupby(K).w.sum()
    mass=pd.concat([masses(b),masses(c)],axis=1,join="inner").min(axis=1)
    comp=[]
    for x in [b,c]:
        t=x.join(mass.rename("matched_mass"),on=K,how="inner").reset_index(drop=True)
        t["w"]*=t.matched_mass/t.groupby(K).w.transform("sum")
        comp.append(t)
    align(masses(comp[0]).values,masses(comp[1]).values)
    return comp

def time_change():
    out=[];tests=[];rows=[]
    for label in ["departures","located"]:
        source=get_dep if label=="departures" else frame
        Y=DEPART if label=="departures" else Y0
        a=source("five")
        c=source("later")
        for window,min_year in [("all_earlier",1998),("previous_5y",2010),("previous_3y",2012)]:
            use=a[a.B>=min_year].copy()
            d0=balanced(use);d1=balanced(c)
            for tag,L,R in [("native",d0,d1),("common",*common_weights(d0,d1))]:
                if min(len(L),len(R))<60 or min(L.orig.nunique(),R.orig.nunique())<7:continue
                for spec,controls in [("base",CONTROL),("rich",CONTROL+RICH+HISTORY)]:
                    info=dict(sample=label,earlier=window,support=tag,controls=spec)
                    qx,dleft,_=fit(L,controls=controls,outcomes=Y,check=True)
                    qy,dright,_=fit(R,controls=controls,outcomes=Y,check=True)
                    out.extend([qx.assign(**info,period="earlier"),qy.assign(**info,period="later")])
                    for v in Y+["M"]:
                        y=qy.set_index("outcome").value[v];x=qx.set_index("outcome").value[v]
                        tests.append(dict(**info,metric=v,early_n=len(L),later_n=len(R),early=x,later=y,
                                        **contrast(y,dright[v],x,dleft[v])))
        if label=="departures":
            older=balanced(get_dep("main"));younger=balanced(a)
            assert np.array_equal(older.index0,younger.index0)
            align(older.w,younger.w)
            f1,z1,_=fit(older,outcomes=Y);f2,z2,_=fit(younger,outcomes=Y)
            for v in Y+["M"]:
                y=f1.set_index("outcome").value[v];x=f2.set_index("outcome").value[v]
                rows.append(dict(outcome=v,through5=x,through10=y,**contrast(y,z1[v],x,z2[v])))
    agg("time_aligned",pd.concat(out,ignore_index=True))
    q=add_holm(pd.DataFrame(tests),["sample","earlier","support","controls"])
    agg("time_change",q)
    agg("time_increment",rows)
    log(q.query("support=='common' and earlier=='all_earlier' and controls=='base'")[["sample","metric","early_n","later_n","early","later","value","lo","hi","p","p_holm"]].round(3).to_string(index=False))

def earlier_link():
    tab=[];diff=[]
    prior=pop("old").groupby("index0").family.first()
    sets=[("t57",frame()),("departure",get_dep()),("late_departure",get_dep("later"))]
    for label,u in sets:
        Y=Y0 if label=="t57" else DEPART
        u=u[u.old_groups.eq(1)].copy()
        u["prior_unit"]=u.index0.map(prior)
        k=KEY+["prior_unit"]
        v=balanced(u,keys=k)
        b=balanced(u)
        q=b[b.index0.isin(v.index0)].copy().reset_index(drop=True)
        assert len(q)==len(v)
        tmp={}
        for nm,t,keys in [("single_family",b,KEY),("same_people_old_weights",q,KEY),
                         ("same_people_new_weights",v,KEY),("within_previous_group",v,k),
                         ("within_previous_full",v,k)]:
            C=CONTROL if nm!="within_previous_full" else CONTROL+RICH+HISTORY
            e,j,_=fit(t,controls=C,keys=keys,outcomes=Y,check=True)
            tmp[nm]=(e.set_index("outcome").value,j)
            tab.append(e.assign(sample=label,spec=nm))
        for p,r in [("same_people_old_weights","single_family"),("same_people_new_weights","same_people_old_weights"),
                 ("within_previous_group","same_people_new_weights"),("within_previous_group","single_family")]:
            a,da=tmp[p];b0,db=tmp[r]
            for y in Y+["M"]:
                diff.append(dict(sample=label,after=p,before=r,outcome=y,**contrast(a[y],da[y],b0[y],db[y])))
    agg("former_family",pd.concat(tab,ignore_index=True));agg("former_family_contrast",diff)

def country_wild():
    historical()
    from supply24 import RegressionFast
    out=[]
    for nm in ["main","five","later"]:
        for tag,cv in [("base",CONTROL),("rich",CONTROL+RICH+HISTORY)]:
            b=balanced(get_dep(nm))
            s=(b.w*b.A).sum()/(b.w*b.local).sum()
            for y in ["Au","A","O","local","confirmed","M","M_plus_L","M_minus_L"]:
                if y=="M":t=b.A-s*b.local
                elif y=="M_plus_L":t=b.A+(1-s)*b.local
                elif y=="M_minus_L":t=b.A-(1+s)*b.local
                else:t=b[y]
                m=RegressionFast(t*100,b["T"],[b[v] for v in cv],b.w,b.cell,b.orig)
                lo,hi=m.ci()
                row=dict(pool=nm,controls=tag,n=len(b),outcome=y,value=m.theta,lo=lo,hi=hi,p=m.p())
                if y=="local":
                    for a in [1,2,3,5]:
                        row["left"+str(a)]=m.p(-a)
                        row["right"+str(a)]=m.p(a)
                        row["tost"+str(a)]=max(m.p(-a),m.p(a))*.5 if abs(m.theta)<a else 1.
                out.append(row)
    agg("departure_wild",out)
    log("wild results",pd.DataFrame(out).query("controls=='base' and pool=='main'")[["outcome","value","lo","hi","p"]].round(3).to_string(index=False))
def clean_link():
    d=frame()
    at=pd.concat([pd.read_parquet(EXT/("inst_"+p+".pq")) for p in ("main","second")])
    x=pop("extended_links")[["index0","family"]].merge(d[["index0","a"]],on="index0")
    anynew=at[at.new].merge(x,on=["a","family"]).a
    d["Au_ext"]=d.Au*d.a.isin(anynew).eq(False)
    d["Au_inter"]=d.Au-d.Au_ext
    d["repeat_clean"]=d.Au_ext*d.same_id_two
    out=[]
    for tag,q in [("reference",balanced(d)),("peer",balanced(d,restriction=d.nd_peer.gt(0))),
                   ("one_reference",balanced(d,restriction=d.any1.eq(1)))]:
        for lab,C in [("base",CONTROL),("rich",CONTROL+RICH+HISTORY)]:
            e,drop,w=fit(q,controls=C,outcomes=["Au_ext","Au_inter","Au","repeat_clean"],check=True)
            e["total_observed"]=e.outcome.map(q.sum(numeric_only=True))
            res=e.set_index("outcome").value
            align(res.Au,res.Au_ext+res.Au_inter)
            out.append(e.assign(sample=tag,controls=lab))
    agg("extended_links",pd.concat(out,ignore_index=True))
    log("extending the links",roll(out[0]))
if __name__=="__main__":
    if len(sys.argv)==1 or "time" in sys.argv:time_change()
    if len(sys.argv)==1 or "prior" in sys.argv:earlier_link()
    if len(sys.argv)==1 or "links" in sys.argv:clean_link()
    if len(sys.argv)==1 or "wild" in sys.argv:country_wild()
