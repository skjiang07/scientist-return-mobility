"""Joint decomposition, subgroup contrasts and reweighting checks for P0.2."""
from stats33 import *
from donor33 import SCHEMES
import itertools
RICH=["gap","hostgap","old_count_log","old_edu","log_old_size","log_coa","log_coalocal",
      "logteam","logyears","dominance","log_known_local","log_avail","log_free_inc","log_outside"]
HISTORY=["old_cov","log_old_width"]
Y0=["Au","Al","A","O","local","D"]
EXTRA=["Agrp","Ogrp","Asite","Osite","Au_repeat"]
DEPART=Y0+["confirmed","placed","ambiguous"]
YEARS=["1998-2004","2005-2011","2012-2014"]

def get_dep(which="main"):
    d=pop("analysis")
    if which=="later":
        d=selected(d,d.B>2014)
    else:
        d=selected(d,d.B<=2014)
        if which=="five":
            d.loc[d.k>5,DEPART]=0
        elif which!="main":raise ValueError(which)
    return selected(d,d.J.ge(5)&d.profiled.eq(1))
def cohort_specs():
    d=frame()
    yield "reference",balanced(d),"T",CONTROL,KEY
    b=balanced(d)
    yield "unadjusted",b,"T",[],KEY
    yield "equal_country",b.assign(w=b.w/b.groupby("orig").w.transform("sum")*len(b)/b.orig.nunique()),"T",CONTROL,KEY
    yield "unweighted",unit(b),"T",CONTROL,KEY
    yield "group_supply",b,"T",CONTROL[:5]+["log_number_group","log_size_group","year"],KEY
    yield "previous_output",b,"T",CONTROL+["log_old_size","log_coa","log_coalocal","old_count_log","log_known_local","old_edu"],KEY
    yield "rich",b,"T",CONTROL+RICH,KEY
    yield "rich_with_old_fit",b,"T",CONTROL+RICH+HISTORY,KEY
    yield "common_dates",balanced(d,keys=KEY+["firstH"]),"T",CONTROL[:-1],KEY+["firstH"]
    yield "common_previous",balanced(d,keys=KEY+["old_edu"]),"T",CONTROL,KEY+["old_edu"]
    prev=pop("old")
    idx=prev.groupby("index0").family.first()
    q=d[d.old_groups==1].copy();q["prior_unit"]=q.index0.map(idx)
    for name,K in [("same_former_group",KEY+["prior_unit"]),("same_former_group_domain",KEY[:-1]+["dom","prior_unit"])]:
        a=balanced(q,keys=K)
        if len(a)>80:yield name,a,"T",CONTROL,K
    yield "domain",balanced(d,keys=KEY[:-1]+["dom"]),"T",CONTROL,KEY[:-1]+["dom"]
    for nm,mask in [("one_reference",d.any1.eq(1)),("one_ID_each",d.oneone.eq(1)),
                  ("one_ID_before",d.old_count.eq(1)),("multiple_papers",d.papers.ge(2)),
                  ("plausible_age",d.age.between(3,40)),("smaller_teams",d.maxteam.le(50)),
                  ("no_recorded_local_coauthors",d.log_coalocal.eq(0)),("former_topic_active",d.old_cov.gt(0)),
                  ("several_available",d.log_avail.ge(np.log(3)-1e-9))]:
        q=balanced(d,restriction=mask)
        if len(q)>=80 and q.orig.nunique()>=8:yield nm,q,"T",CONTROL,KEY
    for nm,mask in [("Tinside",d.has_inside.eq(1)),("Tsmall",d.has_small.eq(1)),
                    ("Trepeat",d.dominance*d.papers>1.5),("Tstrong",None),("Tmodal",None),
                    ("Tformer",None),("Tall",None),("any1",None),("two_any",None)]:
        q=balanced(d,var=nm,restriction=mask)
        if len(q)>80:yield nm,q,nm,CONTROL,KEY
    for nm in ["coverage_two","coverage","log_n_unlinked","log_distinct"]:
        # continuous exposure, identify within all cells with variation
        q=unit(selected(d,d.groupby(KEY)[nm].transform("std").gt(1e-7)))
        yield "continuous_"+nm,q,nm,CONTROL,KEY
    for nm in ["five","later","early_train"]:
        yield nm,balanced(frame(nm)),"T",CONTROL,KEY
    for nm in SCHEMES:
        v="p_"+nm
        q=selected(b,b[v].notna())
        if len(q)>80:
            yield nm+"_same_people",q,"T",CONTROL,KEY
            yield nm+"_adjust_p",q,"T",CONTROL+[v],KEY
            yield nm+"_false",q,v,CONTROL,KEY
    yield "peer_fresh_balance",balanced(d,restriction=d.nd_peer.gt(0)),"T",CONTROL+["p_peer"],KEY
    yield "peer_rich",selected(b,b.nd_peer.gt(0)),"T",CONTROL+RICH+HISTORY+["p_peer","p_old"],KEY
    yield "peer_joint_coverage",selected(b,b.nd_peer.gt(0)),"coverage_two",CONTROL+["p_weighted"],KEY

def dummies_year(d):
    col=pd.get_dummies(d.firstH,prefix="cal",drop_first=True,dtype=float)
    return pd.concat([d.reset_index(drop=True),col.reset_index(drop=True)],axis=1),list(col)
def roll(x):
    return (x[["n","outcome","value","lo","hi","p"]].round(3).to_string(index=False))
def wildfit(b,V,C,K):
    historical()
    from supply24 import RegressionFast
    cell=pd.MultiIndex.from_frame(b[K]).factorize()[0]
    s=(b.w*b.A).sum()/(b.w*b.local).sum()
    for nm,targ in [(nm,b[nm]) for nm in ["Au","A","O","local","Al"]]+[
                 ("A_less_O",b.A-b.O),("M_fixed_share",b.A-s*b.local),
                 ("M_plus_L_fixed_share",b.A+(1-s)*b.local),("M_minus_L_fixed_share",b.A-(1+s)*b.local)]:
        r=RegressionFast(100*targ.astype(float),b[V],[b[k] for k in C],b.w,pd.Series(cell,index=b.index),b.orig)
        lo,hi=r.ci()
        yield dict(n=len(b),countries=r.G,outcome=nm,value=r.theta,lo=lo,hi=hi,p=r.p(),draws=99999)
def summarize():
    out=[];lim=[];wild=[];compare=[];stats={}
    for name,b,v,C,K in cohort_specs():
        e,drop,w=fit(b,v,C,K,Y0+EXTRA,check=True)
        if name=="reference":log("paths",roll(e.iloc[:12]))
        stats[name]=(e.set_index("outcome").value,drop)
        s=limits(e)
        meta=dict(spec=name,exposure=v,adjusted=len(C))
        out.append(e.assign(**meta));lim.append(s.assign(**meta))
        if name in ["reference","one_reference","later","peer_adjust_p","rich_with_old_fit","equal_country"]:
            z=pd.DataFrame(list(wildfit(b,v,C,K)))
            wsub=z[~z.outcome.str.contains("fixed")]
            align(wsub.value,e.set_index("outcome").loc[wsub.outcome].value)
            wild.append(z.assign(spec=name))
    for rule in SCHEMES:
        if rule+"_same_people" not in stats:continue
        x,dx=stats[rule+"_same_people"];y,dy=stats[rule+"_false"]
        for outc in Y0+["M"]:
            compare.append(dict(rule=rule,outcome=outc,own=x[outc],expected_false=y[outc],
                    **contrast(x[outc],dx[outc],y[outc],dy[outc])))
    agg("associations",pd.concat(out,ignore_index=True))
    agg("equivalence",pd.concat(lim,ignore_index=True))
    agg("false_slope_contrast",compare)
    agg("wild",pd.concat(wild,ignore_index=True))
    cond=[]
    for group,q in [("reference",frame()),("five",frame("five")),("later",frame("later"))]:
        for design in ["rebalance_in_local","fixed_parent"]:
            z=balanced(q,restriction=q.local.eq(1)) if design=="rebalance_in_local" else balanced(q)
            z=selected(z,z.local.eq(1))
            if len(z)<40 or z.orig.nunique()<8:continue
            e,_,_=fit(z,outcomes=["A","Au","Al","Agrp","Asite"],check=True)
            cond.append(e.assign(pool=group,design=design))
    agg("conditional_A",pd.concat(cond,ignore_index=True))
    log("associations complete",len(out))

def dep_analysis():
    alltab=[];eq=[];bounds=[];cond=[]
    for nm in ["main","five","later"]:
        d=get_dep(nm)
        for tag,controls,keep in [("basic",CONTROL,d.J.gt(0)),("rich",CONTROL+RICH+HISTORY,d.J.gt(0)),
            ("one_reference",CONTROL,d.any1.eq(1)),("one_org_at_origin",CONTROL,d.old_count.eq(1))]:
            b=balanced(d,restriction=keep)
            e,drop,wt=fit(b,controls=controls,outcomes=DEPART,check=True)
            info=dict(pool=nm,design=tag)
            alltab.append(e.assign(**info))
            eq.append(limits(e).assign(**info))
            coef=e.set_index("outcome").value
            by=b.assign(side=b["T"]).groupby("side")
            z=(b.ambiguous.to_numpy()>0)
            p=wt[z]
            bounds.append(dict(**info,n=len(b),people_with_missing_dest=int(z.sum()),
               lower_any_local=coef.local+p[p<0].sum(),upper_any_local=coef.local+p[p>0].sum(),
               observed_local=coef.local,ambiguous=coef.ambiguous,common_impute_50=coef.local+coef.ambiguous*.5,
               impute_all=coef.local+coef.ambiguous,**{
               v+str(side):100*np.average(g[v],weights=g.w) for v in DEPART for side,g in by}))
            if tag=="basic":
                log("departures",nm,roll(e[e.outcome.isin(["confirmed","placed","ambiguous","A","O","local","M"])]))
        c=balanced(d,restriction=d.confirmed.eq(1))
        e,_,wt=fit(c,outcomes=DEPART,check=True)
        coef=e.set_index("outcome").value
        p=wt[c.ambiguous.eq(1)]
        cond.append(e.assign(pool=nm,lower_local=coef.local+p[p<0].sum(),upper_local=coef.local+p[p>0].sum()))
    agg("departure_association",pd.concat(alltab,ignore_index=True))
    agg("departure_equivalence",pd.concat(eq,ignore_index=True))
    agg("missing_bounds",bounds)
    agg("confirmed_denominator",pd.concat(cond,ignore_index=True))

def subgroup():
    out=[];drops=[];diffs=[];cnt=[]
    for nm,b in [("reference",balanced(frame())),("departures",balanced(get_dep())),("later",balanced(frame("later"))),
                 ("five",balanced(frame("five"))),("peer",balanced(frame(),restriction=frame().nd_peer.gt(0)))]:
        Y=DEPART if nm=="departures" else Y0
        C=CONTROL+(["p_peer"] if nm=="peer" else [])
        e,z,_=fit(b,controls=C,outcomes=Y,check=True)
        for col in ["orig","period","dom","h0"]:
            labels=remap(b,col) if not (col=="period" and nm=="later") else pd.Series("2015-2019",index=b.index)
            if col=="orig":
                # Country-specific adjusted and raw slopes are descriptive. No within-country cluster p values.
                for key,ii in b.groupby("orig").groups.items():
                    g=b.loc[ii];w=g.w.to_numpy()
                    Z,cell=demean(g,["T"]+C+Y,w,KEY)
                    WZ=Z*np.sqrt(w)[:,None]
                    k=len(C)+1
                    gram=WZ.T@WZ
                    q=np.linalg.pinv(gram[1:k,1:k],rcond=1.e-11,hermitian=True)@gram[1:k,0]
                    den=gram[0,0]-q@gram[1:k,0]
                    # Preserve all country contributions to pooled robustness checks. Omit unstable slopes.
                    show=(den>1e-8 and den/gram[0,0]>.1 and len(g)>=50 and g.cell.nunique()>=10)
                    raw=gram[0,k:]*100/gram[0,0]
                    val=(gram[0,k:]-q@gram[1:k,k:])*100/max(den,1.e-10)
                    for j,y in enumerate(Y):
                        drops.append(dict(sample=nm,origin=key,outcome=y,n=len(g),cells=g.cell.nunique(),
                              mass=w.sum()/2,pool_weight=w.sum()/b.w.sum(),unadjusted=raw[j] if len(g)>=20 else np.nan,
                              show=int(show),retained_variation=den/gram[0,0],adjusted=val[j] if show else np.nan,
                              pooled=e.set_index("outcome").value[y],without=z.loc[key,y]))
                continue
            parts={}
            for level,idx in b.groupby(labels).groups.items():
                g=b.loc[idx].reset_index(drop=True)
                if g.orig.nunique()<6 or len(g)<60:continue
                res,dr,_=fit(g,controls=C,outcomes=Y,check=True)
                out.append(res.assign(sample=nm,group=col,level=level))
                parts[level]=(res.set_index("outcome").value,dr)
            for left,right in itertools.combinations(parts.keys(),2):
                x,dx=parts[left];y,dy=parts[right]
                for metric in Y+["M"]:
                    diffs.append(dict(sample=nm,group=col,left=left,right=right,outcome=metric,
                           **contrast(x[metric],dx[metric],y[metric],dy[metric])))
    agg("subgroup_slopes",pd.concat(out,ignore_index=True))
    dif=pd.DataFrame(diffs)
    dif=add_holm(dif,["sample","group","outcome"])
    dif=add_holm(dif,["sample"],out="family_p")
    agg("subgroup_tests",dif)
    agg("country_slopes",drops)
if __name__=="__main__":
    if len(sys.argv)==1 or "slopes" in sys.argv:summarize()
    if len(sys.argv)==1 or "depart" in sys.argv:dep_analysis()
    if len(sys.argv)==1 or "sub" in sys.argv:subgroup()
