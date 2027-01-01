"""Exploratory group checks for breadth itself, distinguished from personal topic coverage."""
from diversity33 import *
K=["orig","period","field"]
FOCUS=["A","O","local","M"]
METRICS=["reg_width","reg_div","reg_eff"]

def evaluate(d,measure):
    b=support(unit(d.loc[d.nqual>=2]),K)
    if b.orig.nunique()<6 or len(b)<60:return None
    b,y=dummies_year(b)
    ctrl=COMMON+y+["h0"]
    e,z,_=fit(b,measure,ctrl,K,Y0,check=True)
    f=e.set_index("outcome")
    signp=[]
    for sign in [1,-1]:
        signp.append(max(t.sf(sign*f.loc[k,"value"]/f.loc[k,"se"],f.loc[k,"countries"]-1)
                         for k in ["M_plus_L","M_minus_L"]))
    return b,ctrl,f,z,min(1.,2*min(signp))

def percountry(d,C,v,z,meta):
    ans=[]
    for country,b in d.groupby("orig"):
        zz,cells=demean(b,[v]+C+Y0,b.w.to_numpy(),K)
        obs=zz[:,0]
        x=zz[:,1:1+len(C)]
        res=obs-x@np.linalg.lstsq(x,obs,rcond=1.e-6)[0]
        variation=res@res/max(1.e-10,obs@obs)
        show=len(b)>=100 and len(set(cells))>=10 and b.p0.nunique()>=5 and variation>.1
        coef={k:np.nan for k in FOCUS}
        if show:
            q=100*(res@zz[:,1+len(C):])/(res@res)
            coef=dict(zip(Y0,q))
            coef["M"]=coef["A"]-b.A.sum()/b.local.sum()*coef["local"]
            align(coef["A"]+coef["O"],coef["local"])
        for outcome in FOCUS:
            ans.append(dict(**meta,origin=country,n=len(b),regions=b.p0.nunique(),cells=len(set(cells)),
                        residual_share=variation,show=int(show),outcome=outcome,
                        own=coef[outcome],without=z.loc[country,outcome]))
    return ans

def main():
    full=readtable("diversity")
    result=[];ct=[];dif=[];lim=[]
    for sample in ["returnees","departures"]:
        population=frame if sample=="returnees" else get_dep
        d=population()
        for v in METRICS:
            parts={"all":{"all":d}}
            for key in ["dom","period"]:
                parts[key]={a:b for a,b in d.groupby(remap(d,key))}
            parts["five_year"]={"1998-2014":population("five"),"2015-2019":population("later")}
            for key,groups in parts.items():
                scores={}
                for lev,data in groups.items():
                    q=evaluate(data,v)
                    if q is None:continue
                    b,ctrl,f,z,pabs=q
                    meta=dict(sample=sample,measure=v,group=key,level=lev)
                    if key=="all":
                        orig=full.query("FE=='country_field_period' and adjustment=='scale' and sample==@sample and measure==@v").set_index("outcome")
                        for col in ["n","value","lo","hi"]:align(f.loc[FOCUS,col],orig.loc[FOCUS,col])
                        ct.extend(percountry(b,ctrl,v,z,meta))
                    scores[lev]=(f.value,z)
                    r=f.loc[FOCUS,["n","countries","regions","cells","resid_sd","value","se","lo","hi","p","loo_min","loo_max","influence"]].copy()
                    for col in ["value","lo","hi"]:r["per_residual_sd_"+col]=r.resid_sd*r[col]
                    result.append(r.reset_index().assign(**meta))
                    lim.append(dict(**meta,n=len(b),countries=b.orig.nunique(),M=f.loc["M","value"],
                        local=f.loc["local","value"],excess_abs=abs(f.loc["M","value"])-abs(f.loc["local","value"]),
                        p_both_signs=pabs))
                for left,right in itertools.combinations(scores,2):
                    x,dx=scores[left];y,dy=scores[right]
                    for o in FOCUS:
                        dif.append(dict(sample=sample,measure=v,group=key,left=left,right=right,outcome=o,
                                **contrast(x[o],dx[o],y[o],dy[o])))
    r=agg("breadth_groups",pd.concat(result,ignore_index=True))
    a=agg("breadth_country",ct)
    h=agg("breadth_tests",add_holm(pd.DataFrame(dif),["sample"]))
    l=agg("breadth_dominance",add_holm(pd.DataFrame(lim),["sample"],pc="p_both_signs"))
    print(r.query("group=='all' and measure=='reg_width'")[["sample","n","outcome","value","lo","hi","p","per_residual_sd_value","per_residual_sd_lo","per_residual_sd_hi"]].round(3).to_string(index=False))
    print("minimum adjusted group and dominance p",h.groupby("sample").p_holm.min(),l.groupby("sample").p_holm.min())
    print(a.query("measure=='reg_width' and show==1").groupby(["sample","outcome"]).own.agg(["size",lambda x:sum(x>0)]))
if __name__=="__main__":main()
