"""Shared regional topic breadth measures, distinct from individual overlap."""
from paths33 import *

COMMON=CONTROL[:-1]+["old_count_log","log_old_size","old_edu","log_coa","log_coalocal","logteam",
                     "logyears","dominance","log_known_local","log_nqual","hostgap","gap"]
AXES=["reg_eff","reg_rich","reg_width","avg_log_width","reg_div"]

def support(d,k):
    use=d.groupby(k,observed=True).a.transform("size")>1
    use&=d.groupby(k,observed=True).reg_eff.transform("std").gt(1.e-8)
    return unit(d.loc[use])

def main():
    rows=[];sample=[];scales=[];out=[]
    for popn in ["returnees","departures","later"]:
        base=get_dep() if popn=="departures" else frame("later" if popn=="later" else "main")
        use=unit(base[base.nqual>=2])
        Y=DEPART if popn=="departures" else Y0
        for v in AXES:
            assert use[v].notna().all()
            assert use.groupby(["p0","firstH"])[v].nunique().max()==1
            x=use[v].values
            scales.append(dict(sample=popn,measure=v,n=len(use),total=len(base),
                    mean=x.mean(),sd=x.std(),q10=np.quantile(x,.1),q25=np.quantile(x,.25),
                    q50=np.median(x),q75=np.quantile(x,.75),q90=np.quantile(x,.9),
                    corr_log_qual=use[v].corr(use.log_nqual),corr_log_number=use[v].corr(use.log_number),
                    corr_T=use[v].corr(use["T"]),corr_eff=use[v].corr(use.reg_eff)))
        for label,K in [("country_field_period",["orig","period","field"]),
                      ("region_field_period",KEY),("region_field",["orig","p0","field"])]:
            b=support(use,K)
            if len(b)<80 or b.orig.nunique()<8:continue
            b,year=dummies_year(b)
            controls=COMMON+year
            if "p0" not in K:controls=controls+["h0"]
            elif "period" not in K:
                b["p_second"]=(b.period==1).astype(int)
                b["p_final"]=(b.period==2).astype(int)
                controls=controls+["p_second","p_final","h0"]
            for v in AXES:
                for tag,add in [("scale",[]),("incidence",["log_inc"]),("personal",["T","old_cov","log_outside"])]:
                    if popn=="departures" and (v=="avg_log_width" or (label=="region_field" and tag!="scale")):continue
                    if (popn=="later" or label=="region_field") and tag=="personal":continue
                    e,_,_=fit(b,v,controls+add,K,Y,check=True)
                    meta=dict(sample=popn,FE=label,adjustment=tag,measure=v)
                    f=e.iloc[0]
                    obs_scale=f.exposure_sd
                    residual_scale=f.resid_sd
                    qq=b[v].quantile(.75)-b[v].quantile(.25)
                    e=e.assign(**meta,sd_pp=e.value*obs_scale,sd_lo=e.lo*obs_scale,sd_hi=e.hi*obs_scale,
                          residual_sd_pp=e.value*residual_scale,residual_sd_lo=e.lo*residual_scale,
                          residual_sd_hi=e.hi*residual_scale,iqr=qq,iqr_pp=e.value*qq)
                    rows.append(e)
                    if v in ["reg_eff","reg_width","reg_div"] and tag=="scale" and popn=="returnees":
                        log(popn,label,v,"residual sd",round(residual_scale,3),roll(e[e.outcome.isin(["A","O","M","local"])]))
            sample.append(dict(sample=popn,FE=label,n_full=len(base),n_active=len(use),
                  n=len(b),n_regions=b.p0.nunique(),countries=b.orig.nunique(),
                  unique_region_years=len(b.drop_duplicates(["p0","firstH"])),n_cells=b.groupby(K).ngroups))
    agg("diversity",pd.concat(rows,ignore_index=True))
    agg("diversity_scale",scales)
    agg("diversity_support",sample)

if __name__=="__main__":main()
