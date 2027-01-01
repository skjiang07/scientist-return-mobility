"""Does the individual-level predictive comparison generalize across countries, domain and era?"""
from split33 import *
def main():
    tests=[];dist=[];reg=[];loo=[];d=pop("analysis")
    primary=readtable("nested_stage")
    for mode in ["pre","extended","wide"]:
        with np.load(PRIV/("score_"+mode+".npz")) as f:
            z=d.set_index("index0").loc[f["index0"]].reset_index()
            lab=f["labels"]
            gains={k:(f[k][0]-f[k][1])*1000 for k in ["organization","region","home"]}
            gbase={k:f[k][0] for k in ["organization","region","home"]}
        gains["joint"]=gains["organization"]+gains["region"]
        gains["other_region_weighted"]=gains["region"]-gains["home"]
        gains["org_minus_reg"]=gains["organization"]-gains["region"]
        gains["org_minus_home"]=gains["organization"]-gains["home"]
        for k,v in gains.items():
            valid=weighted_score(v,np.ones(len(z)))
            if not k.startswith("org_"):
                record=primary.query("mode==@mode and spec=='main' and group=='all' and stage==@k").iloc[0]
                align(valid[0],record.value)
                align([valid[1:].min(),valid[1:].max()],[record.loo_min,record.loo_max])
            for j,c in enumerate(lab):
                ix=(z.orig==c).to_numpy()
                loo.append(dict(mode=mode,stage=k,origin=c,n=int(ix.sum()),all=valid[0],without=valid[1+j],
                         mean_gain=v[0,ix].mean() if ix.sum()>=10 else np.nan,
                         gain_sign=np.sign(v[0,ix].mean()) if ix.sum()>=10 else np.nan))
            vals=v[0];lower,upper=np.quantile(vals,[.01,.99])
            counts=np.array([vals[z.orig==c].mean() for c in lab])
            adj=np.clip(vals,lower,upper)
            dist.append(dict(mode=mode,stage=k,n=len(z),countries=len(lab),countries_positive=sum(counts>0),
                  countries_unequal=sum(abs(counts)>1e-8),positive=(vals>1e-9).mean(),zero=(abs(vals)<=1.e-9).mean(),
                  mean=vals.mean(),median=np.median(vals),p10=np.quantile(vals,.1),p90=np.quantile(vals,.9),
                  winsor_01_99=adj.mean(),lowest_loo=valid[1:].min(),highest_loo=valid[1:].max()))
            if mode!="pre":continue
            for g in ["dom","period","h0"]:
                groups=remap(z,g)
                dd={}
                for level in sorted(set(groups)):
                    mask=(groups==level).to_numpy()
                    if mask.sum()<40 or z.orig[mask].nunique()<6:continue
                    dd[level]=weighted_score(v,mask.astype(float))
                    a=dd[level]
                    reg.append(dict(group=g,level=level,n=mask.sum(),countries=z.orig[mask].nunique(),stage=k,**jack(a[0],a[1:],lab)))
                for left,right in itertools.combinations(dd,2):
                    val=dd[left]-dd[right]
                    tests.append(dict(group=g,left=left,right=right,stage=k,**jack(val[0],val[1:],lab)))
    agg("nested_by_country",loo)
    a=agg("nested_dispersion",dist)
    agg("nested_subgroups",reg)
    t=add_holm(pd.DataFrame(tests),["group","stage"])
    agg("nested_heterogeneity",add_holm(t,["stage"],out="p_over_groups"))
    log(a.query("mode=='pre'")[["stage","countries_positive","countries","mean","median","positive","winsor_01_99","lowest_loo","highest_loo"]].round(3).to_string(index=False))
    log(t[t.p_holm<.05][["group","left","right","stage","value","p","p_holm"]].round(4).to_string(index=False))
if __name__=="__main__":main()
