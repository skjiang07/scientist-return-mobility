"""Conditional-on-destination-place diagnostic. Does a profile identify the actual family?"""
from predcore33 import *
from numba import njit
from scipy.optimize import minimize

CBASE=["logsize","logwidth","logvolume","education","broad","has_field"]
# The peer profile is also evaluated in the recipient's region, after their own link exclusions.
OPTIONS={"standard":("peerfit","ownfit"),"same_org":("peer_same_org","ownfit"),
        "same_year":("peer_same_year","ownfit"),"tight":("peer_tight","ownfit"),
        "diff_org":("peer_diff_org","ownfit"),"dominant_field":("samefield_peer","ownfit")}
class Cases:
    def __init__(self):
        self.e=pop("choices").set_index("index0").sort_index()
        self.f=pop("sets")
        self.f["is_active"]=self.f.logsize.gt(0)
        self.t57=set(balanced(frame()).index0)
    def pick(self,route="Au",pool="main",rule="standard"):
        e=self.e
        m=(e.route==route)&e.supported
        if pool=="train":m &=e.B.le(2009)&e.k.le(5)
        elif pool!="both":m &= e.pool.eq(pool)
        if rule=="one_ID":m &=e.single_id
        if rule=="confirmed_twice":m &=e.same_id_two.eq(1)
        if rule=="t57":m &=e.index.isin(self.t57)
        comparator,owner=OPTIONS.get(rule,OPTIONS["standard"])
        x=self.f
        selected=x.index0.isin(e.index[m])&x[comparator].notna()
        if rule=="no_contact":selected&=x.hascontact.eq(0)
        if rule=="strong_set":selected&=x.hasstrong.eq(1)
        if rule=="active_size":selected&=x.is_active
        if rule=="in_field":selected&=x.has_field.eq(1)
        if rule=="subfield":selected&=x.subfit.gt(0)
        f=x.loc[selected].copy()
        sizes=f.groupby("index0").target_flag.agg(["sum","size"])
        keep=sizes.index[(sizes["sum"]==1)&(sizes["size"]>=2)]
        f=f.loc[f.index0.isin(keep)].reset_index(drop=True)
        f["own"]=f[owner];f["peer"]=f[comparator]
        z=e.loc[keep].reset_index()
        assert np.array_equal(z.index0,f.index0.drop_duplicates())
        assert f.index0.is_monotonic_increasing
        return z,f
def margins(z,f):
    idx=f.index0.to_numpy()
    starts=np.r_[0,1+np.flatnonzero(np.diff(idx))]
    n=np.diff(np.r_[starts,len(f)])
    targ=np.flatnonzero(f.target_flag.values)
    assert np.array_equal(idx[targ],z.index0)
    out={}
    for k in ["own","peer"]:
        x=f[k].to_numpy()
        target=x[targ]
        other=(np.add.reduceat(x,starts)-target)/(n-1)
        score=(np.repeat(target,n)-x)
        win=1.*(score>1e-9)+.5*(np.abs(score)<=1e-9)
        out[k+"_target"]=100*target
        out[k+"_other"]=100*other
        out[k+"_net"]=100*(target-other)
        out[k+"_rank"]=100*(np.add.reduceat(win,starts)-.5)/(n-1)
        out[k+"_any"]=100.*(target>0)
    for nm in ["target","other","rank","net","any"]:
        out["delta_"+nm]=out["own_"+nm]-out["peer_"+nm]
    return pd.DataFrame(out)
def univariate(x,c,weights=None):
    ix,labels=categories(c)
    w=np.ones(len(x)) if weights is None else np.asarray(weights)
    wv=np.bincount(ix,w*x);wt=np.bincount(ix,w)
    val=wv.sum()/wt.sum()
    drops=pd.Series((wv.sum()-wv)/(wt.sum()-wt),index=labels)
    return val,drops
def describe():
    C=Cases();rows=[];grows=[];country=[];contrast_rows=[];stored={};ff=[]
    for r in ["Au","Du"]:
        for pool in ["main","later"]:
            for rule in ["standard","same_org","same_year","dominant_field","diff_org","one_ID","confirmed_twice",
                        "in_field","subfield","tight","no_contact","strong_set","active_size","t57"]:
                if r=="Du" and rule=="t57":continue
                if pool=="later" and rule not in ["standard","no_contact","same_org","in_field"]:continue
                z,f=C.pick(r,pool,rule)
                if len(z)<50 or z.orig.nunique()<7:continue
                m=margins(z,f)
                info=dict(route=r,pool=pool,rule=rule,n=len(z),countries=z.orig.nunique(),alternatives=len(f))
                for key in m:
                    val,dd=univariate(m[key],z.orig)
                    rows.append(dict(**info,metric=key,**jack(val,dd,dd.index)))
                    if rule in ["standard","no_contact"]:
                        stored[r,pool,rule,key]=(val,dd)
                if rule!="standard":continue
                weights=1/z.groupby("orig").a.transform("size")
                for key in ["delta_net","delta_target","delta_rank"]:
                    val,dd=univariate(m[key],z.orig,weights)
                    rows.append(dict(**{**info,"rule":"country_equal"},metric=key,**jack(val,dd,dd.index)))
                if pool!="main":continue
                for name in ["dom","period","h0","orig"]:
                    labels=remap(z,name)
                    for lab,idx in z.groupby(labels).groups.items():
                        u=z.loc[idx];key="delta_net"
                        if name=="orig":
                            country.append(dict(route=r,origin=lab,n=len(u),
                                      delta_net=m.loc[idx,key].mean() if len(idx)>=10 else np.nan))
                            continue
                        if len(idx)<40 or u.orig.nunique()<6:continue
                        val,dd=univariate(m.loc[idx,key],u.orig)
                        grows.append(dict(route=r,group=name,level=lab,n=len(u),countries=u.orig.nunique(),
                                       metric=key,**jack(val,dd,dd.index)))
                        stored[r,name,lab,key]=val,dd
    for pool in ["main","later"]:
        for rule in ["standard","no_contact"]:
            for k in ["delta_net","delta_target","delta_rank"]:
                a=("Au",pool,rule,k);b=("Du",pool,rule,k)
                if a in stored and b in stored:
                    contrast_rows.append(dict(sample=pool,rule=rule,metric=k,**contrast(*stored[a],*stored[b])))
    agg("choice_descriptive",rows);agg("choice_subgroup",grows);agg("choice_country",country)
    agg("choice_difference",contrast_rows)
    for name in ["dom","period","h0"]:
        for r in ["Au","Du"]:
            targets=[itm for itm in stored if itm[0]==r and itm[1]==name]
            for a,b in itertools.combinations(targets,2):
                ff.append(dict(group=name,route=r,left=a[2],right=b[2],**contrast(*stored[a],*stored[b])))
    agg("choice_heterogeneity",add_holm(pd.DataFrame(ff),["route"]))
    v=pd.DataFrame(rows)
    log(v.query("rule=='standard' and metric in ('own_target','peer_target','delta_net','delta_rank')")[["pool","route","n","metric","value","lo","hi"]].round(2).to_string(index=False))

@njit(cache=True)
def evaluate(theta,X,starts,hit,active,derivs=True):
    # Conditional likelihood. One outcome per set. Keep all computations in double precision.
    k=len(theta);n=len(hit)
    grad=np.zeros(k);hess=np.zeros((k,k))
    obj=0.;avg=np.zeros(k);sub=np.zeros((k,k))
    eta=np.zeros(len(X))
    for a in range(n):
        if not active[a]:continue
        lo=starts[a];hi=starts[a+1];best=-1.e100
        for j in range(lo,hi):
            q=0.
            for t in range(k):q+=theta[t]*X[j,t]
            eta[j]=q
            if q>best:best=q
        obj+=best-eta[hit[a]]
        s=0.
        for j in range(lo,hi):
            eta[j]=np.exp(eta[j]-best)
            s+=eta[j]
        obj+=np.log(s)
        if derivs:
            avg[:]=0.;sub[:,:]=0.
            for j in range(lo,hi):
                p=eta[j]/s
                for t in range(k):
                    v=p*X[j,t];avg[t]+=v
                    for l in range(t+1):sub[t,l]+=v*X[j,l]
            for t in range(k):
                grad[t]+=avg[t]-X[hit[a],t]
                for l in range(t+1):
                    hess[t,l]+=sub[t,l]-avg[t]*avg[l]
    for l in range(k):
        obj+=theta[l]**2/2
        grad[l]+=theta[l]
        hess[l,l]+=1.
        for j in range(l):hess[j,l]=hess[l,j]
    return obj,grad,hess
def fitcl(x,starts,targ,included,init=None):
    theta=np.zeros(x.shape[1])
    if init is not None:theta[:]=init
    else:theta[0]=.5;theta[1]=.25
    for _ in range(35):
        obj,g,H=evaluate(theta,x,starts,targ,included,True)
        step=np.linalg.solve(H,g)
        change=step@g
        if change<1e-13:return theta-step
        a=1.
        if change>.01:
            while a>1.e-7:
                loss=evaluate(theta-step*a,x,starts,targ,included,False)[0]
                if loss<=obj-.001*change*a:break
                a*=.5
        theta-=a*step
    assert np.max(abs(g))<1e-5,(obj,np.max(abs(g)))
    return theta
def matrices(z,f,cols):
    X=np.ascontiguousarray(f[cols].to_numpy(float))
    assert np.isfinite(X).all()
    start=np.r_[0,np.cumsum(f.groupby("index0").size())].astype(np.int64)
    hit=np.flatnonzero(f.target_flag.values).astype(np.int64)
    assert len(hit)==len(z) and np.all((hit>=start[:-1])&(hit<start[1:]))
    return X,start,hit
def setloss(X,start,hit,b,idx):
    """Vectorized held-out log score, top-1 fractional tie break, and target probability."""
    n=np.diff(start)
    eta=X@b
    best=np.maximum.reduceat(eta,start[:-1])
    center=eta-np.repeat(best,n)
    denom=np.add.reduceat(np.exp(center),start[:-1])
    L=np.log(denom)-center[hit]
    top=(abs(center[hit])<1.e-10)/np.add.reduceat((abs(center)<1.e-10).astype(int),start[:-1])
    return np.column_stack([L[idx],top[idx],np.exp(-L[idx])])
def independent(z,f,cols,save_as):
    # Separate vectorized formula and optimizer for the first held-out fit.
    X,s,h=matrices(z,f,cols)
    take=(z.orig!=z.orig.mode().iat[0]).to_numpy()
    coef=fitcl(X,s,h,take)
    def obj(b):
        eta=X@b
        n=np.diff(s)
        mx=np.maximum.reduceat(eta,s[:-1])
        u=np.exp(eta-np.repeat(mx,n));a=np.add.reduceat(u,s[:-1]);p=u/np.repeat(a,n)
        v=np.log(a)+mx-eta[h]
        grad=X.T@(np.repeat(take,n)*p)-X[h[take]].sum(0)+b
        return v[take].sum()+b@b/2,grad
    res=minimize(obj,np.zeros(X.shape[1]),method="BFGS",jac=True,tol=1e-8)
    err=max(abs(coef-res.x))
    assert err<1e-4,(err,res.message)
    return dict(test=save_as,n=len(z),max_abs_slope_diff=err,gradient_error=max(abs(obj(coef)[1])))
def run_model(z,f,cols,time=False,test=None):
    x,s,h=matrices(z,f,cols)
    if not time:test=(z,f)
    te,ff=test
    labels=sorted(set(z.orig)|set(te.orig))
    g=pd.Categorical(z.orig,categories=labels).codes
    G=len(labels)
    V=np.full((G+1,len(te),3),np.nan)
    if not time:
        for tr,te_bool,hooks in folds(g,G):
            b=fitcl(x,s,h,tr)
            u=setloss(x,s,h,b,slice(None))
            for i,ind in hooks:V[i,ind]=u[ind]
    else:
        a,t,l=matrices(te,ff,cols)
        for i,name in enumerate(["(all)"]+labels):
            tr=z.orig.ne(name).to_numpy()
            ind=te.orig.ne(name).to_numpy()
            b=fitcl(x,s,h,tr)
            V[i,ind]=setloss(a,t,l,b,ind)
    for i,lab in enumerate(["(all)"]+labels):
        assert np.array_equal(np.isfinite(V[i,:,0]),te.orig.ne(lab).to_numpy())
    return V,labels

def evaluate_stage(route,rule):
    C=Cases()
    timecheck=rule=="time"
    cur_rule="standard" if timecheck else rule
    z,f=C.pick(route,"train" if timecheck else "main",cur_rule)
    te,ff=C.pick(route,"later",cur_rule) if timecheck else (z,f)
    log("choice prediction",route,rule,len(z),len(te),len(f))
    rows=[];pred={};mets=[];grps=[];dels=[];countries=[]
    tests=[("true_over_peer","expected","joint")]
    sets={"expected":CBASE+["peer"],"joint":CBASE+["peer","own"]}
    if rule=="standard":
        sets.update({"base":CBASE,"true":CBASE+["own"]})
        tests.extend([("true_vs_base","base","true"),("true_vs_peer","expected","true")])
        check=independent(z,f,sets["joint"],route)
        agg("choice_solver_"+route,[check])
    if rule=="subfield_control":
        sets={"expected":CBASE+["peer","subfit"],"joint":CBASE+["peer","subfit","own"]}
    spec=route+"_"+rule
    for tag,v in sets.items():
        log("fit",spec,tag)
        P,labels=run_model(z,f,v,timecheck,(te,ff))
        pred[tag]=P
        mets.append(dict(route=route,rule=rule,method=tag,train_pool=len(z),n=len(te),G=te.orig.nunique(),
            negative_log_prob=P[0,:,0].mean(),top_one=P[0,:,1].mean()*100,prob_observed=P[0,:,2].mean()*100))
    for name,ref,add in tests:
        for j,k in enumerate(["log","top_one","prob_observed"]):
            gain=(pred[add][:,:,j]-pred[ref][:,:,j])*(-1000. if j==0 else 100.)
            for weighting,w in [("people",np.ones(len(te))),("countries",1/te.groupby("orig").a.transform("size").to_numpy())]:
                est=weighted_score(gain,w)
                rows.append(dict(route=route,rule=rule,n=len(te),countries=te.orig.nunique(),
                                 comparison=name,metric=k,weighting=weighting,**jack(est[0],est[1:],labels)))
                if weighting=="people":
                    dels.extend(dict(route=route,rule=rule,comparison=name,metric=k,omit=code,pooled=est[0],estimate=p)
                                     for code,p in zip(labels,est[1:]))
            if name!="true_over_peer" or j or rule!="standard":continue
            for key in ["orig","dom","period","h0"]:
                groups=remap(te,key)
                for level in sorted(set(groups)):
                    m=(groups==level).to_numpy()
                    if key=="orig":
                        countries.append(dict(route=route,origin=level,n=m.sum(),gain=gain[0,m].mean() if m.sum()>=10 else np.nan))
                    elif m.sum()>=40 and te.orig[m].nunique()>=6:
                        est=weighted_score(gain,m.astype(float))
                        grps.append(dict(route=route,group=key,level=level,n=m.sum(),countries=te.orig[m].nunique(),
                                         **jack(est[0],est[1:],labels)))
    for nm,records in [("effects",rows),("performance",mets),("delete",dels),("strata",grps),("bycountry",countries)]:
        if records:pd.DataFrame(records).to_csv(PRIV/("cl_"+nm+"_"+spec+".csv"),index=False)
    log(spec,pd.DataFrame(rows).query("comparison=='true_over_peer' and weighting=='people'")[["metric","value","lo","hi"]].round(3).to_string(index=False))
def collate():
    for nm in ["effects","performance","delete","strata","bycountry"]:
        files=sorted(PRIV.glob("cl_"+nm+"_*.csv"))
        tt=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
        agg("conditional_"+nm,tt)
        if nm=="delete":
            refs=[]
            for key,idx in tt.groupby(["rule","comparison","metric"]).groups.items():
                a=tt.loc[idx]
                if a.route.nunique()!=2:continue
                x=a[a.route=="Au"].set_index("omit")
                y=a[a.route=="Du"].set_index("omit")
                refs.append(dict(rule=key[0],comparison=key[1],metric=key[2],**contrast(
                      x.pooled.iloc[0],x.estimate,y.pooled.iloc[0],y.estimate)))
            if refs:agg("conditional_route_contrast",refs)
if __name__=="__main__":
    if sys.argv[1]=="describe":describe()
    elif sys.argv[1]=="collect":collate()
    elif sys.argv[1] in ["Au","Du"]:
        for spec in sys.argv[2:]:evaluate_stage(sys.argv[1],spec)
    else:raise ValueError(sys.argv)
