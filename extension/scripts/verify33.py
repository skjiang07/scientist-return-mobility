"""Independent computational checks for the paired models and ordered exposures."""
from predcore33 import *
from paths33 import get_dep,CONTROL
from scipy.optimize import minimize
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss
import duckdb
import hashlib
def diff(name,val,ref,n,how,tol=1e-6):
    delta=float(np.max(np.abs(np.array(val,dtype=float)-np.array(ref,dtype=float))))
    assert delta<=tol,(name,delta,tol)
    return dict(test=name,n=n,method=how,max_abs_diff=delta,tolerance=tol)
def audit_stocks():
    d=pop("analysis")
    org=pd.read_parquet(PEO/"institutions.pq").drop_duplicates("family")[["family","rprimary"]]
    port=pop("port")
    prev=pop("previous")[["index0","family"]].drop_duplicates()
    f=np.load(PRIV/"donors.npy")[:,0]
    i,k=np.where(f>=0)
    donors=pd.DataFrame({"index0":i,"source_index":f[i,k],"choice_id":k})
    own=pd.DataFrame({"index0":d.index0,"source_index":d.index0,"choice_id":-1})
    roster=pd.concat([own,donors],ignore_index=True).merge(d[["index0","p0","firstH"]],on="index0")
    db=duckdb.connect();db.execute("set threads=3;set memory_limit='3GB'")
    for tag,df in [("entities",org),("pi",port),("pairs",roster),("links",prev)]:db.register(tag,df)
    parts=[]
    for year in sorted(d.firstH.unique()):
        v=np.load(RAW/"stocks/main"/(str(year)+".npz"))
        key=v["key"].astype(np.int64)
        stock=pd.DataFrame({"topic":key//131072,"family":key%131072,"authors":v["n"],"ny":v["y"]})
        db.register("units",stock)
        check=db.sql(f"""with active as
             (select rprimary,topic,family from units join entities using(family) where authors>2 and ny>=2),
         person as (select d.index0,d.choice_id,d.p0,t.spec,t.k,t.papers
              from pairs d join pi t on t.index0=d.source_index where d.firstH={int(year)}),
         detail as (select p.index0,p.choice_id,p.spec,max(p.k) as n,max(p.papers) as papers,count(distinct u.family) as eligible
              from person p join active u on p.p0=u.rprimary and p.spec=u.topic
              anti join links l on p.index0=l.index0 and u.family=l.family
              group by p.index0,p.choice_id,p.spec)
         select index0,choice_id,max(case when eligible>=2 then 1 else 0 end) as two,
           sum((eligible>=2)::integer*n)/max(papers) as cov2 from detail group by all""").df()
        parts.append(check)
    db.close()
    valid=roster.merge(pd.concat(parts),on=["index0","choice_id"],how="left",validate="1:1").fillna(0)
    real=valid[valid.choice_id<0].sort_values("index0")
    test=valid[valid.choice_id>=0]
    arr=np.load(PRIV/"falseT.npy")[:,0]
    wrong=arr[test.index0,test.choice_id]
    assert (wrong>=0).all()
    return [diff("true_T",real.two,d["T"],len(d),"independent SQL joins and subtraction",0),
            diff("coverage_two",real.cov2,d.coverage_two,len(d),"independent SQL joins and subtraction"),
            diff("substitute_T",test.two,wrong,len(wrong),"independent SQL joins and subtraction",0)]

def verify_route():
    checks=[]
    for name,u in [("t57",frame()),("departure",get_dep())]:
        b=balanced(u)
        z=b[CONTROL+["T","A","O","local","Au"]].astype(float)
        key=pd.MultiIndex.from_frame(b[KEY]).factorize()[0]
        wt=b.w
        mean=z.mul(wt,axis=0).groupby(key).transform("sum").div(wt.groupby(key).transform("sum"),axis=0)
        z=(z-mean).mul(np.sqrt(wt),axis=0)
        pred=np.linalg.lstsq(z[CONTROL+["T"]].values,z[["A","O","local","Au"]].values,rcond=None)[0][-1]*100
        ref=readtable("wild").query("spec=='reference'") if name=="t57" else readtable("departure_wild").query("pool=='main' and controls=='base'")
        checks.append(diff("slope_"+name,pred,ref.set_index("outcome").value[["A","O","local","Au"]],len(b),"weighted least squares, SVD"))
    return checks

def verify_predict():
    out=[]
    d=balanced(frame())
    for tag,data,models in [("t57",d,{"base":BASE,"true":BASE+["T"]}),("t57_peer",d[d.nd_peer.gt(0)],{
                         "expected":BASE+["p_peer"],"joint":BASE+["p_peer","T"],"true":BASE+["T"]})]:
        ref=readtable("primary_models").query("target=='Au' and spec==@tag").set_index("model")
        w=data.w.to_numpy()
        y=data.Au.to_numpy()
        for label,features in models.items():
            X=pd.concat([data[features],pd.get_dummies(data[["period","field"]].astype(str))],axis=1).astype(float)
            pp=np.full(len(data),np.nan)
            for country in sorted(set(data.orig)):
                keep=data.orig.ne(country).to_numpy()
                cols=[c for c in features if c not in ["T","h0"]]
                m=X.loc[keep,cols].mul(w[keep],axis=0).sum(0)/w[keep].sum()
                s=np.sqrt(((X.loc[keep,cols]-m)**2).mul(w[keep],axis=0).sum(0)/w[keep].sum())
                A=X.copy();A[cols]=(X[cols]-m)/s.where(s>1e-8,1.)
                reg=LogisticRegression(C=1.,solver="newton-cholesky",tol=1.e-10,max_iter=100)
                reg.fit(A[keep],y[keep],sample_weight=w[keep])
                pp[~keep]=reg.predict_proba(A[~keep])[:,1]
            assert np.isfinite(pp).all()
            score=log_loss(y,pp,sample_weight=w)
            log(tag,label,round(score,8))
            out.append(diff(tag+"_"+label,score,ref.loc[label,"logloss"],len(y),"scikit-learn, 25 fitted models",1e-7))
    return out
def verify_nested():
    # This check uses the aggregate likelihood in SciPy without calling the Numba optimizer or its scoring functions.
    out=[]
    r=pop("regional_pre");z=pop("analysis")
    z=z[z.main & z.index0.isin(r.index0)].reset_index(drop=True)
    r=r[r.index0.isin(z.index0)].reset_index(drop=True)
    assert len(z)==3041 and z.B.max()<=2014
    f=pop("sets");f=f[f.index0.isin(z.index0)].reset_index(drop=True)
    ref=readtable("nested_stage").query("group=='all' and mode=='pre' and spec=='main'").set_index("stage")
    for what,data,base,new in [("region",r,["home","distance","logcount","logtotal","logincid","logfield","logknown",
              "logfield_org","peer1","peer2","peer_depth"],["cov1","cov2","depth"]),
             ("organization",f,["logsize","logwidth","logvolume","education","broad","has_field","peerfit"],["ownfit"])]:
        ic,k=pd.factorize(data.index0,sort=True)
        assert np.array_equal(k,z.index0)
        take=np.flatnonzero(data.target_flag==1)
        assert np.array_equal(ic[take],np.arange(len(k)))
        firstidx=np.flatnonzero(np.r_[True,np.diff(ic)!=0])
        for label,features in [("base",base),("extended",base+new)]:
            X=np.ascontiguousarray(data[features].to_numpy(float))
            scores=np.full(len(k),np.nan)
            for ctr in sorted(set(z.orig)):
                fit=z.orig.ne(ctr).to_numpy();iw=fit[ic].astype(float)
                Xactual=X[take[fit]].sum(0)
                def criterion(b,full=False):
                    e=X@b
                    u=e-np.maximum.reduceat(e,firstidx)[ic]
                    x=np.exp(u);sx=np.bincount(ic,x)
                    loss=np.log(sx)-u[take]
                    if full:return loss
                    gradient=(iw*(x/sx[ic]))@X-Xactual+b
                    return loss[fit].sum()+.5*b@b,gradient
                res=minimize(criterion,np.zeros(X.shape[1]),method="BFGS",jac=True,tol=1.e-6)
                assert np.max(abs(res.jac))<.003,(res.message,res.jac)
                scores[~fit]=criterion(res.x,True)[~fit]
            log("independent national likelihood",what,label,float(scores.mean()))
            out.append(diff(what+"_"+label,scores.mean(),ref.loc[what,label],len(k),"SciPy BFGS, 25 country folds",2e-6))
    return out
def missing():
    rows=[]
    for mode in ["main","later"]:
        b=balanced(get_dep(mode))
        e,x,wt=fit(b,controls=CONTROL,outcomes=["local","ambiguous","placed"],check=True)
        pos=e.set_index("outcome").value
        slopes=np.array([wt[b.ambiguous.eq(1)&b["T"].eq(h)].sum() for h in [0,1]])
        frac=np.average(b.local,weights=b.w)/np.average(b.placed,weights=b.w)
        for anchor in [.5,frac]:
            same=pos.local+anchor*pos.ambiguous
            slope=(slopes[1]-slopes[0])/2
            for delta in [-.3,-.2,-.1,0,.1,.2,.3]:
                p0=anchor-delta/2;p1=anchor+delta/2
                assert 0<=min(p0,p1)<=max(p0,p1)<=1
                v=pos.local+slopes[0]*p0+slopes[1]*p1
                align(v,same+delta*slope)
                rows.append(dict(pool=mode,anchor=anchor,gap=delta,prob_low=p0,prob_high=p1,
                      local_effect=v,lower_1_threshold=(-1-same)/slope,upper_1_threshold=(1-same)/slope))
    agg("missing_scenarios",rows)
if __name__=="__main__":
    assert hashlib.sha256((ROOT/"docs/plan.md").read_bytes()).hexdigest()==PLAN
    for label,task in [("stocks",audit_stocks),("slope",verify_route),("pred",verify_predict),("nested",verify_nested)]:
        if len(sys.argv)==1 or label in sys.argv:
            log("verify",label)
            agg("verify_"+label,task())
    missing()
