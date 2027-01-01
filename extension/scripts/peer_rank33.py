"""Diagnostic for the effects of averaging profiles on ties. No fitted model."""
from choice33 import *
from choice_data33 import coverage_matrix
from scipy.sparse import csr_matrix
def rawrank(v,hit):
    d=v[:,hit,None]-v
    win=1.*(d>1e-9)+.5*(abs(d)<=1.e-9)
    return (win.sum(1)-.5)/(v.shape[1]-1)
def rank():
    choices=pop("choices")
    ids=choices[choices.qualifies].set_index("index0")
    f=pop("sets");data=f[f.index0.isin(ids.index)]
    data=data.merge(ids.firstH,on="index0")
    portfolio=coverage_matrix(pop("analysis"))
    donors=np.load(PRIV/"donors.npy")[:,0]
    units=pd.read_parquet(PEO/"institutions.pq").family.max()+1
    results=[]
    for y,g in data.groupby("firstH"):
        with np.load(RAW/"stocks/main"/(str(y)+".npz")) as z:
            keep=(z["n"]>=3)&(z["y"]>=2);keys=z["key"][keep]
            mat=csr_matrix((np.ones(len(keys)),(keys&131071,keys>>17)),shape=(units,8192))
        for i,h in g.groupby("index0"):
            u=donors[i]
            Q=portfolio[np.r_[i,u[u>=0]]]
            val=(Q@mat[h.family.to_numpy()].T).toarray()
            m=val[1:].mean(0)
            assert np.max(abs(m-h.peerfit.to_numpy()))<1e-6
            assert np.max(abs(val[0]-h.ownfit.to_numpy()))<1e-6
            scores=np.vstack([val,m]);j=np.flatnonzero(h.target_flag)[0]
            wc=rawrank(scores,j)
            ties=(((abs(scores-scores[:,j,None])<=1e-9).sum(1)-1)/(val.shape[1]-1))
            result={"index0":i}
            for k,v in [("rank",wc),("ties",ties),("any_at_target",(scores[:,j]>0).astype(float))]:
                result[k+"_own"]=v[0]*100
                result[k+"_one"]=v[1:-1].mean()*100
                result[k+"_average"]=v[-1]*100
                result[k+"_own_minus_one"]=(v[0]-v[1:-1].mean())*100
                result[k+"_own_minus_average"]=(v[0]-v[-1])*100
            results.append(result)
    t=pd.DataFrame(results).set_index("index0");metrics=t.columns.tolist()
    out=[]
    for (pool,route),h in t.join(ids[["pool","route","orig"]]).groupby(["pool","route"]):
        for metric in metrics:
            x,v=univariate(h[metric].values,h.orig)
            out.append(dict(pool=pool,route=route,n=len(h),metric=metric,**jack(x,v,v.index)))
    r=agg("single_profile_ranks",out)
    log(r.query("pool=='main' and route=='Au'")[["metric","value","lo","hi"]].round(3).to_string(index=False))
if __name__=="__main__":rank()
