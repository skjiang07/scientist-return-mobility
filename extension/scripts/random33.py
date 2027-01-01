"""Benchmark a uniformly drawn feasible profile, refitting all training sets."""
from predcore33 import *
from donor33 import SCHEMES
N=399
SEED=33800527
def run():
    v=balanced(frame())
    d=selected(v,v.nd_peer.gt(0))
    pool=np.load(PRIV/"falseT.npy")[d.index0,0]
    count=d.nd_peer.to_numpy(int)
    assert np.all((pool>=0).sum(1)==count)
    assert np.allclose((pool>0).sum(1)/count,d.p_peer)
    y=d.Au.to_numpy(float)
    w=d.w.to_numpy(float)
    c,labels=categories(d.orig)
    P=predict(d,"Au",BASE)
    Q=predict(d,"Au",BASE+["T"])
    P0=loss(P,y);Q0=loss(Q,y)
    valid=np.isfinite(P0)
    r=np.arange(len(w));rng=np.random.default_rng(SEED)
    choices=(count*rng.random((N,len(d)))).astype(int)
    avg=np.zeros_like(P0)
    avg_bs=np.zeros_like(P0)
    draws=[];refitdraws=[];std_err=[]
    for it,select in enumerate(choices):
        samp=pool[r,select]
        assert (samp>=0).all()
        d["wrong"]=samp
        px=predict(d,"Au",BASE+["wrong"])
        logscore=loss(px,y)
        B=(px-y)**2
        avg+=logscore/N
        avg_bs+=B/N
        pair=weighted_score((logscore-Q0)*1000,w)
        refitdraws.append(pair)
        draws.append(dict(repeat=it+1,
                    false_vs_base=np.average(P0[0]-logscore[0],weights=w)*1000,
                    true_vs_false=pair[0],fraction_different=np.average(d["T"]!=samp,weights=w),
                    brier_true_vs_false=np.average(B[0]-(Q[0]-y)**2,weights=w)*1000))
        if it in [0,4] or (it+1)%25==0:log("random profiles",it+1,N)
    U=np.array(refitdraws)
    dmap={"base":{"log":P0,"brier":(P-y)**2},"true":{"log":Q0,"brier":(Q-y)**2},
          "random":{"log":avg,"brier":avg_bs}}
    tests=[("true_vs_random","random","true"),("random_vs_base","base","random")]
    main,sub,coun,delta=improvements(d,dmap,tests,group=True)
    agg("draws",draws)
    agg("random_country",coun)
    agg("random_subgroup",sub)
    agg("random_heterogeneity",add_holm(pd.DataFrame(delta),["comparison"]))
    m=agg("random_profile",pd.DataFrame(main).assign(n=len(d),G=len(labels),rounds=N))
    v=m.query("comparison=='true_vs_random' & metric=='log' & weighting=='people'").iloc[0]
    align(U.mean(0)[0],v.value)
    info=[]
    for key in ["true_vs_false","false_vs_base","brier_true_vs_false","fraction_different"]:
        x=np.array([e[key] for e in draws])
        info.append(dict(item=key,n=len(d),repetitions=N,mean=x.mean(),sd=x.std(ddof=1),mcse=x.std(ddof=1)/np.sqrt(N),
                  q025=np.quantile(x,.025),q975=np.quantile(x,.975),fraction_positive=np.mean(x>0)))
    agg("random_summary",info)
    log("random verification",m.query("metric=='log' & weighting=='people'")[["comparison","value","lo","hi","p"]].to_string(index=False))
if __name__=="__main__":run()
