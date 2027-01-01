"""Sensitivity checks for nonlinear response, differently aggregated profiles and departure risk."""
from predict33 import *
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

def candidate_covars():
    d=pop("analysis").merge(pop("dispersal"),on="index0",validate="1:1")
    return d
def boosted(d,features):
    X=design(d,features)[0][:,1:]
    w=d.w.to_numpy(float);y=d.Au.to_numpy(int)
    g,lab=categories(d.orig)
    out=np.full((1+len(lab),len(y)),np.nan)
    for f,(tr,te,hooks) in enumerate(folds(g,len(lab))):
        model=HistGradientBoostingClassifier(learning_rate=.075,max_iter=40,max_leaf_nodes=7,min_samples_leaf=50,
             l2_regularization=5.,max_bins=48,early_stopping=False,random_state=3276)
        model.fit(X[tr],y[tr],sample_weight=w[tr])
        for i,sel in hooks:out[i,sel]=model.predict_proba(X[sel])[:,1]
    assert np.isfinite(out[0]).all()
    return out
def flex():
    s=Suite("flexible")
    d=balanced(frame());d=selected(d,d.nd_peer.gt(0))
    pred={}
    sets={"base":BASE,"true":BASE+["T"],"expected":BASE+["p_peer"],"joint":BASE+["p_peer","T"],
        "full_expected":BASE+["p_peer","p_weighted"],"full":BASE+["p_peer","p_weighted","T","coverage_two"]}
    with threadpool_limits(limits=1):
        for label,V in sets.items():
            log("boosting",label)
            pred[label]=boosted(d,V)
    metrics,data=summary(d,pred)
    tests=[("true_vs_base","base","true"),("true_vs_expected","expected","true"),
           ("true_over_expected","expected","joint"),("two_measures","full_expected","full")]
    for row in metrics:s.scores.append(dict(spec="boosting",target="Au",**row))
    s.put("boosting",d,"Au",data,tests)
    s.save()
def dep():
    s=Suite("perdeparture")
    d=balanced(get_dep())
    for v in ["local","A","Au","O","confirmed"]:
        s.fit("overlap",d,v,group=False)
        s.save()
def broader():
    s=Suite("beyond_T")
    d=candidate_covars()
    q=balanced(d[d.main&d.placed.eq(1)])
    d=selected(q,q.nd_peer.gt(0))
    esc=BASE+["p_peer","p_weighted"]
    tests=[("weighted_and_binary","expected","both"),("continuous_vs_base","base","full"),("full_over_expected","expected","full"),
           ("additional_measures","both","full")]
    sets={"expected":esc,"both":esc+["T","coverage_two"],"full":esc+["T","coverage_two","coverage","log_n_unlinked","log_distinct","highest_match"],"base":BASE}
    for y in ["Au","A","O","local"]:s.fit("profile_vector",d,y,extra=(sets,tests))
    s.save()
if __name__=="__main__":
    if len(sys.argv)==1 or "boost" in sys.argv:flex()
    if len(sys.argv)==1 or "departure" in sys.argv:dep()
    if len(sys.argv)==1 or "broader" in sys.argv:broader()
