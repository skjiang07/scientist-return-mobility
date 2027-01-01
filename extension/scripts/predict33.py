"""Primary and secondary held-out predictive performance for actual profiles."""
from predcore33 import *
from donor33 import SCHEMES
from paths33 import get_dep

class Suite:
    def __init__(self,name):
        self.name=name
        self.scores=[];self.comp=[];self.sub=[];self.ct=[];self.diff=[]
    def put(self,spec,d,outcome,datas,tests,labels=None,group=False,notes=""):
        info=dict(spec=spec,target=outcome,n=len(d),countries=d.orig.nunique(),notes=notes)
        a,b,c,v=improvements(d,datas,tests,labels,group,outcome if outcome!="joint" else "A")
        for vals,slot in [(a,self.comp),(b,self.sub),(c,self.ct),(v,self.diff)]:
            for row in vals:slot.append({**info,**row})
        e=pd.DataFrame(a)
        log(self.name,spec,outcome,e.query("metric=='log' & weighting=='people'")[["comparison","value","lo","hi"]].round(4).to_string(index=False))
    def fit(self,spec,d,outcome="Au",features=None,peer=None,group=False,lam=1.,train=None,extra=None,notes=""):
        features=BASE if features is None else features
        if peer is None:
            sets=dict(base=features,true=features+["T"])
            tests=[("true_vs_base","base","true")]
        else:
            sets=dict(base=features,true=features+["T"],expected=features+[peer],joint=features+[peer,"T"])
            tests=[("true_vs_base","base","true"),("expected_vs_base","base","expected"),
                   ("true_vs_expected","expected","true"),("true_over_expected","expected","joint")]
        if extra is not None:
            sets,tests=extra
        pred={}
        labels=None
        for nm,cols in sets.items():
            if train is None:pred[nm]=predict(d,outcome,cols,lam)
            else:pred[nm],labels=predict_time(train,d,outcome,cols,lam)
        means,datas=summary(d,pred,outcome,labels)
        for row in means:self.scores.append(dict(spec=spec,target=outcome,lam=lam,**row))
        self.put(spec,d,outcome,datas,tests,labels,group,notes)
        return pred
    def save(self):
        agg(self.name+"_models",self.scores)
        agg(self.name+"_contrasts",self.comp)
        if self.sub:agg(self.name+"_subgroup",self.sub)
        if self.ct:agg(self.name+"_country",self.ct)
        if self.diff:
            p=add_holm(pd.DataFrame(self.diff),["spec","target","comparison","group"])
            agg(self.name+"_heterogeneity",add_holm(p,["spec","target","comparison"],out="p_all_groups"))
def composite(d,p1,p2,suite,spec):
    """Joint loss for D, O, A. P2 includes only local records."""
    local=d.local.to_numpy(bool)
    groups=np.array(sorted(set(d.orig)))
    lg=np.array(sorted(set(d.orig[local])))
    assert set(lg)==set(groups),(lg,groups)
    y=d.local.to_numpy(int);a=d.A.to_numpy(int)
    block={}
    for code in p1:
        ll=loss(p1[code],y)
        ll[:,local]+=loss(p2[code],a[local])
        block[code]={"log":ll}
        suite.scores.append(dict(spec=spec,target="joint",model=code,n=len(d),G=len(groups),lam=1,
             weight=d.w.sum(),logloss=np.average(ll[0],weights=d.w)))
    tests=[("true_vs_base","base","true")]
    if "expected" in p1:tests.extend([("true_vs_expected","expected","true"),("true_over_expected","expected","joint")])
    suite.put(spec,d,"joint",block,tests,groups,True,"D vs local, A vs O among locals")
def primary():
    d=frame();b=balanced(d);q=selected(b,b.nd_peer.gt(0))
    align(len(b),4137)
    stats=[]
    for nm,u in [("t57",b),("t57_peer",q),("all",unit(d)),("all_peer",unit(d[d.nd_peer>0]))]:
        met=standard_stats(u)
        m=u.nd_peer.gt(0)
        a=selected(u,m)
        w=a.w.to_numpy(float)
        values={k:np.average(a[k],weights=w) for k in a if k.startswith("peergap_")}
        vals=dict(sample=nm,**met,matched=len(a),sufficient_two=int((a.nd_peer>1).sum()),
           median_peers=a.nd_peer.median(),any_different=int(((a["T"]-a.p_peer).abs()>0).sum()),
           expected_mismatch=np.average(abs(a["T"]-a.p_peer),weights=w),
           avg_real=np.average(a["T"],weights=w),avg_false=np.average(a.p_peer,weights=w),
           missing_fraction=1-len(a)/len(u),**values)
        stats.append(vals)
    log("coverage",agg("support",stats)[["sample","n","events","matched","any_different","expected_mismatch"]].to_string(index=False))
    agg("solver_check",[check_models(b,"Au",BASE+["T"]),check_models(q,"Au",BASE+["T","p_peer"])])
    s=Suite("primary")
    for nm,u,v in [("t57",b,None),("t57_peer",q,"p_peer")]:
        s.fit(nm,u,group=True,peer=v)
        s.save()
    for nm,u,v in [("t57",b,None),("t57_peer",q,"p_peer")]:
        for y in ["A","O","local"]:
            p=s.fit(nm,u,y,peer=v,group=True)
        t=s.fit(nm+"_given_local",selected(u,u.local.eq(1)),"A",peer=v,group=True)
        composite(u,p,t,s,nm)
        s.save()
    for nm,u,v in [("all",unit(d),None),("all_peer",unit(d[d.nd_peer>0]),"p_peer")]:
        s.fit(nm,u,peer=v,group=True)
        s.save()
    s.save()
def secondary():
    d=frame();b=balanced(d);q=selected(b,b.nd_peer>0)
    s=Suite("secondary")
    for tag in SCHEMES[1:]:
        u=selected(b,b["nd_"+tag]>0)
        if len(u)<150:continue
        s.fit("donor_"+tag,u,peer="p_"+tag)
    s.save()
    for nm,t,v in [("reference",b,None),("peer",q,"p_peer")]:
        for val in [.1,10.]:
            s.fit(nm+"_ridge"+str(val),t,lam=val,peer=v)
        s.fit(nm+"_rich",t,features=EXTENDED,peer=v)
        s.fit(nm+"_no_weights",unit(t),peer=v)
        s.save()
    s.fit("rebalance_peer",balanced(d,restriction=d.nd_peer.gt(0)),peer="p_peer")
    s.fit("two_peers",selected(q,q.nd_peer>=2),peer="p_peer")
    s.fit("one_as_reference",balanced(d,restriction=d.any1.eq(1)))
    s.fit("one_ID_each",balanced(d,restriction=d.oneone.eq(1)))
    s.fit("same_first_host_year",balanced(d,keys=KEY+["firstH"]))
    s.fit("exclude_old_careers",balanced(d,restriction=d.age.between(3,40)))
    s.save()
    for tag,u,feat in [("continuous_comparison",q,BASE),("continuous_all",unit(d[d.nd_peer>0]),BASE)]:
        sets={"base":feat,"true":feat+["coverage_two"],"expected":feat+["p_weighted"],"joint":feat+["p_weighted","coverage_two"]}
        tests=[("continuous_vs_base","base","true"),("continuous_vs_expected","expected","true"),
               ("continuous_over_expected","expected","joint")]
        s.fit(tag,u,extra=(sets,tests))
    for nm,k in [("strong","Tstrong"),("modal","Tmodal"),("any1","any1")]:
        u=balanced(d,var=k)
        s.fit(nm,u,extra=({"base":BASE,"alt":BASE+[k]},[(nm+"_vs_base","base","alt")]))
    s.save()
def times():
    train=frame("early_train");test=frame("later")
    s=Suite("time")
    for tag,f in [("t57",balanced),("all",unit)]:
        a=f(train);b=f(test)
        for y in ["Au","A","O","local"]:
            s.fit(tag+"_forward",b,y,train=a,notes=f"n train {len(a)}")
            if y=="Au":s.fit(tag+"_later_country_out",b,y,group=True)
        t1=selected(a,a.nd_peer>0);t2=selected(b,b.nd_peer>0)
        s.fit(tag+"_peer_forward",t2,peer="p_peer",train=t1,notes=f"n train {len(t1)}")
        s.fit(tag+"_A_given_local_forward",selected(b,b.local.eq(1)),"A",
              train=selected(a,a.local.eq(1)),notes=f"n train {int(a.local.sum())}")
        s.save()
    s.save()
if __name__=="__main__":
    if len(sys.argv)==1 or "primary" in sys.argv:primary()
    if len(sys.argv)==1 or "secondary" in sys.argv:secondary()
    if len(sys.argv)==1 or "time" in sys.argv:times()
