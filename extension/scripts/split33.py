"""Directly compare held-out information at different levels for the same people."""
from choice33 import *
RBASE=["home","distance","logcount","logtotal","logincid","logfield","logknown","logfield_org","peer1","peer2","peer_depth"]
ROWN=["cov1","cov2","depth"]

def scorelevels(d,stages,info,labels,contrasts,grouping=False):
    w=d.w.to_numpy(float)
    groups=[("all","all",w),("equal_country","all",(d.w/d.groupby("orig").w.transform("sum")).values)]
    if grouping:
        for key in ["period","dom","h0"]:
            grp=remap(d,key)
            for level in grp.unique():
                use=(grp==level).to_numpy()
                if use.sum()>=45 and d.loc[use,"orig"].nunique()>=6:
                    groups.append((key,level,w*use))
    rows=[];compares=[]
    for group,level,weight in groups:
        stats={}
        ctx=dict(**info,group=group,level=level,n=int((weight>0).sum()),countries=d.orig[weight>0].nunique())
        for stage,(p,q) in stages.items():
            base=weighted_score(p,weight);new=weighted_score(q,weight)
            gain=1000*(base-new)
            if min(base)<=1e-10:continue
            frac=gain*.1/base
            stats[stage]=(gain,frac)
            rr=jack(frac[0],frac[1:],labels)
            rows.append(dict(**ctx,stage=stage,base=base[0],extended=new[0],**jack(gain[0],gain[1:],labels),
                        relative_pct=frac[0],rel_lo=rr["lo"],rel_hi=rr["hi"]))
        for left,right in contrasts:
            if left not in stats or right not in stats:continue
            for score,z in zip(["per1000","relative_pct"],[0,1]):
                v=stats[left][z]-stats[right][z]
                compares.append(dict(**ctx,left=left,right=right,scale=score,**jack(v[0],v[1:],labels)))
    return rows,compares
def first_split():
    q=balanced(frame())
    out=[];cc=[]
    for name,d,base in [("t57",q,BASE),("t57_peer",selected(q,q.nd_peer.gt(0)),BASE+["p_peer"])]:
        labels=sorted(d.orig.unique())
        m=d.local.eq(1).to_numpy()
        local=selected(d,m)
        assert set(d.orig)==set(local.orig)
        P=[];Q=[]
        for columns in [base,base+["T"]]:
            P.append(loss(predict(d,"local",columns),d.local.to_numpy()))
            prob=loss(predict(local,"A",columns),local.A.to_numpy())
            whole=P[-1]*0.
            whole[:,m]=prob
            Q.append(whole)
        L=[p+q for p,q in zip(P,Q)]
        a,c=scorelevels(d,{"local":P,"A_given_local_weighted":Q,"all_paths":L},dict(sample=name),labels,
                             [("A_given_local_weighted","local")],True)
        out.extend(a);cc.extend(c)
    log(agg("route_information",out).query("group=='all'")[["sample","stage","value","lo","hi","relative_pct"]].round(3).to_string(index=False))
    agg("route_information_contrast",cc)

def region_fit(z,r,cols,timecheck=False,test=None):
    x,s,h=matrices(z,r,cols)
    if not timecheck:test=(z,r)
    te,ff=test
    x2,s2,h2=matrices(te,ff,cols) if timecheck else (x,s,h)
    home=np.flatnonzero(ff.home.to_numpy())
    assert len(home)==len(te) and (ff.index0.to_numpy()[home]==te.index0.to_numpy()).all()
    labels=sorted(set(z.orig)|set(te.orig))
    g=pd.Categorical(z.orig,categories=labels).codes
    G=len(labels)
    A=np.full((G+1,len(te)),np.nan);B=A.copy()
    def score(tr,hooks):
        b=fitcl(x,s,h,tr)
        ll=setloss(x2,s2,h2,b,slice(None))[:,0]
        phome=setloss(x2,s2,home,b,slice(None))[:,2]
        lh=loss(phome,te.local.to_numpy())
        assert np.allclose(ll[te.local==1],lh[te.local==1],rtol=1e-6,atol=1.e-6)
        assert np.all(ll+1e-7>=lh)
        for i,ind in hooks:A[i,ind]=ll[ind];B[i,ind]=lh[ind]
    if not timecheck:
        for tr,te_bool,hooks in folds(g,G):score(tr,hooks)
    else:
        for i,name in enumerate(["(all)"]+labels):
            score(z.orig.ne(name).to_numpy(),[(i,te.orig.ne(name).to_numpy())])
    for i,name in enumerate(["(all)"]+labels):
        assert np.array_equal(np.isfinite(A[i]),te.orig.ne(name).to_numpy())
    return A,B,labels
def gather(C,mode,pool):
    r=pop("regional_"+mode)
    if mode=="wide":
        z=C.e.reset_index()
        z=z[z.single_group&z.peer]
        if pool=="train":z=z[z.B.le(2009)&z.k.le(5)]
        else:z=z[z.pool.eq(pool)]
        z=unit(z.sort_values("index0"))
        f=pop("sets_wide")
        f=f[f.index0.isin(z.index0)].sort_values(["index0","family"]).reset_index(drop=True)
        f["peer"]=f.peerfit;f["own"]=f.ownfit
        r=r[r.index0.isin(z.index0)].reset_index(drop=True)
        assert np.array_equal(z.index0,f.index0.drop_duplicates()) and np.array_equal(z.index0,r.index0.drop_duplicates())
        assert f.peer.notna().all()
        return z,r,f
    q=[C.pick(route,pool,"standard" if mode=="pre" else "no_contact") for route in ["Au","Du"]]
    z=pd.concat([k[0] for k in q],ignore_index=True)
    f=pd.concat([k[1] for k in q],ignore_index=True)
    z=unit(z[z.index0.isin(r.index0)].sort_values("index0"))
    f=f[f.index0.isin(z.index0)].sort_values(["index0","family"]).reset_index(drop=True)
    r=r[r.index0.isin(z.index0)].reset_index(drop=True)
    assert np.array_equal(z.index0,f.index0.drop_duplicates()) and np.array_equal(z.index0,r.index0.drop_duplicates())
    return z,r,f

def spatial(mode,tag):
    C=Cases()
    timecheck=tag=="time"
    z,r,f=gather(C,mode,"train" if timecheck else "main")
    te,rr,ff=gather(C,mode,"later") if timecheck else (z,r,f)
    log(mode,tag,"nested transport",len(z),len(te),len(r),len(f))
    P=[];U=[];Q=[];S=[];H=[]
    for real in [False,True]:
        orgcols=CBASE+["peer"]+(["subfit"] if tag=="subfield" else [])+(["own"] if real else [])
        if mode=="wide":orgcols+=["outside","outside_count"]
        regcols=RBASE+(ROWN if real else [])
        log("regional stage",mode,tag,real)
        key=mode+"_"+("time" if timecheck else "main")+"_"+("enhanced" if real else "baseline")
        if (PRIV/("region_"+key+".npz")).exists():
            with np.load(PRIV/("region_"+key+".npz")) as data:
                reg=data["reg"];hc=data["hc"];labels=data["labels"].tolist()
                assert np.array_equal(data["check"],te.index0)
        else:
            reg,hc,labels=region_fit(z,r,regcols,timecheck,(te,rr))
            np.savez(PRIV/("region_"+key+".npz"),check=te.index0,reg=reg,hc=hc,labels=np.array(labels,dtype="U20"))
        log("institutional stage",mode,tag,real)
        V,labs=run_model(z,f,orgcols,timecheck,(te,ff))
        assert labels==labs
        P.append(reg);Q.append(V[:,:,0]);S.append(hc);H.append(reg-hc)
        U.append(reg+V[:,:,0])
    if tag=="main":
        np.savez(PRIV/("score_"+mode+".npz"),index0=te.index0.to_numpy(),labels=np.array(labels,dtype="U20"),
            region=np.stack(P),organization=np.stack(Q),home=np.stack(S))
    total={"region":P,"organization":Q,"joint":U,"home":S,"other_region_weighted":H}
    out,contr=scorelevels(te,total,dict(mode=mode,spec=tag,train_pool=len(z)),labels,
        [("organization","region"),("organization","home"),("other_region_weighted","home")],
        grouping=(not timecheck and tag=="main"))
    for suffix,items in [("stage",out),("contrast",contr)]:
        pd.DataFrame(items).to_csv(PRIV/("spatial_"+suffix+"_"+mode+"_"+tag+".csv"),index=False)
    log(pd.DataFrame(out).query("group=='all'")[["stage","n","value","lo","hi","p","relative_pct"]].round(3).to_string(index=False))
    log(pd.DataFrame(contr).query("group=='all' and right=='region'")[["left","right","scale","value","lo","hi","p"]].round(3).to_string(index=False))
def collect():
    for kind in ["stage","contrast"]:
        tab=pd.concat([pd.read_csv(p) for p in sorted(PRIV.glob("spatial_"+kind+"_*.csv"))],ignore_index=True)
        agg("nested_"+kind,tab)
if __name__=="__main__":
    if sys.argv[1]=="paths":first_split()
    elif sys.argv[1]=="collect":collect()
    else:
        for tag in sys.argv[2:]:spatial(sys.argv[1],tag)
