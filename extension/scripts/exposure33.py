"""Rebuild personal and regional coverage from pre-host institutional output."""
from common33 import *
from donor33 import SCHEMES,LIMIT
from collections import Counter,defaultdict
from scipy.sparse import csr_matrix
def stock(y,fr,nf,fc,mode="main"):
    with np.load(RAW/"stocks"/mode/(str(y)+".npz")) as z:
        key=z["key"];n=z["n"];q=z["y"]
        ok=(n>=3)&(q>=2)
        topic=key[ok]>>17;family=key[ok]&131071
        strong=(n[ok]>=8)&(q[ok]>=3)
        n=n[ok].astype(float)
    nr=int(fr.max()+1)
    reg=fr[family];country=fc[family];nt=8192
    U=csr_matrix((np.ones(len(family)),(family,topic)),shape=(nf,nt))
    assert U.nnz==len(family)
    broad=np.bincount(family,minlength=nf)
    nr_org=np.bincount(fr[broad>0],minlength=nr)
    incidence=np.bincount(reg,minlength=nr)
    topic_reg=csr_matrix((np.ones(len(reg)),(reg,topic)),shape=(nr,nt))
    richness=np.diff(topic_reg.indptr)
    def regsq(arr):
        return np.array(arr.power(2).sum(axis=1)).ravel()
    eff=incidence.astype(float)**2/np.maximum(1,regsq(topic_reg))
    normalized=csr_matrix((1/np.sqrt(broad[family]),(reg,topic)),shape=(nr,nt))
    cos=np.divide(regsq(normalized)-nr_org,np.maximum(1,nr_org*(nr_org-1)))
    div=np.where(nr_org>=2,1-cos,np.nan)
    assert np.all((np.isnan(div))|((div>=-1e-6)&(div<=1+1e-6)))
    width=np.bincount(family,weights=n,minlength=nf)**2 / np.maximum(1,np.bincount(family,weights=n*n,minlength=nf))
    mean_width=np.bincount(fr,weights=width,minlength=nr)/np.maximum(nr_org,1)
    ewidth=np.bincount(fr,weights=np.log2(np.maximum(1,width)),minlength=nr)/np.maximum(nr_org,1)
    breadth={"nqual":nr_org,"incidence":incidence,"effective":eff,"richness":richness,
             "reg_eff":np.log2(np.maximum(1,eff)),"reg_rich":np.log2(np.maximum(1,richness)),
             "reg_div":div*10,"reg_width":np.log2(np.maximum(1,mean_width)),
             "avg_log_width":ewidth,"log_nqual":np.log1p(nr_org),"log_inc":np.log1p(incidence)}
    region=defaultdict(set);high=defaultdict(set)
    for r,t,f,b in zip(reg.tolist(),topic.tolist(),family.tolist(),strong.tolist()):
        region[r,t].add(f)
        if b:high[r,t].add(f)
    national=np.bincount(country*nt+topic,minlength=(fc.max()+1)*nt).reshape(-1,nt)
    return region,high,national,breadth,broad,width

def main():
    d=pop("data")
    assert d.index.equals(pd.Index(d.index0))
    v=pop("port");pre=pop("pre");old=pop("old");prev=pop("previous")
    profiles=defaultdict(list)
    for i,t,k,ns,ni,pa,w in v.itertuples(index=False,name=None):
        profiles[i].append((t,w,k,ns,ni))
    papers=set(pre.index0)
    assert papers==set(profiles)
    pre_org=prev.groupby("index0").family.agg(set).to_dict()
    former=old.groupby("index0").family.agg(set).to_dict()
    assert all(f.issubset(pre_org.get(i,set())) for i,f in former.items())
    entities=pd.read_parquet(PEO/"institutions.pq",columns=["family","rprimary","cc"])
    grouped=entities.groupby("family",sort=True)
    assert grouped.rprimary.nunique().max()==1 and grouped.cc.nunique().max()==1
    ids=grouped.first()
    nf=len(ids);assert np.array_equal(ids.index,np.arange(nf))
    fr=ids.rprimary.to_numpy(int)
    fc,countries=pd.factorize(ids.cc,sort=True)
    cix=dict(zip(countries,np.arange(len(countries))))
    assert set(d.orig).issubset(cix.keys())
    donors=np.load(PRIV/"donors.npy")
    arr=np.full(donors.shape,-1,dtype=np.int8)
    w_peer=np.full((len(d),LIMIT),-1.,dtype=float)
    peerOLD=np.full((len(d),LIMIT),-1.,dtype=float)
    rows=[]
    empty=frozenset()
    for y,g in d.groupby("firstH",sort=True):
        lookup,higher,national,reg,breadth,width=stock(y,fr,nf,fc)
        for i,r,c,placed in zip(g.index0,g.p0,g.orig,g.placed):
            oldunit=former[i];linked=pre_org[i]
            assert all(fr[j]==r and fc[j]==cix[c] for j in oldunit)
            allmatch=set()
            old_cov=oldshare=num=one=cov2=outside=0.
            strong=inside=small=repeated=smalld=insided=common=0
            covers=[0,0];maxw=0
            policy=profiles[i]
            modal=max((q[2] for q in policy),default=0)
            for spec,w,k,ns,ni in policy:
                local=lookup.get((r,spec),empty)
                match=local-linked
                allmatch.update(match)
                l=len(match)
                old_cov+=w*bool(local&oldunit)
                oldshare+=w*len(local&oldunit)
                num+=w*l;one+=w*(l>0);cov2+=w*(l>1)
                outside+=w*(national[cix[c],spec]-len(local))
                assert outside>=0
                strong |= int(len(higher.get((r,spec),empty)-linked)>=2)
                inside |= int(l>=2 and ni>0)
                small |= int(l>=2 and ns>0)
                insided |= int(ni>0);smalld |= int(ns>0)
                repeated |= int(l>=2 and k>=2)
                common |= int(l>=2 and k==modal)
                if l>1:maxw=max(maxw,w)
                covers[0]=max(covers[0],len(local-oldunit))
                covers[1]=max(covers[1],len(local))
            nlocal=sum(fr[f]==r for f in linked)
            nqual=sum((fr[f]==r and breadth[f]>0) for f in linked)
            linked_inc=sum(breadth[f] for f in linked if fr[f]==r)
            region={key:float(a[r]) for key,a in reg.items()}
            row=dict(index0=i,T=int(cov2>0),any1=int(one>0),two_any=int(len(allmatch)>1),
                    Tstrong=strong,Tinside=inside,Tsmall=small,Trepeat=repeated,Tmodal=common,
                    has_inside=insided,has_small=smalld,atmax=maxw,
                    Tformer=int(covers[0]>=2),Tall=int(covers[1]>=2),
                    old_cov=old_cov,oldshare=oldshare,n_unlinked=num,coverage=one,coverage_two=cov2,
                    distinct_organizations=len(allmatch),log_n_unlinked=np.log1p(num),
                    log_distinct=np.log1p(len(allmatch)),log_outside=np.log1p(outside),
                    log_known_local=np.log1p(nlocal),log_avail=np.log1p(region["nqual"]-nqual),
                    log_free_inc=np.log1p(region["incidence"]-linked_inc),
                    log_old_width=np.log1p(sum(width[f] for f in oldunit)),**region)
            rows.append(row)
            if placed:
                cache={}
                for m,sub in enumerate(donors[i]):
                    for jj,j in enumerate(sub):
                        if j<0:break
                        if j not in cache:
                            ttot=otot=0.
                            for spec,w,_,_,_ in profiles[j]:
                                loc=lookup.get((r,spec),empty)
                                ttot+=w*(len(loc-linked)>=2)
                                otot+=w*bool(loc&oldunit)
                            cache[j]=(ttot,otot)
                        a,b=cache[j]
                        arr[i,m,jj]=int(a>0)
                        if m==0:
                            w_peer[i,jj]=a;peerOLD[i,jj]=b
        log("exposures",y,len(rows))
    mat=pd.DataFrame(rows).sort_values("index0").reset_index(drop=True)
    assert not (set(mat.columns)-{"index0"}).intersection(d.columns)
    d=d.merge(mat,on="index0",validate="1:1")
    d=d.merge(pop("gaps"),on="index0",validate="1:1")
    assert (donors>=0).sum()==(arr>=0).sum()
    for m,k in enumerate(SCHEMES):
        X=arr[:,m];n=(X>=0).sum(1)
        d["nd_"+k]=n
        d["p_"+k]=np.where(n>0,(X>0).sum(1)/np.maximum(n,1),np.nan)
    d["p_weighted"]=np.where(d.nd_peer>0,np.maximum(w_peer,0).sum(1)/np.maximum(1,d.nd_peer),np.nan)
    d["p_old"]=np.where(d.nd_peer>0,np.maximum(peerOLD,0).sum(1)/np.maximum(1,d.nd_peer),np.nan)
    d["group_power"]=d.log_nqual-d.log_inc
    assert np.array_equal(d.index,d.index0)
    assert ((d["T"]<=d.any1)&(d["T"]<=d.two_any)&(d["T"]>=d.Tstrong)).all()
    assert ((d.coverage_two<=d.coverage)&(d.coverage<=1.+1e-7)).all()
    assert d.loc[d.placed==1,"profiled"].eq(1).all()
    np.save(PRIV/"falseT.npy",arr)
    store("analysis",d)
    stats=[]
    for pool,q in d.groupby("pool"):
        for name,mask in [("all",q.B.gt(0)),("eligible",q.J.ge(5)&q.profiled.eq(1)),("placed",q.placed.eq(1))]:
            x=q[mask]
            stats.append(dict(cohort=pool,group=name,n=len(x),regions=x.p0.nunique(),countries=x.orig.nunique(),
                profile=int(x.profiled.sum()),eligible_J=int(x.J.ge(5).sum()),T_n=int(x["T"].sum()),
                any1_n=int(x.any1.sum()),n_strict=int(x.nd_peer.gt(0).sum()),n_qualified=int(x.nqual.ge(2).sum())))
    log(agg("profile_flow",stats).to_string(index=False))

def validate():
    d=pop("analysis")
    checks=[]
    for pool,subset in [("main",d.main),("second",~d.main)]:
        path=RAW/("exposure_"+pool+".pq")
        t=pd.read_parquet(path)
        b=d[subset&d.placed.eq(1)].set_index("a").loc[t.a].reset_index()
        for col,target in [("T","same_topic_two"),("any1","at_least_one"),("two_any","at_least_two"),
                          ("coverage","coverage"),("coverage_two","coverage_two"),("n_unlinked","n_unlinked"),
                          ("distinct_organizations","matched_count"),("O","identifier"),("A","routeA"),
                          ("local","S"),("log_number","log_number"),("log_size","log_size"),
                          ("logpapers","logpapers"),("logtopics","logtopics"),("logcareer","logcareer")]:
            delta=np.abs(b[col].to_numpy(float)-t[target].to_numpy(float))
            checks.append(dict(cohort=pool,column=col,comparison=target,length=len(t),max_error=delta.max()))
            align(b[col].astype(float),t[target].astype(float))
    agg("person_alignment",checks)
    a=pd.read_csv(RUN/"table/return_associations.csv")
    b=pd.read_csv(REPO/"current/aggregate/return_associations.csv")
    pd.testing.assert_frame_equal(a,b,check_exact=False,rtol=1e-7,atol=1e-7)
    x=balanced(frame())
    assert [len(x),x.orig.nunique(),x.cell.nunique(),x.p0.nunique(),x["T"].sum()]==[4137,25,753,156,2555]
    align(x.w.sum(),2338)
    agg("replay_check",[dict(rows=len(a),columns=len(a.columns),cohort_N=len(x),countries=x.orig.nunique(),
                   mass=x.w.sum()/2,arms=x["T"].nunique(),maximum_error=(a.select_dtypes("number")-b.select_dtypes("number")).abs().max().max())])
    log("alignment successful",len(a))
if __name__=="__main__":
    if "check" in sys.argv:validate()
    else:main()
