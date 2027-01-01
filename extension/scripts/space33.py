"""Regional alternatives for the same individuals as the conditional institution models."""
from choice33 import *
from choice_data33 import coverage_matrix
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist
def build(wide=False):
    historical()
    from number_of_institutions import Table
    tab=Table()
    d=pop("analysis")
    p=coverage_matrix(d)
    e=pop("choices")
    k0=pop("previous")[["index0","family"]]
    early=k0.groupby("index0").family.agg(set).to_dict()
    late=pd.concat([k0,pop("extended_links")],ignore_index=True).groupby("index0").family.agg(set).to_dict()
    meta=pd.read_parquet(PEO/"institutions.pq")
    assert np.array_equal(tab.family,meta.family)
    nf=meta.family.max()+1
    fr=meta.groupby("family").rprimary.first().to_numpy(int)
    nr=fr.max()+1
    # Unweighted spherical centroids of geolocated institution records. No destination outcomes.
    coords=meta.dropna(subset=["lon","lat"])
    lat=np.deg2rad(coords.lat);lon=np.deg2rad(coords.lon)
    V=pd.DataFrame({"x":np.cos(lon)*np.cos(lat),"y":np.sin(lon)*np.cos(lat),"z":np.sin(lat)})
    cent=V.groupby(coords.rprimary).mean().reindex(range(nr)).to_numpy()
    cent=cent/np.linalg.norm(cent,axis=1)[:,None]
    km=6371.009*np.arccos(np.clip(cent@cent.T,-1.,1.))
    np.fill_diagonal(km,0.)
    assert meta[meta.rprimary>0].groupby("rprimary").cc.nunique().max()==1
    regmap=meta[meta.rprimary>0].groupby("cc").rprimary.apply(lambda x:np.sort(x.unique()).astype(int)).to_dict()
    size={year:np.bincount(tab.family,weights=s,minlength=nf) for year,s in tab.size.items()}
    tax=pd.read_csv(RUN/"m12/downloads/taxonomy.csv")
    field=np.zeros(8192,int)
    field[tax.topic-10000]=tax.field
    donors=np.load(PRIV/"donors.npy")[:,0,:]
    names=["index0","region","target_flag","home","distance","logcount","logtotal","logincid","logfield",
           "logknown","logfield_org","cov1","cov2","depth","peer1","peer2","peer_depth"]
    data={"pre":[],"extended":[]}
    eligible=e[e.single_group&e.peer] if wide else e[e.qualifies]
    log("national pool",len(eligible),nr,nf)
    for y,h in eligible.groupby("firstH"):
        with np.load(RAW/"stocks/main"/(str(y)+".npz")) as z:
            ok=(z["n"]>=3)&(z["y"]>=2);key=z["key"][ok]
            t=key>>17;f=key&131071
        H=csr_matrix((np.ones(len(f)),(f,t)),shape=(nf,8192))
        fieldcount=csr_matrix((np.ones(len(f)),(f,field[t])),shape=(nf,64)).toarray()
        width=np.diff(H.indptr)
        active=width>0
        rwide=np.bincount(fr,weights=width,minlength=nr)
        rnum=np.bincount(fr,weights=active,minlength=nr)
        rfield=csr_matrix((np.ones(len(f)),(fr[f],field[t])),shape=(nr,64)).toarray()
        fridx,flidx=np.nonzero(fieldcount)
        rgroup=csr_matrix((np.ones(len(fridx)),(fr[fridx],flidx)),shape=(nr,64)).toarray()
        money={b:np.bincount(fr,weights=size[b]*active,minlength=nr) for b in h.B.unique()}
        rc=csr_matrix((np.ones(len(f)),(fr[f],t)),shape=(nr,8192)).toarray()
        for z in h.itertuples():
            i=z.index0;q=z.field;B=z.B
            J=regmap[z.orig]
            rr=donors[i]
            ids=np.r_[i,rr[rr>=0]]
            assert len(ids)>1
            scores=p[ids]
            codes=np.unique(scores.indices)
            prob=scores[:,codes].toarray()
            assert np.allclose(prob.sum(1),1.)
            for tag,linked in [("pre",early),("extended",late)]:
                if tag=="extended" and (wide or z.new_contact or z.other_options<2):continue
                F=np.array(sorted(linked[i]),int)
                reglinked=fr[F]
                counts=rnum-np.bincount(reglinked,weights=active[F],minlength=nr)
                sumsize=money[B]-np.bincount(reglinked,weights=size[B][F]*active[F],minlength=nr)
                incidence=rwide-np.bincount(reglinked,weights=width[F],minlength=nr)
                fieldhits=rfield[:,q]-np.bincount(reglinked,weights=fieldcount[F,q],minlength=nr)
                fldorg=rgroup[:,q]-np.bincount(reglinked,weights=(fieldcount[F,q]>0),minlength=nr)
                prev=np.bincount(reglinked,minlength=nr)
                regs=J if wide else J[counts[J]>=2]
                assert z.p1 in regs
                assert counts[z.p1]==(z.options if tag=="pre" else z.other_options)
                if len(regs)<2 or z.p0 not in regs:continue
                avail=rc[regs[:,None],codes].copy()
                slots=np.searchsorted(regs,reglinked)
                valid=np.isin(reglinked,regs)
                np.add.at(avail,slots[valid],-H[F[valid]][:,codes].toarray())
                assert avail.min()>=0 and np.all(avail<=counts[regs,None])
                C1=prob@(avail>0).T
                C2=prob@(avail>=2).T
                depth=np.log1p(prob@avail.T)
                home=regs==z.p0
                if tag=="pre":
                    pos=np.argmax(home)
                    assert abs(C1[0,pos]-z.coverage)<1e-7 and abs(C2[0,pos]-z.coverage_two)<1e-7
                    assert abs(depth[0,pos]-z.log_n_unlinked)<1e-7
                    assert np.isclose((C2[1:,pos]>0).mean(),z.p_peer)
                distance=km[z.p0,regs]
                assert np.isfinite(distance).all(),(z.orig,z.p0,regs[~np.isfinite(distance)])
                mat=np.column_stack([np.full(len(regs),i),regs,regs==z.p1,home,np.log1p(distance),
                          np.log1p(counts[regs]),np.log1p(np.maximum(0,sumsize[regs])),np.log1p(incidence[regs]),
                          np.log1p(fieldhits[regs]),np.log1p(prev[regs]),np.log1p(fldorg[regs]),
                          C1[0],C2[0],depth[0],C1[1:].mean(0),C2[1:].mean(0),depth[1:].mean(0)])
                data[tag].append(mat)
        log("regional alternatives",y,len(data["pre"]),len(data["extended"]))
    audit=[]
    for tag,v in data.items():
        if wide and tag=="extended":continue
        if wide:tag="wide"
        r=pd.DataFrame(np.vstack(v),columns=names)
        for name in names[:4]:r[name]=r[name].astype(int)
        r=r.sort_values(["index0","region"]).reset_index(drop=True)
        assert r.groupby("index0").target_flag.sum().eq(1).all()
        assert r.groupby("index0").home.sum().eq(1).all()
        store("regional_"+tag,r)
        a=eligible.merge(r.groupby("index0").size().rename("nr"),on="index0")
        for (pool,route),b in a.groupby(["pool","route"]):
            audit.append(dict(mode=tag,pool=pool,route=route,n=len(b),G=b.orig.nunique(),regions=b.nr.sum(),
                        median=b.nr.median(),min_regions=b.nr.min(),max_regions=b.nr.max()))
    log(agg("spatial_support_wide" if wide else "spatial_support",audit).to_string(index=False))
if __name__=="__main__":build("wide" in sys.argv)
