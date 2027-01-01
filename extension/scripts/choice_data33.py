"""Build retrospective candidate sets in the actual return region. No actual affiliations enter the historical stock."""
from common33 import *
from donor33 import SCHEMES
import duckdb
from scipy.sparse import csr_matrix
from collections import defaultdict

def interim_links(d):
    db=duckdb.connect()
    db.execute("set threads=4;set memory_limit='3GB'")
    db.register("d0",d[["index0","a","lastA","L"]])
    db.execute(f"""create temp table pp as select o.index0, o.wid from read_parquet('{PEO}/papers.pq') o
       join d0 h using(index0) where o.t<=-2 and o.team<=50 and o.y>h.lastA;
       create temp table social as select wid,i from read_parquet('{PEO}/paper_authors/*.pq')
          semi join pp using(wid) where i>0;""")
    x=db.sql(f"""select distinct index0,family from
       (select p.index0,s.i from pp p join social s using(wid)
        union all select z.index0,h.i from read_parquet('{PEO}/institution_years.pq') h join d0 z using(a)
          where h.y>z.lastA and h.y<=z.L-2)
        join read_parquet('{PEO}/institutions.pq') using(i) order by all""").df()
    db.close()
    store("extended_links",x)
    return x.groupby("index0").family.agg(set).to_dict()
def coverage_matrix(d):
    p=pop("port")
    return csr_matrix((p.share,(p.index0,p.spec)),shape=(len(d),8192))
def build(wide=False):
    historical()
    from number_of_institutions import Table
    tab=Table()
    d=pop("analysis")
    ext=interim_links(d[d.placed==1]) if not wide else pop("extended_links").groupby("index0").family.agg(set).to_dict()
    p=coverage_matrix(d)
    x0=pop("previous")
    known=x0.groupby("index0").family.agg(set).to_dict()
    meta=pd.read_parquet(PEO/"institutions.pq")
    assert np.array_equal(tab.family,meta.family)
    nf=meta.family.max()+1
    fr=meta.groupby("family").rprimary.first().to_numpy(int)
    edu=meta.kind.eq("education").groupby(meta.family).max().to_numpy(int)
    size={year:np.bincount(tab.family,weights=s,minlength=nf) for year,s in tab.size.items()}
    tax=pd.read_csv(RUN/"m12/downloads/taxonomy.csv")
    field=np.zeros(8192,int);subfield=field.copy()
    field[tax.topic-10000]=tax.field
    subfield[tax.topic-10000]=pd.factorize(tax.subfield,sort=True)[0]+1
    nx=pd.concat([pd.read_parquet(EXT/("inst_"+pool+".pq")) for pool in ("main","second")])
    new=nx[nx.new].groupby("a").family.agg(set).to_dict()
    peers=np.load(PRIV/"donors.npy")
    e=d[(d.placed==1)&(d.linked==0)].copy()
    assert (e.Au+e.D==1).all()
    e["route"]=np.where(e.Au==1,"Au","Du")
    e["single_group"]=e.a.map(lambda a:len(new[a])==1)
    e["single_id"]=e.a.map(nx[nx.new].groupby("a").i.nunique()).eq(1)
    e["target"]=e.a.map(lambda a:min(new[a])).astype(int)
    assert np.array_equal(fr[e.target],e.p1)
    assert all(not set(new[a])&known[i] for i,a in zip(e.index0,e.a))
    e["new_contact"]=[int(t in ext.get(i,set())) for i,t in zip(e.index0,e.target)]
    e["peer"]=e.nd_peer.gt(0)
    e["in_set"]=False;e["options"]=0;e["other_options"]=0
    mats=[]
    feat=["index0","family","target_flag","logsize","logwidth","logvolume","education","broad","has_field",
        "subfit","ownfit","ownstrong","peerfit","peer_same_year","peer_same_org","peer_tight","peer_diff_org",
        "hasstrong","hascontact","samefield_peer","logspecvol"]
    for year,g in e[e.single_group].groupby("firstH"):
        with np.load(RAW/"stocks/main"/(str(year)+".npz")) as z:
            ok=(z["n"]>=3)&(z["y"]>=2)
            key=z["key"][ok];t=key>>17;f=key&131071
            cnt=z["n"][ok].astype(float)
            strong=((cnt>=8)&(z["y"][ok]>=3)).astype(float)
        H=csr_matrix((np.ones(len(f)),(f,t)),shape=(nf,8192))
        vol=csr_matrix((np.log1p(cnt),(f,t)),shape=(nf,8192))
        H2=csr_matrix((strong,(f,t)),shape=(nf,8192));H2.eliminate_zeros()
        tot=np.bincount(f,weights=cnt,minlength=nf)
        width=np.diff(H.indptr)
        fields=csr_matrix((np.ones(len(f)),(f,field[t])),shape=(nf,64)).toarray()
        subtopics=csr_matrix((np.ones(len(f)),(f,subfield[t])),shape=(nf,max(subfield)+1))
        subtopics.data[:]=1.
        hasstrong=np.diff(H2.indptr)>0
        active=defaultdict(list)
        for j in np.where(width>0)[0]:active[fr[j]].append(j)
        for row in g.itertuples():
            i=row.index0
            FF=np.array([f0 for f0 in active[row.p1] if f0 not in known[i]],int)
            seen=ext.get(i,set())
            e.loc[row.Index,"options"]=len(FF)
            hit=FF==row.target
            e.loc[row.Index,"in_set"]=bool(hit.any())
            if not wide and (not hit.any() or len(FF)<2):continue
            hascontact=np.array([j in seen for j in FF],bool)
            e.loc[row.Index,"other_options"]=int((~hascontact).sum())
            # Compute all peer scores in the same alternatives and with the same stock date.
            pool=peers[i]
            ids=np.unique(np.r_[i,pool[pool>=0]])
            P=p[ids]
            codes=np.unique(P.indices)
            rr=P[:,codes].toarray()
            fam=H[FF][:,codes].toarray()
            fits=fam@rr.T
            owncol=np.searchsorted(ids,i)
            q=rr[owncol]
            ftrue=fits[:,owncol]
            fstrict=H2[FF][:,codes]@q
            vmatch=vol[FF][:,codes]@q
            sf=subtopics[FF][:,subfield[codes]]@q
            assert ((ftrue<=sf+1.e-8)&(sf<=1+1.e-8)).all()
            qpeer=[]
            for tag in ["peer","same_year","same_org","tight","diff_org"]:
                j=pool[SCHEMES.index(tag)]
                j=np.searchsorted(ids,j[j>=0])
                qpeer.append(fits[:,j].mean(1) if len(j) else np.full(len(FF),np.nan))
            own_broad=np.bincount(field[codes],weights=q,minlength=64)
            counts=fields[FF,row.field]
            candidates=np.searchsorted(ids,pool[0][pool[0]>=0])
            common_field=[j for j in candidates if np.argmax(np.bincount(field[codes],weights=rr[j],minlength=64))==np.argmax(own_broad)]
            sfc=fits[:,common_field].mean(1) if len(common_field) else np.full(len(FF),np.nan)
            X=np.column_stack((np.full(len(FF),i),FF,hit,np.log1p(size[row.B][FF]),np.log1p(width[FF]),
                np.log1p(tot[FF]),edu[FF],np.log1p(counts),counts>0,sf,ftrue,fstrict,*qpeer,
                hasstrong[FF],hascontact,sfc,vmatch))
            if wide:
                outside=np.zeros((1,len(feat)))
                outside[0,:3]=[i,-1,int(not hit.any())]
                X=np.vstack((X,outside))
            mats.append(X)
        log("choice sets",year,len(mats))
    mat=pd.DataFrame(np.vstack(mats),columns=feat)
    for v in ["index0","family","target_flag","hasstrong","hascontact"]:mat[v]=mat[v].astype(int)
    mat.sort_values(["index0","family"],inplace=True)
    assert not mat.duplicated(["index0","family"]).any()
    assert mat.groupby("index0").target_flag.sum().eq(1).all()
    e["supported"]=e.single_group&e.in_set&e.options.ge(2)
    if wide:
        assert set(mat.index0)==set(e.index0[e.single_group])
        mat["outside"]=mat.family.eq(-1).astype(int)
        mat["outside_count"]=mat.outside*np.log1p(mat.index0.map(e.set_index("index0").options))
        store("sets_wide",mat)
        log("wide organization sets",mat.index0.nunique(),len(mat),mat.loc[mat.target_flag==1,"outside"].sum())
        return
    assert set(mat.index0)==set(e.index0[e.supported])
    assert set(e.index0[e.peer&e.supported])==set(mat.index0[mat.peerfit.notna()])
    e["qualifies"]=e.supported&e.peer
    store("sets",mat)
    store("choices",e)
    out=[]
    for (pool,route),h in e.groupby(["pool","route"]):
        r=h[h.qualifies]
        out.append(dict(pool=pool,route=route,unlinked=len(h),strict_donor=int(h.peer.sum()),
           one_family=h.single_group.sum(),active_family=h.in_set.sum(),two_or_more_alternatives=h.supported.sum(),
           with_peers=len(r),countries=r.orig.nunique(),candidate_families=int(r.options.sum()),
           median_options=r.options.median(),n_no_further_link=int(((r.new_contact==0)&(r.other_options>=2)).sum())))
    log(agg("choice_support",out).to_string(index=False))

if __name__=="__main__":build("wide" in sys.argv)
