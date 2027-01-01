"""Match donor profiles without using the donor's return, destination or exposure."""
from common33 import *
from collections import Counter
SCHEMES=["peer","broad","same_year","diff_org","same_org","no_topic","tight"]
LIMIT=8
def main():
    d=pop("data");p=pop("pre");old=pop("old")
    assert d.index.equals(pd.Index(d.index0))
    wid=p.groupby("index0").wid.agg(set).to_dict()
    themes=p.groupby("index0").spec.agg(set).to_dict()
    org=old.groupby("index0").family.agg(set).to_dict()
    placed=d.placed.to_numpy(bool)
    age=d.age.clip(0,40).to_numpy(float)
    B=d.B.to_numpy(float)
    H=d.firstH.to_numpy(float)
    lp=d.logpapers.to_numpy()/np.log(2);lt=d.logtopics.to_numpy()/np.log(2)
    count=d.topics.to_numpy()
    rng=np.random.default_rng(681041)
    tiebreak=rng.random(len(d))
    array=np.full((len(d),len(SCHEMES),LIMIT),-1,dtype=np.int32)
    for _,idx in d[d.profiled==1].groupby(KEY,sort=True).groups.items():
        idx=idx.to_numpy()
        if len(idx)<2:continue
        for i in idx[placed[idx]]:
            possible=idx[(idx!=i)&(B[idx]<=B[i])&(H[idx]<=H[i])]
            if not len(possible):continue
            dx=abs(lp[i]-lp[possible]);dy=abs(lt[i]-lt[possible])
            da=abs(age[i]-age[possible]);db=B[i]-B[possible];dh=H[i]-H[possible]
            dist=dx*dx+dy*dy+(da/5)**2+(db/3)**2+(dh/3)**2
            strict=(dx<=1+1e-10)&(dy<=1+1e-10)&(da<=5)&(db<=3)&(dh<=3)
            use=[[] for _ in SCHEMES]
            for j in np.lexsort((tiebreak[possible],dist)):
                if not strict[j] and len(use[1])>=LIMIT:continue
                k=possible[j]
                if not wid[i].isdisjoint(wid[k]):continue
                if len(use[1])<LIMIT:use[1].append(k)
                if not strict[j]:continue
                same=not org[i].isdisjoint(org[k])
                ok=[True,False,(db[j]==0 and dh[j]==0),not same,same,themes[i].isdisjoint(themes[k]),
                      count[i]==count[k] and dx[j]<=np.log2(1.5)+1e-10 and da[j]<=3 and db[j]<=1 and dh[j]<=1]
                for m,test in enumerate(ok):
                    if test and len(use[m])<LIMIT:use[m].append(k)
            for m,v in enumerate(use):array[i,m,:len(v)]=v
    assert (array[~placed]<0).all()
    np.save(PRIV/"donors.npy",array)
    rows=[];det=[]
    for m,tag in enumerate(SCHEMES):
        i,j=np.where(array[:,m]>=0)
        k=array[i,m,j]
        assert ((i!=k)&(H[i]>=H[k])&(B[i]>=B[k])).all()
        assert d.iloc[i][KEY].reset_index(drop=True).equals(d.iloc[k][KEY].reset_index(drop=True))
        assert all(wid[r].isdisjoint(wid[z]) for r,z in zip(i,k))
        before=d.profiled.to_numpy()[k]
        assert before.min()==1
        if tag!="broad":
            assert max(abs(lp[i]-lp[k]))<=1+1e-10 and max(abs(lt[i]-lt[k]))<=1+1e-10
            assert max(B[i]-B[k])<=3 and max(H[i]-H[k])<=3 and max(abs(age[i]-age[k]))<=5
        values={"abs_log2_papers":abs(lp[i]-lp[k]),"abs_log2_topics":abs(lt[i]-lt[k]),
                "abs_age_gap":abs(age[i]-age[k]),"baseline_gap":B[i]-B[k],"host_gap":H[i]-H[k],
                "same_topic_count":(count[i]==count[k]).astype(float),
                "any_topic_shared":np.array([not themes[r].isdisjoint(themes[z]) for r,z in zip(i,k)],float),
                "all_topics_same":np.array([themes[r]==themes[z] for r,z in zip(i,k)],float),
                "same_former_family":np.array([not org[r].isdisjoint(org[z]) for r,z in zip(i,k)],float)}
        u=np.unique(i);items=pd.DataFrame(values).groupby(i).mean()
        for nm in values:
            q=np.full(len(d),np.nan)
            q[u]=items[nm].to_numpy()
            if tag=="peer":d["peergap_"+nm]=q
        for pool in ["main","later"]:
            sel=d.pool.to_numpy()[i]==pool
            mask=d.pool.to_numpy()[u]==pool
            rows.append(dict(pool=pool,rule=tag,people=int(mask.sum()),pairs=int(sel.sum()),
                distinct_donors=len(np.unique(k[sel])),**items.loc[u[mask]].mean().to_dict()))
    store("gaps",d[["index0"]+[c for c in d.columns if c.startswith("peergap_")]])
    log(agg("profile_match",rows)[["pool","rule","people","pairs","distinct_donors"]].to_string(index=False))
if __name__=="__main__":main()
