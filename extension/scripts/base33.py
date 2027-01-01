"""Recover pre-move links for all known departures, not just observed returnees."""
from common33 import *
import duckdb

def build_base():
    historical()
    import common as pub
    from number_of_institutions import Table
    assert (EXT/"people_second.pq").exists() and (EXT/"known.pq").exists()
    db=duckdb.connect()
    db.execute("set threads=4; set memory_limit='5GB'")
    db.execute("set temp_directory='"+str(PRIV/"temp")+"'")
    def read(s):return pd.read_parquet(PEO/(s+".pq"))
    d=read("movers").query("p0>0").merge(read("person_index"),on=["a","firstH"],validate="1:1")
    d=d.sort_values("index0").reset_index(drop=True)
    assert d.a.is_unique and np.array_equal(d.index0,np.arange(len(d))) and len(d)==99958
    d["main"]=d.B.le(2014)
    d["pool"]=np.where(d.main,"main","later")
    v=pub.returns(d)
    v=v[v.main|v.k.le(5)]
    d=d.merge(v[["a","p1","L","k"]],on="a",how="left",validate="1:1").fillna({"p1":0,"L":-1,"k":-1})
    for col in ["p1","L","k"]:d[col]=d[col].astype("int32")
    d["confirmed"]=(d.L>0).astype(int)
    d["placed"]=((d.p1>0)&(d.J>=5)).astype(int)
    d["ambiguous"]=d.confirmed-d.placed
    assert d.placed.le(d.confirmed).all()
    assert (d.main&d.confirmed.eq(1)).sum()==13035
    assert (d.main&d.placed.eq(1)).sum()==10595
    assert ((~d.main)&d.placed.eq(1)).sum()==2555
    # Affiliation histories use the archived organization rule at both ends.
    x=pub.institutions(d)
    assert len(x[x.old].a.unique())==len(d)
    xold=x.loc[x.old,["a","i","family","point"]].drop_duplicates(["a","i"])
    known=read("institutions")[["i","family","rprimary","city","lon","lat","kind"]]
    assert xold.i.isin(known.i).all()
    xold=xold.merge(known[["i","kind"]],on="i",validate="m:1")
    xold=xold.merge(d[["a","index0"]],on="a",validate="m:1")
    store("old",xold[["index0","i","family","point","kind"]])
    single=xold.groupby("a").i.nunique()
    d["old_count"]=d.a.map(single)
    d["old_groups"]=d.a.map(xold.groupby("a").family.nunique())
    d["old_edu"]=d.a.isin(xold.loc[xold.kind.str.lower().eq("education"),"a"]).astype(int)
    d["old_count_log"]=np.log1p(d.old_count)
    db.register("roster",d[["a","lastA","index0","firstH","p0","prevA"]])
    db.register("listed",known[["i","family","rprimary"]])
    log("assembling previous links")
    db.execute(f"""
    create temp table eligible as select h.index0,h.a,w.wid,max(w.team) team from roster h
      join read_parquet('{PEO}/paper_list.pq') w using(a)
      where w.y<=h.lastA group by all having max(w.team)<=50;
    create temp table small_papers as select * from read_parquet('{PEO}/paper_authors/*.pq') semi join eligible using (wid);
    """)
    assert db.sql("select count(*) from eligible anti join small_papers using(wid)").fetchone()[0]==0
    prev=db.sql(f"""select distinct index0,family,own from
      (select e.index0,s.i,s.j=e.a as own from eligible e join small_papers s using(wid) where s.i>0
      union all select h.index0,v.i,true from read_parquet('{PEO}/institution_years.pq') v join roster h using(a)
      where v.y<=h.lastA) join listed using(i) order by index0,family,own""").df()
    store("previous",prev)
    prior=pd.read_parquet(EXT/"known.pq")
    old=prior.merge(d.loc[d.placed==1,["index0","a"]],on="a",validate="m:1")
    z=prev[prev.index0.isin(d.loc[d.placed==1,"index0"])]
    test=z.merge(old.drop(columns="a"),on=["index0","family","own"],how="outer",indicator=True,validate="1:1")
    assert test._merge.eq("both").all()
    db.register("prev",prev)
    co=db.sql("""select e.index0,count(distinct s.j) as coa,count(distinct s.j)filter(where s.r=h.p0) as coalocal
                 from eligible e join small_papers s using(wid) join roster h on e.index0=h.index0
                 where s.j>0 and s.j<>e.a group by e.index0""").df()
    db.close()
    for col in ["coa","coalocal"]:
        d["log_"+col]=np.log1p(d.index0.map(co.set_index("index0")[col]).fillna(0))
    for tag,mask in [("self_prior",prev.own),("co_prior",~prev.own)]:
        d[tag]=np.log1p(d.index0.map(prev[mask].groupby("index0").family.nunique()).fillna(0))
    log("all former organizational links recovered",len(prev),"checked",len(test))
    tab=Table()
    # Count only the non-movers in the size of each previous institution.
    position=xold.i.map(tab.row)
    xold["B"]=xold.index0.map(d.set_index("index0").B)
    xold["old_size"]=np.nan
    for yr,idx in xold.groupby("B").groups.items():
        xold.loc[idx,"old_size"]=tab.size[yr][position.loc[idx]]
    d["log_old_size"]=np.log1p(d.index0.map(xold.groupby("index0").old_size.sum()))
    num,sz=tab.others(d,x)
    for col,key in [("number","identifier"),("number_group","group"),("number_site","site")]:
        d[col]=num[key];d[col.replace("number","size")]=sz[key]
    for col in ["number","size","number_group","size_group","number_site","size_site"]:
        d["log_"+col]=np.log1p(d[col])
    d["logcareer"]=np.log1p(d.age.clip(0,40))
    d["logregions"]=np.log1p(d.J)
    d["year"]=d.firstH-2005
    d["bcent"]=d.B-2005
    d["gap"]=d.firstH-d.lastA
    d["hostgap"]=d.B-d.firstH
    insty=read("institution_years")
    for nm in ["O","A","D","Au","Al","local","Ogrp","Agrp","Osite","Asite","same_id_two","oneone","linked","personal","coauthor","Au_repeat"]:
        d[nm]=0
    keep=d.placed.eq(1)
    for sample in ("main","second"):
        v0=pd.read_parquet(EXT/("people_"+sample+".pq"))
        q=d.set_index("a").loc[v0.a]
        for col in ["B","p0","p1","k","L","h0","orig","field","dom","firstH"]:
            assert np.array_equal(q[col],v0[col])
        for col in ["number","size","number_group","size_group"]:
            align(q[col].values,v0[col].values)
        keys=pub.institutions(v0)
        same=pub.Links(v0,keys,"identifier").O.astype(bool)
        new=keys[keys.new].merge(v0[["a","index0"]],on="a")
        ind=new.merge(prev,on=["index0","family"])
        seen=v0.index0.isin(ind.index0).values
        assert np.array_equal(v0.linked,seen) and np.array_equal(same,v0.identifier)
        home=(v0.p0==v0.p1).values
        a=home&~same
        q1=(v0.a.map(keys[keys.old].groupby("a").i.nunique()).eq(1)&v0.a.map(keys[keys.new].groupby("a").i.nunique()).eq(1))
        vmask=dict(O=same,A=a,D=~home,Au=a&~seen,Al=a&seen,local=home,
                   Ogrp=v0.group,Agrp=home&~v0.group,Osite=v0.site,Asite=home&~v0.site,
                   same_id_two=v0.confirmed_twice,oneone=q1,linked=seen,personal=v0.personal,
                   coauthor=v0.coauthor,Au_repeat=a&~seen&v0.confirmed_twice)
        for col,vec in vmask.items():d.loc[v0.index0.to_numpy(),col]=np.asarray(vec,dtype=int)
    assert np.array_equal(d.placed,d.A+d.O+d.D) and np.array_equal(d.A,d.Au+d.Al)
    assert np.array_equal(d.index0,d.index)
    assert np.array_equal(d.Agrp+d.Ogrp,d.local) and np.array_equal(d.Asite+d.Osite,d.local)
    assert d.loc[d.main,["O","A","D"]].sum().tolist()==[4060,1798,4737]
    assert d[["self_prior","co_prior","log_old_size","log_number","log_size"]].notna().all().all()
    store("base",d)
    info=d.groupby("pool").agg(departures=("a","size"),countries=("orig","nunique"),
         confirmed=("confirmed","sum"),resolved=("placed","sum"),ambiguous=("ambiguous","sum"),
         O=("O","sum"),A=("A","sum"),Au=("Au","sum"),D=("D","sum")).reset_index()
    log(info.to_string(index=False))
    agg("base_flow",info)
    agg("validation_links",[dict(known_departures=len(d),checked_returnees=int(d.placed.sum()),
           link_person_organization_roles=len(prev),verified_existing_rows=len(test),mismatches=int(test._merge.ne("both").sum()))])

def profiles():
    db=duckdb.connect()
    db.execute("set threads=4;set memory_limit='4GB'")
    d=pop("base")
    db.register("roster",d[["index0","firstH","lastA","p0"]])
    pre=db.sql(f"""select index0,yr,wid,topic,max(team) team,min(r) as rlo,max(r) as rhi,
             firstH,lastA,p0 from read_parquet('{RAW}/focal/*.pq') join roster using(index0)
             where yr between firstH-5 and firstH-1 and topic>0 group by all order by index0,yr,wid""").df()
    db.close()
    assert not pre.duplicated(["index0","wid"]).any()
    pre["spec"]=(pre.topic-10000).astype("int16")
    pre["inside"]=pre.rlo.eq(pre.p0)&pre.rhi.eq(pre.p0)
    pre["small"]=pre.team.le(20)
    store("pre",pre)
    v=pre.groupby(["index0","spec"],sort=True).agg(k=("wid","size"),small=("small","sum"),inside=("inside","sum")).reset_index()
    v["papers"]=v.groupby("index0").k.transform("sum")
    v["share"]=v.k/v.papers
    orig=pd.read_parquet(EXT/"port_main.pq")
    ver=v[v.index0.isin(d.loc[d.placed==1,"index0"])].merge(orig[["index0","spec","k","papers","w"]],
        on=["index0","spec","k","papers"],how="outer",indicator=True,validate="1:1")
    assert ver._merge.eq("both").all()
    align(ver.share,ver.w)
    store("port",v)
    cohort=v.groupby("index0").agg(papers=("k","sum"),topics=("k","size"),dominance=("share","max"))
    p=pre.groupby("index0").agg(team=("team","mean"),medteam=("team","median"),maxteam=("team","max"),
        years=("yr","nunique"),frac_home=("inside","mean"),frac_small=("small","mean"))
    for table in [cohort,p]:
        for col in table:d[col]=d.index0.map(table[col]).fillna(0)
    for name in ["papers","topics","years","team","maxteam"]:d["log"+name]=np.log1p(d[name])
    d["profiled"]=d.papers.gt(0).astype(int)
    assert d.loc[d.placed==1,"profiled"].eq(1).all()
    store("data",d)
    log("known origin profiles",int(d.profiled.sum()),"zero pre-move papers with topic",len(d)-int(d.profiled.sum()),"verified",len(ver))

if __name__=="__main__":
    if "base" in sys.argv[1:] or len(sys.argv)==1:build_base()
    if "profile" in sys.argv[1:] or len(sys.argv)==1:profiles()
