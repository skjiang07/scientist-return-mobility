"""Verify which prior destination signals come from own bylines, organizational groups and mixed-country years."""
from paths33 import *
import duckdb

def main():
    d=pop("timing2")
    q=d[(d.Au==1)&(d.placed==1)].copy()
    db=duckdb.connect()
    db.execute("set threads=4; set memory_limit='4GB'")
    ins=pd.concat([pd.read_parquet(EXT/("inst_"+pool+".pq")) for pool in ("main","second")],ignore_index=True)
    dest=ins[ins.new][["a","i","family"]].drop_duplicates().merge(q[["index0","a"]],on="a")
    db.register("target",dest)
    db.register("cohort",q[["index0","a","lastA","L","a0","B"]])
    db.execute(f"""create temp table obs as
        select h.index0,h.a,p.y,p.wid,max(p.team) as team from cohort h
         join read_parquet('{PEO}/paper_list.pq') p using(a)
         where p.y>h.lastA and p.y<=h.L-2 group by all;
        create temp table addresses as select s.i,s.j,s.wid,l.family from
         read_parquet('{PEO}/paper_authors/*.pq') s join read_parquet('{PEO}/institutions.pq') l using(i)
         semi join obs using(wid);""")
    check=db.sql(f"""with all_sources as (
          select p.index0,p.y,u.i,u.family,p.team,u.j=p.a as own,true as proof
          from obs p join addresses u using(wid) where p.team<=50
          union all
          select h.index0,t.y,t.i,e.family,0,true,false from cohort h
          join read_parquet('{PEO}/institution_years.pq') t using(a)
          join read_parquet('{PEO}/institutions.pq') e using(i)
          where t.y>h.lastA and t.y<=h.L-2),
        hits as (
         select u.index0,u.y,u.own,u.proof,u.i=t.i as exact_id from all_sources u join target t using(index0,family))
        select w.index0,min(w.y) first_hit,min(w.y)filter(where own) own_year,
         bool_or(own) as any_self, bool_or(proof and own) as own_paper, bool_or(proof and own and exact_id) as own_paper_sameid,
         bool_or(own and exact_id) as own_identifier,bool_or(not own) as any_co,
         bool_or(own and yr.c=h.a0) as in_country, bool_or(own and rawyear.c=-1) as multi,
         bool_or(own and w.y<h.L-2) as earlier_than_lag2,
         bool_or(own and w.y<h.L-3) as earlier_than_lag3,
         bool_or(own and w.y>h.B) as after_B, count(distinct w.y) filter (where own) as self_years
         from hits w join cohort h using(index0)
          left join read_parquet('{RAW}/compact/author_years.pq') rawyear on rawyear.a=h.a and rawyear.y=w.y
          left join read_parquet('{PEO}/confirmed_years.pq') yr on yr.a=h.a and yr.y=w.y
        group by w.index0 order by w.index0""").df()
    db.close()
    a=q.loc[q.hit_at_confirm.eq(1)].set_index("index0")
    assert set(check.index0)==set(a.index)
    align(check.any_self,a.loc[check.index0,"hit_own"])
    align(check.first_hit,a.loc[check.index0,"first_seen"])
    align(check.own_year.fillna(9999),a.loc[check.index0,"first_self"])
    r=d.merge(check,on="index0",how="left",validate="1:1")
    col=["any_self","own_paper","own_paper_sameid","own_identifier","any_co","in_country","multi",
           "earlier_than_lag2","earlier_than_lag3","after_B"]
    for c in col:r[c]=r[c].astype("boolean").fillna(False).astype(int)
    r["self_repeated"]=r.self_years.fillna(0).ge(2).astype(int)
    r["only_co"]=((r.any_self==0)&(r.any_co==1)).astype(int)
    r["only_profile"]=((r.any_self==1)&(r.own_paper==0)).astype(int)
    r["clean_own_paper"]=r.Au-r.own_paper
    r["clean_id"]=r.Au-r.own_identifier
    r["uninterrupted"]=r.Au-r.in_country
    r["no_self"]=r.Au-r.any_self
    r["no_repeated"]=r.Au-r.self_repeated
    r["interval_hit"]=r.hit_at_confirm
    r["confirmed_2yr"]=r.Au*r.same_id_two
    results=[]
    extra=col+["self_repeated","only_co","only_profile","clean_own_paper","clean_id","uninterrupted",
                "no_self","no_repeated","interval_hit","confirmed_2yr"]
    for name,m in [("t57",r.main&r.placed.eq(1)),("dep",r.main&r.profiled.eq(1)),
            ("later",~r.main&r.placed.eq(1)),("early",r.main&r.placed.eq(1)&r.k.le(5)),
            ("late_return",r.main&r.placed.eq(1)&r.k.ge(6))]:
        b=balanced(r,restriction=m)
        e,_,_=fit(b,outcomes=["Au"]+extra,check=True)
        e["count"]=e.outcome.map(b[["Au"]+extra].sum())
        results.append(e.assign(sample=name,Au_count=b.Au.sum()))
    out=agg("address_verification",pd.concat(results,ignore_index=True))
    log(out.query("sample=='t57'")[["outcome","count","value","lo","hi"]].round(3).to_string(index=False))
if __name__=="__main__":main()
