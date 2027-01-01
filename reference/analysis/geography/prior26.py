"""Build baseline predictors in all people before the outcome occurs.
Only use counts. Neither destination-year information nor non-return as a predictor."""
from core26 import *
def create():
 db=duckdb.connect()
 db.execute(f"set threads=3; set preserve_insertion_order=false; set memory_limit='3GB';set temp_directory='{R}/private/sqltemp'")
 db.execute(f"""
 create temp table d as select * from read_parquet('{PEOPLE}/movers.pq');
 create temp table g as select i,cc,rprimary r,family from read_parquet('{PEOPLE}/institutions.pq');
 create temp table old as select distinct x.a,g.family from read_parquet('{PEOPLE}/institution_years.pq') x join d using(a) join g using(i)
   where d.orig=g.cc and d.p0>0 and (x.y=d.prevA or x.y=d.lastA);
 create temp table publication as select x.a,x.wid,max(x.team) team,x.y, min(x.c) c,min(x.r) r,
     d.orig,d.a0,d.p0,d.lastA,d.prevA,d.B,d.firstH
  from read_parquet('{PEOPLE}/paper_list.pq') x join d using(a)
  where x.y between d.firstH-5 and d.B group by all;
 create temp table targets as select a,wid,orig,p0,lastA,y from publication
  where c=a0 and team<=50 and y<=lastA;
 create temp table shared as select distinct wid,j,i from read_parquet('{PEOPLE}/paper_authors/*.pq') semi join targets using(wid) where j>0;
 create temp table geo as
  select t.a,t.wid,s.j,g.family,g.cc=t.orig as domestic,
  (g.cc=t.orig and t.p0=g.r and t.p0>0) as local0,
  (g.cc=t.orig and t.p0<>g.r and t.p0>0) as elsewhere,
  (o.a is not null) as old
  from targets t join shared s on (t.wid=s.wid) left join g using (i) left join old o on (o.a=t.a and o.family=g.family);
 create temp table byname as
  select a,j,bool_or(domestic) as domestic,bool_or(old) as on_old,bool_or(local0 and not old) as alt,bool_or(elsewhere) as out0
  from geo where a<>j group by all;
 create temp table collaborations as
  select a, count(*) as peers, count(*) filter(domestic) as domestic_peers,
  count(*) filter(on_old) as old_peers, count(*) filter(alt) as alt_peers, count(*) filter(out0) as other_peers,
  count(*) filter(alt and not coalesce(out0,false) and not on_old) as exclusive_alt,
  count(*) filter(out0 and not coalesce(alt,false) and not on_old) as exclusive_other,
  count(*) filter(alt and out0) as shared_peers from byname group by all;
 create temp table other_orgs as
  select a,
   count(distinct family) filter(a<>j and local0 and not old) as alt_orgs,
   count(distinct family) filter(a<>j and elsewhere) as other_orgs,
   count(distinct family) filter(a=j and local0 and not old) as own_alt,
   count(distinct family) filter(a=j and elsewhere) as own_other,
   count(distinct wid) filter(a<>j and local0 and not old) as alt_papers,
   count(distinct wid) filter(a<>j and elsewhere) as other_papers from geo group by all;
 create temp table author_base as
  select a, count(*) filter(y<=lastA and c=a0) as origin_papers,
  count(*) filter(y<=lastA and c=a0 and team<=50) as in_scope,
  avg(least(team,51)) filter(y<=lastA and c=a0) as mean_team,
  count(*) filter(y<=lastA and c=a0 and r=0) as ambiguous,
  count(*) filter(y<=lastA and (c<=0 or r<=0)) as unclear,
  count(distinct y) filter(y<=lastA and c=a0) as active_years,
  count(*) filter(y>=firstH) as abroad_papers,
  count(distinct y) filter(y>=firstH) as hosts_years,
  count(*) filter(y>=firstH and c<=0) as ambiguous_host
  from publication group by all;
 """)
 b=db.sql("""select * from d left join author_base using(a) left join collaborations using(a) left join other_orgs using(a)
 left join (select a,count(*) old_groups from old group by a) using(a) order by a""").df()
 assert b.a.is_unique and len(b)==133860
 assert (b[b.p0!=0].old_groups>0).all()
 h=hubs()
 b=b.merge(h[['orig','period','rid','share','n','totalhub','hub']].rename(columns={'rid':'p0','share':'share0','n':'base_n'}),on=['orig','period','p0'],how='left',validate='m:1')
 assert (b[b.p0>0].h0==b[b.p0>0].hub.fillna(0)).all()
 r=pd.read_parquet(private('returns'))
 r=r[r.k.le(np.where(r.B.le(2014),10,5))]
 b=b.merge(r[['a','k','p1','L']],on='a',how='left',validate='one_to_one')
 b['confirmed']=b.k.notna()
 b['resolved']=b.p0.gt(0)&b.p1.gt(0)
 b=b.fillna(0)
 assert b.loc[b.B<=2014,'resolved'].sum()==10595 and b.loc[b.B<=2014,'confirmed'].sum()==18666
 assert b.loc[b.B>=2015,'resolved'].sum()==2555 and b.loc[b.B>=2015,'confirmed'].sum()==4871
 assert (b.prevA<b.lastA).all() and (b.lastA<b.firstH).all() and (b.firstH<b.B).all()
 b.to_parquet(R/'private/predictors.pq',index=False)
 rows=[]
 for pool,ix in [('main',b.B<=2014),('second',b.B>2014)]:
  for label,q in [('all',ix),('known_origin',ix&(b.p0>0)),('known_return',ix&(b.p0>0)&b.confirmed),('paired',ix&b.resolved)]:
   block=b[q]
   rows.append(dict(pool=pool,stage=label,n=len(block),countries=block.orig.nunique(),**{k:int(block[k].gt(0).sum())for k in ['in_scope','ambiguous','old_groups','peers','domestic_peers','old_peers','alt_peers','other_peers','own_alt','own_other','abroad_papers','ambiguous_host']}))
 print(save26(rows,'prior_coverage').to_string(index=False))
if __name__=='__main__':create()
