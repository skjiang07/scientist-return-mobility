"""Diagnostic reference among similarly observed domestic careers.
Excludes all archived movers. Match the exact two baseline dates and location, and
the two home re-observation dates. Require a single domestic country through L.
Nothing here estimates the effect of an overseas spell.
"""
from base25 import *
def design():
 db=dbnew();root=WORK/'compact'; ay=WORK/'ay'
 focal=pd.concat([load('main').assign(cohort=0),load('second').assign(cohort=1)],ignore_index=True)
 focal['rid0']=focal.index
 m=read('movers',['a'])
 acti=pd.read_parquet(private('own_activity'))
 for lab,y in [('a0mask','lastA'),('prevmask','prevA'),('postmask','Lm')]:
  focal['Lm']=focal.L-1
  focal=focal.merge(acti[['a','y','fields']].rename(columns={'fields':lab,'y':y}),on=['a',y],how='left',validate='one_to_one')
  focal[lab]=focal[lab].fillna(0).astype('int64')
 pre=read('paper_list',['a','y','f','r','wid'])
 pre=pre[pre.f>0].merge(focal[['a','p0','lastA','prevA']],on='a')
 pre=pre[(pre.y==pre.lastA)|(pre.y==pre.prevA)]
 pre=pre[(pre.r==pre.p0)&(pre.y>=1993)]
 pr=pre.groupby(['a','f'],as_index=False).agg(papers=('wid','nunique'),recent=('y','max'))
 fld=pr.sort_values(['a','papers','recent','f'],ascending=[True,False,False,True]).drop_duplicates('a').set_index('a').f
 focal['subject']=focal.a.map(fld).fillna(0).astype(int)
 assert ((focal.subject==0)|(((focal.a0mask|focal.prevmask).to_numpy() & np.left_shift(1,focal.subject.to_numpy()))!=0)).all()
 printlog('eligible dates',len(focal), (focal.subject>0).sum(), (focal.postmask>0).sum())
 start=db.sql(f"""select a,min(y)::integer as firstseen from read_parquet('{root}/author_year/*.pq') semi join m using(a) where y<=2024 and (c<>0 or w>0) group by a""").df()
 focal=focal.merge(start,on='a',how='left',validate='one_to_one')
 assert focal.firstseen.notna().all()
 focal['obsyears']=focal.lastA.astype(int)-focal.firstseen
 focal['agecat']=np.digitize(focal.obsyears,[3,7,13,21])
 focal['precond']=(focal.prevmask>0)&(focal.a0mask>0)&(focal.postmask>0)&(focal.subject>0)
 focal.to_parquet(private('peer_cases'),index=False)
 cases=focal[focal.precond][['rid0','a0','p0','prevA','lastA','L','agecat','subject','h0','p1','D','h1','period']]
 db.register('cases',cases)
 hist=WORK/'peers';hist.mkdir(exist_ok=True)
 printlog('partitioning histories')
 pol=hist/'records'
 if not (pol/'_ok').exists():
  db.execute(f"""copy(
  select v.a,v.y,v.c,v.a%64 as part from read_parquet('{root}/author_year/*.pq') v anti join m using(a)
  where y<=2024 and (c<>0 or w>0))to '{pol}'(format parquet, compression zstd, partition_by(part),overwrite_or_ignore)""")
  (pol/'_ok').touch()
 for j in range(64):
  where=hist/f'{j:02d}.pq'
  if where.is_file():continue
  db.execute(f"""create or replace temp table civil as
    with h as (select a,y,c from read_parquet('{pol}/part={j}/*.parquet',hive_partitioning=false)),
    first_country as (select a,min(y) as seen,arg_min(nullif(c,0),y) as cc from h where y<=2018 group by a)
    select h.a,seen,cc,coalesce(min(y) filter(where c<>0 and c<>cc),3000) as cend
    from h join first_country f using(a) where cc>0 group by h.a,seen,cc;
    create or replace temp table ok as select t.a,t.y,t.r,t.fields,c.seen,c.cc,c.cend from read_parquet('{ay}/{j:02d}.pq') t join civil c using(a)
    where t.y<c.cend;
    create or replace temp table pairs as
    select t.a,t.y,t.r,t.fields,t.seen,t.cc,t.cend,p.y as earlier,p.fields as other
    from ok t join ok p on t.a=p.a and t.r=p.r and p.y<t.y and p.y>=t.y-6
    where t.y<=2018;
    create or replace temp table base as
    select t.a,u.rid0,u.L,u.p0,u.h0,u.period,t.y,t.seen,u.agecat
    from pairs t join cases u on t.r=u.p0 and t.y=u.lastA and t.earlier=u.prevA and t.cc=u.a0 and u.L<t.cend
    where (((t.fields | t.other) >> u.subject::int) & 1)=1;
    copy (select b.rid0,b.a,t.r,t.r<>b.p0 as switched,t.r=z.r as stable,
      (case when b.y-b.seen<3 then 0 when b.y-b.seen<7 then 1 when b.y-b.seen<13 then 2 when b.y-b.seen<21 then 3 else 4 end)=b.agecat as age_ok
      from base b join ok t on b.a=t.a and b.L=t.y join ok z on b.a=z.a and z.y=b.L-1
      )to '{where}'(format parquet,compression zstd)
    """)
  if j%8==7:printlog('peers',j+1)
 printlog('pairs and controls',db.sql(f"select count(*),count(distinct rid0),count(distinct a)from read_parquet('{hist}/*.pq')").fetchone())
 db.close()
 import shutil
 assert pol.resolve()==WORK/'peers'/'records'
 shutil.rmtree(pol)
if __name__=='__main__':design()
