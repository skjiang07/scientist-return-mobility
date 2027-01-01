"""Independent SQL reconstruction from country/year evidence and activity inputs,
direct enumeration of within-country and period pairs, and a check of field opportunities."""
from base25 import *
def plain(name):return pd.read_csv(RES/(name+'.csv'))
def run():
 db=dbnew()
 db.execute(f"""create temp table hub as
 with b as (select * from (values (0,1998),(1,2005),(2,2012))p(period,yr)),
 a as (select cc as orig,period,rid, sum(authors) as tally from read_parquet('{WORK}/compact/active_authors.pq') join b on y<yr and y>=yr-5 group by all)
 select orig,period,rid, case when row_number() over(partition by orig,period order by tally desc,rid)*5<=count(*) over(partition by orig,period)+4 then 1 else 0 end as H from a;
 create temp table loc as select * from read_parquet('{PEOPLE}/confirmed_years.pq');
 create temp table study as
 with q as (select m.a, m.orig, m.B, m.field, m.period, g.y as L,g.r as finish,case when u.r=v.r then u.r else 0 end as startarea
 from read_parquet('{PEOPLE}/movers.pq')m
 join loc u on m.a=u.a and u.y=m.prevA join loc v on m.a=v.a and v.y=m.lastA
 join loc g on m.a=g.a and g.y between m.B+2 and m.B+10 and g.c=m.a0
 join loc j on g.a=j.a and j.y=g.y-1 and j.c=m.a0 where m.B<=2014
 qualify row_number() over(partition by m.a order by g.y)=1)
 select q.*,h.H as fromH,v.H as toH from q left join hub h on q.orig=h.orig and q.period=h.period and q.startarea=h.rid
 left join hub v on q.orig=v.orig and q.period=v.period and q.finish=v.rid;
 create temp table paired as select * from study where finish>0 and startarea>0""")
 q=db.sql("""select count(*) as total,count(distinct a) as ids,count(*)filter(where finish>0 and startarea>0) as paired,count(*)filter(where fromH is not null and toH is not null) as ranked from study""").fetchone()
 assert q==(18666,18666,10595,10595)
 a=db.sql(f"""select count(*) from paired full outer join read_parquet('{private('people_main')}') p using(a)
 where startarea is distinct from p0 or finish is distinct from p1 or fromH is distinct from h0 or toH is distinct from h1 or p.L is distinct from paired.L""").fetchone()[0]
 assert a==0
 t=db.sql("""select orig,period,fromH,toH,count(*) as n from paired where finish<>startarea group by all order by all""").df()
 z=t.groupby(['fromH','toH']).n.sum()
 assert z.tolist()==[548,1020,1362,1807]
 pairs=db.sql("""select p.orig,p.period,count(*) as npairs,sum((p.startarea=q.startarea)::int) as at0,sum((p.finish=q.finish)::int) as at1
 from paired p join paired q on p.a<q.a and p.orig=q.orig and p.period=q.period group by all order by all""").df()
 u0=plain('concentration_blocks');u0=u0[(u0.pool=='main')&(u0.scope=='all')]
 zz=u0.merge(pairs,on=CP)
 assert len(zz)==len(pairs)==75 and (zz.npairs*2==zz.n*(zz.n-1)).all()
 z0=np.max(abs(zz.at0/zz.npairs-zz.distinct_pre))
 z1=np.max(abs(zz.at1/zz.npairs-zz.distinct_post))
 assert z0<1.e-10 and z1<1.e-10
 db.execute(f"""create temp table refs as select * from paired where startarea<>finish;
 create temp table valid as select a,r,y,orig,fields from read_parquet('{WORK}/ay/*.pq')
 where y<=2013 and y>=1993""")
 # Direct independent aggregation of all years and regions, followed by field selection.
 # Remove the focal author's own exposure in non-origin areas by separate subtraction.
 weights=db.sql("""with bins as (
 select orig,r,y,fields,count(*) as persons from valid group by all),
 sts as (select distinct orig,period,B,field from refs),
 exp as (select t.orig,t.period,t.B,t.field,d.r,sum(d.persons) as exp,coalesce(max(h.H),0) as hub from sts t
 join bins d on t.orig=d.orig and d.y between t.B-5 and t.B-1 and ((d.fields>>t.field::int) & 1)=1
 left join hub h on t.orig=h.orig and t.period=h.period and d.r=h.rid group by all),
 mine as (select x.a,t.r,count(*) as tot from refs x join valid t on x.a=t.a and t.y between x.B-5 and x.B-1 and ((t.fields>>x.field::int)&1)=1 group by all),
 grouped as (select x.a, sum((v.exp-coalesce(u.tot,0))*v.hub)/sum(v.exp-coalesce(u.tot,0)) as prob from refs x join exp v on x.orig=v.orig and x.B=v.B and x.field=v.field and x.period=v.period and x.startarea<>v.r
 left join mine u on x.a=u.a and u.r=v.r group by all)
 select * from grouped""").df()
 v=pd.read_parquet(private('cap_main'))
 u=v[v.D].merge(weights,on='a',validate='one_to_one');assert len(u)==4737
 diff0=(u.D_field-u.prob).abs().max();assert diff0<1.e-12
 db.close()
 r=plain('concentration');r=r[(r.scope=='all')&(r.pool=='main')&(r.weight=='n')].set_index('metric')
 assert abs(sum(r.loc['part_'+j,'value']for j in ['UH','HU','HH','UU'])-r.loc['distinct','value'])<1.e-8
 a0=plain('directions').iloc[0]
 assert a0.net==a0.UH-a0.HU==-342
 p=plain('by_group')
 c=p[(p.pool=='main')&(p['by']=='orig')][['level','n','U','H','D_U','D_H','UH','UU','HU','HH','Uh_pct','Hh_pct','net','G','before','after']]
 q=plain('concentration_groups');q=q[q['by']=='orig'][['level','distinct_before','distinct_after','distinct_value']]
 m=c.merge(q,on='level',validate='one_to_one').sort_values('n',ascending=False)
 assert len(m)==25 and m['net'].sum()==-342 and np.isclose(np.average(m.distinct_value,weights=m.n),r.loc['distinct','value'])
 csvout(m,'countries')
 out=dict(returns=18666,paired=10595,mismatches=a,all_crossers=int(z.sum()),cells=len(pairs),pairs_direct=int(pairs.npairs.sum()),error_at0=z0,error_at1=z1,field_checked=len(u),field_maxerror=diff0)
 tojson('independent_sql',out)
 printlog('SQL',out)
 for k in [1,10,30,50]:
  sub=m[m.D_U>=k]
  printlog(k,len(sub),sub.D_U.sum(),(sub.Uh_pct>50).sum(),(sub.net<0).sum(),(sub.distinct_value<0).sum(),((sub.Uh_pct>50)&(sub.distinct_value<0)).sum())
if __name__=='__main__':run()
