"""Extend the archived annual geographic criterion to 2024, with the
distinct fields on the corroborating papers preserved as flags."""
from base25 import *
import shutil
def build():
 db=dbnew()
 reg=pd.DataFrame([(k[:2],v,settings.codes()[0][k[:2]]) for k,v in settings.codes()[1].items() if k[:2] in settings.ORIGINS],columns=['orig','r','homecode'])
 db.register('reg',reg)
 root=WORK/'compact'; year=WORK/'ay';year.mkdir(exist_ok=True)
 temp=WORK/'tmpact25'
 def parts(tag,sql):
  p=temp/tag
  if p.exists() and not (p/'_OK').is_file():shutil.rmtree(p)
  if not p.exists():
   p.mkdir(parents=True)
   db.execute(f"copy ({sql}) to '{p}'(format parquet,compression zstd, partition_by(part))")
   (p/'_OK').touch()
  printlog('ready',tag)
 parts('az',f"select a,y,r,f,a % 64 as part from read_parquet('{WORK}/az/*.pq')")
 parts('valid',f"select a, y,r,orig, a % 64 as part from read_parquet('{root}/author_year/*.pq') join reg using (r) where y between 1993 and 2024 and c=homecode")
 parts('weak',f"select distinct a, y::smallint as y,a % 64 as part from read_parquet('{root}/affiliation/*.pq') anti join (select i from read_parquet('{root}/institution_region.pq')where rprimary>0) using(i) where y between 1993 and 2024")
 for j in range(64):
  src=lambda var:f"read_parquet('{temp}/{var}/part={j}/*.parquet',hive_partitioning=false)"
  out=year/f'{j:02d}.pq'
  db.execute(f"""copy (
   select t.a,t.y,t.r,t.orig, bit_or(1::bigint << a0.f::int) as fields
   from (select v.a,v.y,v.r,v.orig from {src('valid')} v anti join {src('weak')} w using(a,y)) t
   join {src('az')} a0 using(a,y,r)
   group by all order by t.a,t.y)to '{out}' (format parquet,compression zstd)""")
  if j%16==15:printlog('activity',j+1)
 tab=db.sql(f"select orig,r,y,count(*) as n from read_parquet('{year}/*.pq') group by all order by orig,r,y").df()
 assert not tab.duplicated(['orig','r','y']).any()
 tab.to_parquet(private('annual'),index=False)
 old=act()
 v=old.merge(tab[tab.y<=2018],how='outer',on=['orig','r','y'],suffixes=('_old','')).fillna(0)
 printlog('annual',len(tab),int(tab.n.sum()),'check',len(old),int((v.n!=v.n_old).sum()),int((v.n-v.n_old).abs().sum()))
 assert (v.n==v.n_old).all()
 mo=load()
 db.register('mo',mo[['a','p0','p1','lastA','prevA','L']])
 coverage=db.sql(f"""select count(*) as records, count(distinct a) as n_people, sum((y=L and r=p1)::int) as dest, sum((y=lastA and r=p0)::int) as previous, sum((y=prevA and r=p0)::int) as older
 from read_parquet('{year}/*.pq') join mo using(a)""").df()
 printlog(coverage.to_dict(orient='records'))
 assert coverage.dest[0]==len(mo)
 tojson('activity_audit',dict(years=[1993,2024],n_cells=len(tab),active_years=int(tab.n.sum()),common_cells=len(old),mismatch=int((v.n!=v.n_old).sum()),check=coverage.to_dict(orient='records')))
 db.close()
 assert temp.parent==WORK and temp.name=='tmpact25'
 shutil.rmtree(temp)
if __name__=='__main__':build()
