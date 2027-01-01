"""Read-only, independent checks of reconstructed person/year and institution tables. All row level output remains private."""
from conf import *
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
R=T/'private'
U=R/'people'
def readp(n,cols=None,root=U):return pd.read_parquet(root/(n+'.pq'),columns=cols)
def table(t,tab):t.to_csv(Z/(tab+'.csv'),index=False)
def dbprep():
 db=duckdb.connect()
 db.execute("set threads=3; set memory_limit='3GB';set preserve_insertion_order = false;")
 for p in U.glob('*.pq'):
  db.execute(f'''create view {p.stem} as select * from read_parquet('{p}')''')
 return db
def loc(places):
 z=places[['lon','lat']].dropna()
 a,b=np.deg2rad(z.to_numpy()).T
 x=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]*6371000
 pts,ind=np.unique(x.round(3),axis=0,return_inverse=True)
 pairs=cKDTree(pts).query_pairs(1,output_type='ndarray')
 m=csr_matrix((np.ones(len(pairs)),(pairs[:,0],pairs[:,1])),shape=(len(pts),)*2)
 ids=connected_components(m,directed=False)[1][ind.ravel()]
 return dict(zip(places.loc[z.index,"i"],ids))
def calc():
 db=dbprep()
 d=db.sql("""with ret as
 (select a, h2.y as L, h2.r as p1 from movers m join confirmed_years h2 using(a)
 join confirmed_years h1 using(a)
 where h1.y+1=h2.y and h1.y>B and h2.y<=B+if(B<=2014,10,5)
 and h1.c=m.a0 and h2.c=m.a0 qualify row_number() over (partition by a order by h2.y)=1)
 select m.*, L, p1, L-B as k from movers m join ret using(a) order by a""").df()
 assert d.a.is_unique
 d['late']=(d.k>5).astype(np.int8)
 d['known']=(d.p1>0)&(d.p0>0)
 d['S']=d.known&(d.p0==d.p1)
 d['secondary']=d.B>2014
 db.register("ppl",d)
 year=db.sql("""select a,y,i,y in(prevA,lastA) as old, y=L as destination, y=L-1 as firsthome, y>=B and y<=L-2 as betweenB,
            y<=L-2 and y>=firstH as ab, y<=L-3 and y>B as gapab, y in (B,firstH) as startab,
            y<=L+2 and y>L as after from institution_years join ppl using(a)
            where y in(prevA,lastA) or y between firstH and L+2""").df()
 e=readp('institutions');x=year[year.old|year.destination];locations=loc(e[e.i.isin(x[x.a.isin(d.a[d.known])].i)])
 ii=e.set_index('i')
 gg=ii.family.to_dict()
 for name,match in [('f','old'),('t','destination'),('before','firsthome'),('ab','betweenB'),('gap','gapab'),('start','startab'),('after','after')]:
  inst=year[year[match]].groupby('a').i.agg(frozenset)
  d[name]=[inst.get(v,frozenset())for v in d.a]
 def key(v):
  return frozenset(gg.get(i,-i)for i in v)
 for name in ('f','t'):
  d[name+'g']=d[name].map(key)
  d[name+'s']=d[name].map(lambda q:frozenset(locations[i] for i in q if i in locations))
 for a,b,c in [('O','f','t'),('G','fg','tg'),('P','fs','ts'),('lag','t','before'),('continued','ab','f'),('dest_early','ab','t'),('early_old','start','f'),('follow','t','after'),('atold2','f','before')]:
  d[a]=[not u.isdisjoint(v)for u,v in zip(d[b],d[c])]
 d['P']|=d.G
 assert (d.O<=d.G).all()
 print('institution but inconsistent area',[(h,len(d.loc[d.known&d[h]&~d.S]))for h in 'OGP'])
 d['flag']=d.O | d.continued
 d['single']=(d.f.map(len)==1)&(d.t.map(len)==1)
 for s in [0,1]:
  p=d[d.secondary==s];print('sample',s,len(p),len(p[p.known]),pd.crosstab(p.p0>0,p.p1>0).to_dict())
  print('check',p.known.sum(),p.loc[p.known,['O','G','P','S','late']].sum().to_dict(),'0 field',sum(p[p.known].field==0),'L end',p.L.max())
  print('abroad on file all returned',p.loc[p.known].groupby(['O'])[['continued','dest_early','lag']].mean().round(4).to_dict())
 assert (len(d),d.known.sum())==(18666+4871,10595+2555)
 tab=d.groupby(['secondary','orig',d.p0.gt(0).rename('origin_geocoded'),d.p1.gt(0).rename('destination_geocoded')]).agg(N=('a','size'),O=('O','sum'),Late=('late','sum')).reset_index()
 table(tab,'origin_destination')
 linked=readp('links_before');linked=linked[linked.i.isin(gg)]
 by=linked.groupby('a').i.agg(lambda x:key(set(x))).to_dict()
 d['prev']=[by.get(a,frozenset())for a in d.a]
 d['linked']=[bool(z&q)for z,q in zip(d.prev,d.tg)]
 print('old group missing in link list',sum((z-q)!=set()and len(q)>0 for z,q in zip(d.fg,d.prev)))
 db.register('ppl',d[['a','B','firstH','prevA','lastA','L','a0','p0']])
 feat=db.sql("""select a,count(distinct wid) filter(y between B-3 and B) as npub, count(distinct wid) filter(y between firstH-5 and firstH-1) as prepub,
  count(distinct wid) filter(y=B or y=firstH) as hostpub,
  count(distinct y) filter(y between B and L-2 and c=a0) as isolated,
  count(distinct y) filter(y between B and L-2 and c!=a0 and c>0) as awayyrs,
  count(distinct y) filter(y between L+1 and L+2 and c=a0) as next2,
  count(distinct wid)filter(y=L or y=L-1) as athome,
  count(distinct y) filter(y between prevA and lastA and c=a0) as prevyrs
  from paper_list join ppl using(a) group by a""").df()
 d=d.merge(feat,on='a')
 assert len(d)==23537
 d.to_pickle(R/'cases.pkl')
 print('field counts',pd.crosstab(d.loc[d.known&~d.secondary].dom,d.loc[d.known&~d.secondary].O).to_dict())
if __name__=='__main__':calc()
