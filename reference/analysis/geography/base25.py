"""Common data, location status and country-level inference."""
from env24 import *
import settings
import duckdb
from functools import lru_cache
from scipy.stats import binomtest,t as student
CP=['orig','period']; CEL=CP+['dom']
cohorts={'main':'B<=2014','second':'B>=2015','five_years':'B>=1998'}
def dbnew():
 db=duckdb.connect();db.execute(f"set threads=4; set preserve_insertion_order=false; set memory_limit='5GB';set temp_directory='{WORK}/temporary'")
 return db
def compact(n):return pd.read_parquet(WORK/'compact'/(n+'.pq'))
def act():return compact('active_authors').rename(columns={'cc':'orig','rid':'r','authors':'n'})
def total(d): return pd.Series(np.ones(len(d),int),index=d.index)
@lru_cache(maxsize=1)
def rc():return {v:k for k,v in settings.codes()[1].items()}
def periods(yr):
 return np.select([yr<=2004,yr<=2011],[0,1],default=2)
def active5(z=None):
 if z is None:z=act()
 sel=[z[z.y.between(b-5,b-1)].groupby(['orig','r'],as_index=False).n.sum().assign(period=j)for j,b in enumerate((1998,2005,2012))]
 return pd.concat(sel,ignore_index=True)
def ranked(z,keys=CP,thr=.2):
 h=z[z.n>0].copy().sort_values(keys+['n','r'],ascending=[True]*len(keys)+[False,True])
 assert not h.duplicated(keys+['r']).any()
 g=h.groupby(keys,sort=False)
 h['ord']=1+g.cumcount()
 h['J']=g.r.transform('size')
 h['hub']=(h.ord<=np.ceil(thr*h.J)).astype(int)
 h['share']=h.n/g.n.transform('sum')
 h['totalhub']=(h.share*h.hub).groupby([h[k] for k in keys]).transform('sum')
 return h
def attach(d,h,keys=CP,validate=False):
 d=d.reset_index(drop=True).copy()
 h=h.copy()
 a=h.set_index(keys+['r'])
 for j in ('0','1'):
  lab='p'+j
  u=pd.MultiIndex.from_frame(d[keys+[lab]].rename(columns={lab:'r'}))
  q=a.reindex(u)
  if validate and j=='0':
   z=d.p0>0
   assert (d.loc[z,'h0'].values==q.hub.fillna(0).values[z]).all()
  d['h'+j]=q.hub.fillna(0).astype(int).values
  d['size'+j]=q.n.fillna(0).values
  d['rank'+j]=q.ord.values
  d['mass'+j]=q.share.fillna(0).values
 f=h.drop_duplicates(keys).set_index(keys)
 v=f.reindex(pd.MultiIndex.from_frame(d[keys]))
 d['J']=v.J.values; d['stock_hub']=v.totalhub.values
 d['D']=d.p0.ne(d.p1)
 d['S']=~d.D
 d['G']=d.h1-d.h0
 d['direction']=np.where(d.h0,'H','U').astype('U1')
 d['direction']=d.direction+np.where(d.h1,'H','U')
 d['path']=np.where(d.D,d.direction,'local')
 d['chance']=(d.stock_hub-d.h0*d.mass0)/(1-d.mass0).replace(0,np.nan)
 d['delta']=d.h1-d.chance
 return d
def summaries(a,ci=True,alpha=.05):
 out=dict(value=a.theta,clusters=a.G,eff=a.effective())
 if a.G>=3 and a.se()>1e-12:
  jlo,jhi,jp,low,hi=a.jackknife()
  out.update(jlo=jlo,jhi=jhi,jp=jp,min1=low,max1=hi)
  if ci and a.G>=6:
   l,h=a.ci(alpha=alpha);out.update(lo=l,hi=h,p=a.p())
 return out
def avg(g,x,w=None,mul=100,ci=True):
 xx=np.asarray(x,float)
 if w is None:w=np.ones_like(xx)
 w=np.asarray(w,float)
 ok=np.isfinite(xx)&np.isfinite(w)&(w>0)
 if not ok.any():return dict(value=np.nan)
 a=pub.Stat(np.asarray(g)[ok],mul*xx[ok]*w[ok],w[ok])
 return summaries(a,ci=ci)
def sdif(g,y1,m1,y0,m0,ci=True):
 a=pub.Stat(g,100*np.asarray(y1,float),np.asarray(m1,float),100*np.asarray(y0,float),np.asarray(m0,float))
 return summaries(a,ci=ci)
def holm(p):
 p=np.asarray(p,float); k=np.argsort(p)
 m=np.minimum(1,np.maximum.accumulate(p[k]*np.arange(len(p),0,-1)))
 return m[np.argsort(k)]
def tables():
 m=read("movers")
 assert len(m)==133860 and m.a.is_unique
 r=pub.returns(m)
 assert r.a.is_unique
 h=ranked(active5())
 assert h.r.map(rc()).str[:2].eq(h.orig).all()
 csvout(h.assign(area=h.r.map(rc())).drop(columns='r'),'hub_map')
 stats=[]
 for pool,num in [('main',10595),('second',2555),('five_years',8052)]:
  d=pub.sample(r,pool)
  assert len(d)==num
  d=attach(d,h,validate=True)
  x=pub.institutions(d)
  for rule in ('identifier','group','site'):
   d[rule]=pub.Links(d,x,rule).O
  d['O']=d.identifier
  d['A']=d.S&~d.O
  assert not (d.O&d.D).any()
  d['late']=(d.k>=6).astype('int8')
  d=d.merge(read('person_index',['a','index0']),on='a',validate='one_to_one')
  assert len(d)==num and d.a.is_unique
  for j in (0,1):
   assert d['p'+str(j)].map(rc()).str[:2].eq(d.orig).all()
  printlog(pool,len(d),'OAD',d.O.sum(),d.A.sum(),d.D.sum(),'D directions',d[d.D].path.value_counts().to_dict(), 'H',d.h0.sum(),d.h1.sum(),'G',100*d.G.mean())
  if pool=='main':
   assert (d.O.sum(),d.A.sum(),d.D.sum())==(4060,1798,4737)
   q=d.groupby('orig').agg(both=('a','size'),O=('O','sum'),A=('A','sum'),D=('D','sum'),hub=('h0','sum'),late=('late','sum'),O_group=('group','sum'),O_site=('site','sum'))
   z=pd.read_csv(Path(os.environ['G'])/'data/sample_by_country.csv').set_index('orig')
   assert (z.sort_index()[list(q)]==q).all().all()
  if pool=='five_years':
   assert (d.O.sum(),d.A.sum(),d.D.sum())==(3388,1207,3457)
   assert round(100*d.G.mean(),2)==-2.99
  d.to_parquet(private('people_'+pool),index=False)
  rr=r.query(cohorts[pool]); rr=rr[rr.k<= (10 if pool=='main' else 5)]
  sub=m.query(cohorts[pool])
  stats.append(dict(pool=pool,departures=len(sub),known_orig=(sub.p0>0).sum(),returned=len(rr),known_o=(rr.p0>0).sum(),known_d=(rr.p1>0).sum(),both=len(d),O=d.O.sum(),A=d.A.sum(),D=d.D.sum(),unranked0=d['rank0'].isna().sum(),unranked1=d['rank1'].isna().sum()))
 csvout(stats,'samples')
 r.to_parquet(private('returns'),index=False)
if __name__=='__main__':tables()
