"""Candidate endpoints for the full set of confirmed returns. No identities exported."""
from base25 import *
from spread25 import cells,agg
def make():
 r=pd.read_parquet(private('returns')).query('B<=2014').copy().reset_index(drop=True)
 assert len(r)==18666
 m=read('institution_years',['a','y','i']).merge(r[['a','orig','lastA','prevA','L']],on='a')
 e=read('institutions',['i','rprimary','cc'])
 p=m[(m.y==m.lastA)|(m.y==m.prevA)|(m.y==m.L)].copy()
 x=p.merge(e,on='i',how='left',validate='many_to_one')
 assert ((x.cc==x.orig)|x.cc.isna()).all()
 x['r']=x.rprimary.fillna(0).astype(int)
 loc=pd.read_parquet(private('own_activity')).set_index(['a','y']).r
 z=read('confirmed_years',['a','y','c','r']).set_index(['a','y'])
 def find(year):
  k=pd.MultiIndex.from_arrays([r.a,year])
  return z.r.reindex(k).fillna(0).to_numpy(dtype=int)
 for k in [-1,1,2,3]:r['post'+str(k)]=find(r.L+k)
 r['pre']=find(r.lastA)
 r['earlier']=find(r.prevA)
 for j,label in enumerate(['initial','final']):
  prev=(x.y!=x.L) if j==0 else (x.y==x.L)
  opts=x[prev].groupby('a').r.agg(lambda s:tuple(sorted(set(int(t)for t in s if t>0))))
  assert r.a.isin(opts.index).all()
  val='p'+str(j)
  r[label]=r.a.map(opts)
  r[label+'_missing']=r.a.isin(x.loc[prev&x.r.eq(0),'a'])
  zz=r[r[val]>0]
  assert zz[label].map(len).eq(1).all()and np.array_equal(zz[label].str[0],zz[val])and not zz[label+'_missing'].any()
  for cc,g in r.groupby('orig'):
   assert all(rc()[m][:2]==cc for s in g[label] for m in s)
 printlog('population',len(r))
 h=ranked(active5())
 hubs=h[h.hub==1].groupby(CP).r.agg(set)
 for j,s in enumerate(['initial','final']):
  r['status'+str(j)]=[int(min(a)==max(a))*int(max(a)) if len(a)==1 else -1 for a in [{int(t in hubs[key]) for t in group} for key,group in zip(zip(r.orig,r.period),r[s])]]
  printlog(s,'unresolved',r[s+'_missing'].sum(),'no named',r[s].str.len().eq(0).sum(),'known hub class',r['status'+str(j)].ge(0).sum())
 printlog('both with candidates',((r.initial.str.len()>0)&(r.final.str.len()>0)).sum())
 r.to_parquet(private('locall'),index=False)
 m=read('movers')
 d=load()
 known=m[(m.p0>0)&(m.B<=2014)]
 s=[]
 for stage,v,col in [('departures',known,'h0'),('returned',r[r.p0>0],'h0'),('placed',d,'h0'),('destination',d,'h1')]:
  s.append(dict(stage=stage,n=len(v),hubs=v[col].sum(),**avg(v.orig,v[col])))
 csvout(s,'funnel')
if __name__=='__main__':make()
