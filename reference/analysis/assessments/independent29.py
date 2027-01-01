"""Second construction, from archived derived files rather than the fresh snapshot run."""
from pathlib import Path
import pandas as pd,numpy as np,os,json
R=Path(os.environ['R']);V=R/'private';W=Path(os.environ['W'])/'run/derived'
def take():
 v=pd.read_parquet(W/'regional_base.pq',columns=['a','a0','orig','B','prevA','lastA','p0','h0','J','period','dom'])
 y=pd.read_parquet(W/'verified_years.pq',columns=['a','y','c','r']).merge(v[['a','a0','B']])
 y=y[(y.c==y.a0)&(y.y>y.B)&(y.y<=y.B+10)].drop_duplicates(['a','y'])
 t=y.merge(y[['a','y']].assign(y=y.y+1),on=['a','y']).sort_values(['a','y']).drop_duplicates('a')
 q=v.merge(t[['a','y','r']].rename(columns={'y':'L','r':'p1'}))
 q=q[(q.B<=2014)&(q.p0>0)&(q.p1>0)&(q.J>=5)&(q.L-q.B>=2)].copy()
 assert len(q)==10595
 z=pd.read_parquet(W/'cand_inst.pq',columns=['a','y','i']).merge(q[['a','L','prevA','lastA']])
 f=z[(z.y==z.prevA)|(z.y==z.lastA)].groupby('a').i.agg(set)
 h=z[z.y==z.L].groupby('a').i.agg(set)
 q['nold']=q.a.map(f.map(len));q['nnew']=q.a.map(h.map(len))
 q['shape']=np.select([(q.nold==1)&(q.nnew==1),(q.nold==2)&(q.nnew==1)],['one-one','two-one'],default='other-multiple')
 q['arm']=np.where(q.h0==1,'hub','other')
 q['route']=np.where([len(f.loc[a]&h.loc[a])>0 for a in q.a],'O',np.where(q.p0==q.p1,'A','D'))
 assert q.route.value_counts().to_dict()=={'D':4737,'O':4060,'A':1798}
 q['cell']=q.groupby(['orig','period','dom']).ngroup()
 n=q.groupby(['cell','h0']).a.transform('size');m=q.groupby('cell').a.transform('size')-n
 q['wt']=np.minimum(1.,m/n)
 q['band']=np.array(['low','middle_low','middle_high','high'])[np.searchsorted([.25,.50,.75],q.wt)]
 assert (q.wt>0).sum()==10258
 past=pd.read_csv(Path(os.environ['K'])/'KEY.csv',usecols=['a'])
 w=q[(q.wt>0)&~q.a.isin(past.a)&(q.route!='D')].copy()
 w['type']=np.where(w.route.eq('O'),w['shape'],'all')
 sd=json.loads((V/'randomness.json').read_text())
 out=[];orig=pd.read_csv(V/'O_allocation.csv').set_index(['arm','shape','band'])
 for route in ('O','A'):
  generator=np.random.Generator(np.random.PCG64(int(sd['draw_'+route],16)))
  g=w[w.route.eq(route)]
  batches={j:i.sort_values('a')for j,i in g.groupby(['arm','type','band'],sort=True)}
  if route=='A':
   planned={}
   for arm in ('hub','other'):
    vals={j:len(t)*sum(t.wt*t.wt)for j,t in batches.items()if j[0]==arm}
    sizes={j:min(len(batches[j]),2)for j in vals}
    while sum(sizes.values())<60:
     j=max((k for k in vals if len(batches[k])>sizes[k]),key=lambda k:vals[k]/(sizes[k]*(sizes[k]+1)))
     sizes[j]+=1
    planned.update(sizes)
  for k,t0 in sorted(batches.items(),key=lambda x:'/'.join(x[0])):
   n=int(orig.loc[k,'n300']) if route=='O'else planned[k]
   out.append(t0.iloc[generator.choice(len(t0),size=n,replace=False)])
 new=pd.concat(out,ignore_index=True)
 assert len(new)==new.a.nunique()==420
 print('Fresh frame',w.groupby(['route','arm']).size().to_dict(),flush=True)
 print('Selections',new.groupby(['route','arm']).size().to_dict(),flush=True)
 new[['a','route','arm','shape','nold','nnew','band','orig','period','dom','prevA','lastA','L','wt']].sort_values('a').to_parquet(V/'independent.pq',index=False)
 if (V/'mapping.csv').exists():
  verify()
def verify():
 a=pd.read_parquet(V/'independent.pq').reset_index(drop=True)
 b=pd.read_csv(V/'mapping.csv',float_precision='round_trip').sort_values('a').reset_index(drop=True)
 pd.testing.assert_frame_equal(a,b[a.columns],check_dtype=False,rtol=0,atol=1e-13)
 print('Both independent paths match all 420 and weights',flush=True)
 (R/'audit/independent.txt').write_text('Two independent cohort implementations yielded the same 420 people, periods, groups, affiliation pattern and comparison weights.\n')
if __name__=='__main__':take()
