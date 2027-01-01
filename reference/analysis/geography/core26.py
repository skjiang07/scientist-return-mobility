"""Common definitions for the local extension. Requires a rebuilt v25 folder."""
from base25 import *
from pathlib import Path
from functools import lru_cache
import os,sys
R=Path(os.environ['R26'])
OUT26=R/'table'
def save26(df,base):
 df=pd.DataFrame(df)
 assert len(df)>0 and not set(df.columns).intersection('a i j wid name institution author_id raw client person index0 pid'.split())
 df.to_csv(OUT26/(base+'.csv'),encoding='utf-8-sig',index=False,float_format='%.12g')
 return df
def note26(obj,base):
 (OUT26/(base+'.json')).write_text(json.dumps(obj,indent=2,ensure_ascii=False,default=lambda a:a.item() if isinstance(a,np.generic)else str(a))+'\n')
@lru_cache
def hubs():
 t=pd.read_csv(RES/'hub_map.csv')
 t['rid']=t.area.map(settings.codes()[1])
 assert t.rid.notna().all()
 return t
def hubkey(t,end):
 f=hubs()
 index=pd.MultiIndex.from_arrays([t.orig,t.period,t[end]])
 return f.set_index(['orig','period','rid']).hub.reindex(index).to_numpy()
def pairprob(key,w=None):
 if w is None:w=np.ones(len(key))
 w=np.asarray(w,dtype='float64')
 g=np.bincount(np.unique(key,return_inverse=True)[1],weights=w)
 return (g@g-w@w)/(w.sum()**2-w@w)
def pairframe(t,weight=None,minn=2):
 q=t.reset_index(drop=True).copy()
 q['wt26']=1. if weight is None else np.asarray(weight)
 rows=[]
 for (k,per),a in q.groupby(['orig','period'],sort=True):
  if len(a)<minn:continue
  w=a.wt26.to_numpy()
  before=pairprob(a.p0,w);after=pairprob(a.p1,w)
  rows.append(dict(orig=k,period=per,n=len(a),ws=w.sum(),pre=before,post=after,change=after-before))
 return pd.DataFrame(rows)
def paired(t,tag,weight=None,minn=2,equal=False):
 q=pairframe(t,weight,minn)
 w=q.ws/(q.groupby('orig').ws.transform('sum') if equal else 1.)
 r=dict(tag=tag,n=int(q.n.sum()),cells=len(q),C0=100*np.average(q.pre,weights=w),C1=100*np.average(q.post,weights=w),**avg(q.orig,q.change,w))
 return r
def flow26(t,tag):
 z=t.copy().reset_index(drop=True)
 z['b']=hubkey(z,'p0');z['e']=hubkey(z,'p1')
 bad=int(z.b.isna().sum()+z.e.isna().sum())
 z=z.dropna(subset=['b','e'])
 cross=z.p0!=z.p1; fromU=(z.b==0)&cross
 UH=(z.e==1)&fromU; HU=(z.b==1)&(z.e==0)
 return dict(tag=tag,n=len(z),n_bad_endpoints=bad,D=int(cross.sum()),D_U=int(fromU.sum()),UH=int(UH.sum()),HU=int(HU.sum()),g0=100*z.b.mean(),g1=100*z.e.mean(),UH_rate=100*UH.sum()/max(1,fromU.sum()),**avg(z.orig,z.e-z.b))
def refit_t(x,point):
 x=np.asarray(x,dtype=float);g=len(x)
 se=np.sqrt((g-1)/g*((x-x.mean())**2).sum())
 df=g-1; hw=student.ppf(.975,df)*se
 return dict(value=point,clusters=g,se=se,lo=point-hw,hi=point+hw,p=2*student.sf(abs(point/se),df) if se>0 else np.nan,low_del=x.min(),high_del=x.max())
