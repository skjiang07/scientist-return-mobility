"""Weighted within-stratum comparisons of the binary A outcome and of its
observed minus benchmark residual. Linear controls extrapolate, always report overlap.
For the supply counts all local groups are evaluated independently of the realised destination.
"""
from stats24 import *
from number_of_institutions import Regression
from functools import cached_property
class RegressionFast(Regression):
 # Same null-imposed Rademacher algorithm as the original. Precompute linear score pieces.
 @cached_property
 def terms(self):
  w=pub.weights(self.G).astype('float64')
  out=[]
  for r in [self.y-self.theta*self.x,self.x]:
   score=np.bincount(self.g,self.w*self.x*r,self.G)
   zr=np.zeros((self.G,self.Z.shape[1]))
   np.add.at(zr,self.g,(self.w*r)[:,None]*self.Z)
   b=w@score
   q=w*score[None,:]-(b/self.Sxx)[:,None]*self.sxx[None,:]
   if self.Z.shape[1]:q-=(w@zr@self.ZZ)@self.xZ.T
   out.append((b,q))
  (b,q),(v,u)=out
  return b,v,np.sum(q*q,1),2*np.sum(q*u,1),np.sum(u*u,1)
 def drawn(self,null,kind):
  if kind!='rademacher':return super().drawn(null,kind)
  d=self.theta-null
  b,v,p,r,f=self.terms
  return (b+d*v)/np.sqrt(np.maximum(p+d*(r+d*f),1e-30))
def ranges(d,names,keys=KD):
 t=pd.Series(True,index=d.index)
 x=d.groupby(keys+['h0'])
 for f in names:
  e=x[f].agg(['min','max']).unstack().dropna()
  m=pd.DataFrame(dict(left=e['min'].max(axis=1),right=e['max'].min(axis=1)))
  t&=d[f].between(*[m[c].reindex(pd.MultiIndex.from_frame(d[keys])).to_numpy()for c in ['left','right']])
 return t
def model(b,y,cols,verify=False):
 w=b.weight;g=b.orig
 x=[b[k] for k in cols]
 r=RegressionFast(100*y.loc[b.index],b.h0,x,w,b.stratum,g)
 assert r.Sxx>0
 # fit again after dropping each origin system, identical observation weights (nested FE)
 ng,gn=pd.factorize(g,sort=True)
 t=b[['h0']+cols].copy().astype(float)
 t.insert(0,'Y',(100*y.loc[b.index]).to_numpy())
 t=(t-(t.mul(w,axis=0)).groupby(b.stratum).transform('sum').div(w.groupby(b.stratum).transform('sum'),axis=0)).values*np.sqrt(w.values[:,None])
 gram=np.array([t[ng==i].T@t[ng==i]for i in range(len(gn))])
 t=gram.sum(0)
 def coef(mat):
  return (np.linalg.pinv(mat[1:,1:])@mat[1:,0])[0]
 est=coef(t);assert abs(est-r.theta)<1e-6
 z=np.array([coef(t-q)for q in gram])
 se=np.sqrt(len(z)-1)*z.std()
 half=stats.t.ppf(.975,len(z)-1)*se
 if verify:
  original=Regression(100*y.loc[b.index],b.h0,x,w,b.stratum,g)
  for null in [0,r.theta,r.theta+1]:
   assert abs(original.p(null)-r.p(null))<.000011
 lo,hi=r.ci()
 return dict(n=len(b),nh=int(b.h0.sum()),G=r.G,cells=b.stratum.nunique(),mass=w.sum()/2,Neff=1/np.sum((w.groupby(g).sum()/w.sum())**2),value=r.theta,lo=lo,hi=hi,p=r.p(),loo_min=z.min(),loo_max=z.max(),jlo=est-half,jhi=est+half,rel_sxx=r.Sxx/t[1,1])
def run(pool):
 a=Study(pool);d=a.d
 k=pd.read_parquet(private('known'))
 d['prevco']=d.a.map(k[~k.own].groupby('a').family.nunique()).fillna(0)
 d['prevown']=d.a.map(k[k.own].groupby('a').family.nunique()).fillna(0)
 d['career']=np.clip(d.age,0,40)
 for v in ['number','size','n_local','n_unlinked','papers','ntop','career','prevco','prevown']:
  d['l'+v]=np.log1p(d[v])
 z=optget('hub_joint',pool)
 z0=optget('hub_initial',pool)
 assert np.all(z.obs==z0.obs)
 rr=[];ss=[]
 profile=['lpapers','lntop','lcareer','lprevco','lprevown']
 controls={'none':[],'count':['lnumber'],'supply':['lnumber','lsize'],'fit_count':['ln_local'],'supply_fit':['lnumber','lsize','ln_local','w_local'],
           'supply_profile':['lnumber','lsize','ln_local','w_local']+profile,
           'unlinked_profile':['lnumber','lsize','ln_unlinked','w_unlinked']+profile}
 for typ,bkeys,msk in [('all',KD,None),('range_n',KD,ranges(d,['number'])),('range_supply',KD,ranges(d,['number','size'])),('bands_n',KD+['number_band'],None),('bands_both',KD+['number_band','size_band'],None),('field',K,None)]:
  b=balance(d,bkeys,msk)
  if pool=='main' and typ=='range_n':assert len(b)==1311
  printlog(pool,typ,len(b))
  if b.orig.nunique()<6 or len(b)<60:continue
  if typ in ['all','range_n']:
   for meas in ['number','size','n_local','n_unlinked','w_local','w_unlinked','papers','prevco']:
    v=b[meas]
    for lab,r in [('mean',v),('has',100*(v>0).astype(float))]:
     h=b.h0==1;w=b.weight
     acc=stat(b.orig,2*w*r*(2*h.astype(float)-1),w)
     ss.append(dict(pool=pool,design=typ,item=meas,statistic=lab,H=np.average(r[h],weights=w[h]),U=np.average(r[~h],weights=w[~h]),**acc))
  for key,y in [('A',z.obs),('X',z['diff']),('X0',z0['diff'])]:
   for ctrl,cols in controls.items():
    if (typ!='all' and ctrl not in ['none','supply','supply_profile'])or (key=='X0'and (ctrl not in ['none','supply','supply_profile']or typ!='all')):continue
    ans=model(b,y,cols,verify=pool=='main' and typ=='all' and ctrl in ['none','supply','supply_profile']and key=='A')
    rr.append(dict(pool=pool,design=typ,target=key,adjustment=ctrl,terms=' '.join(cols),**ans))
  csvout(rr,pool+'_supply');csvout(ss,pool+'_opportunity')
 if pool=='main':
  assert np.allclose([u['value']for u in rr[:3]],[12.2230544,4.222215,3.985926],atol=1e-5)
if __name__=='__main__':
 for pool in ['main','second']:run(pool)
