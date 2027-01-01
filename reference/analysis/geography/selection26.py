"""Stage-specific selection checks using a common departure frame with known origin.
No counterfactual location is assigned to unconfirmed movers. Inverse probability
estimates standardize the observed endpoint comparison to measured baseline composition."""
from core26 import *
from models26 import *
from scipy.optimize import brentq
def features(t):
 y=pd.DataFrame(dict(year=t.B-2005,gap1=t.lastA-t.prevA,gap2=t.firstH-t.lastA,gap3=t.B-t.firstH,
  age=np.log1p(t.age.clip(upper=50)),active=t.active_years,ambig=t.ambiguous.gt(0),hub=t.h0))
 for c in ['base_n','origin_papers','abroad_papers','mean_team','old_groups','unclear','ambiguous_host','peers','alt_peers','other_peers','own_alt','own_other']:
  y[c]=np.log1p(t[c])
 for j in [2,3,4]:y[f'domain{j}']=t.dom==j
 for cc in ['US','GB','CN','DE','CA','CH','FR','AU','JP']:
  y['to_'+cc]=t.host==cc
 return y.astype(float)
def prob(t):
 # assign folds by a permutation independent of responses, fixed within country
 t=t.reset_index(drop=True)
 rng=np.random.default_rng(26111)
 t['fold']=0
 t['s1']=np.nan;t['s2']=np.nan
 X=features(t).to_numpy()
 for cc,n in t.groupby('orig',sort=True):
  pos=n.index.to_numpy();t.loc[pos,'fold']=rng.permutation(len(pos))%5
  fld=t.fold.to_numpy()
  for typ,ok,key in [('confirmed',np.ones(len(t),bool),'s1'),('resolved',t.confirmed.to_numpy(),'s2')]:
   j=pos[ok[pos]]
   for z in range(5):
    train=j[fld[j]!=z];test=j[fld[j]==z]
    if not len(test):continue
    yy=t[typ].values[train].astype(int)
    if len(np.unique(yy))==1:
     t.loc[test,key]=(yy.sum()+.5)/(len(yy)+1)
    else:
     b=train26(X[train],yy,penalty=5.)
     t.loc[test,key]=score(X[test],b)
 assert t.s1.min()>0 and t.s1.notna().all()and t[t.confirmed].s2.notna().all()
 return t
def strata_metrics(t):
 rows=[]
 for (cc,per),v in t.groupby(CP):
  r=v[v.confirmed]
  u=v[v.resolved]
  assert len(u)>1 and len(v)>=len(r)>=len(u)
  rows.append(dict(orig=cc,period=per,depart=len(v),confirm=len(r),located=len(u),departure=pairprob(v.p0),known_return=pairprob(r.p0),matched_origin=pairprob(u.p0),matched_destination=pairprob(u.p1)))
 return pd.DataFrame(rows)
def tipping(t):
 # Unresolved return destinations given known starting region. Every case stays in-country.
 # Hypothetical distribution for each unobserved endpoint is (1-lambda) observed return share +
 # lambda mass on the region with the highest prior activity, within country-period.
 cells=[]
 h=hubs()
 for (cc,j),b in t[t.confirmed].groupby(CP):
  k=h[(h.orig==cc)&(h.period==j)]
  v=k[k.ord==1].rid.iloc[0]
  u=b[b.resolved]
  n=len(b);m=n-len(u)
  mid=np.unique(np.r_[k.rid.to_numpy(),b.p0,u.p1]);ix=mid==v
  y=np.bincount(np.searchsorted(mid,u.p1),minlength=len(mid))
  z=np.bincount(np.searchsorted(mid,b.loc[~b.resolved,'p0']),minlength=len(mid))
  def pr(q):return ((q*q).sum()-n)/(n*(n-1))
  q=y/y.sum()
  def coll(jj):
   pi=jj*ix+(1.-jj)*q
   return ((y*(y-1)).sum()+2*m*(pi@y)+m*(m-1)*(pi@pi))/(n*(n-1))
  base=pairprob(b.p0)
  low=y.copy()
  for num in range(m):low[np.argmin(low)]+=1
  high=y.copy();high[np.argmax(high)]+=m
  orig=pr(y+z)
  cells.append(dict(orig=cc,period=j,n=n,missing=m,pre=base,same=orig,low=pr(low),high=pr(high),mean0=coll(0.),mean50=coll(.5),mean100=coll(1.)))
 q=pd.DataFrame(cells)
 f=lambda a:float(100*np.average(q.mean0+(4*q.mean50-3*q.mean0-q.mean100)*a+(2*q.mean0-4*q.mean50+2*q.mean100)*a*a-q.pre,weights=q.n))
 return dict(n=int(q.n.sum()),missing=int(q.missing.sum()),point_if_same=100*np.average(q.same-q.pre,weights=q.n),minimum=100*np.average(q.low-q.pre,weights=q.n),maximum=100*np.average(q.high-q.pre,weights=q.n),**{'share'+str(k):f(k/100)for k in range(0,101,10)},tipping=brentq(f,0,1)if f(0)*f(1)<=0 else np.nan)
def standard(t,pool):
 rows=[];diag=[]
 u=t[t.resolved].reset_index(drop=True)
 g1=u.h0.astype(float).to_numpy();g2=hubkey(u,'p1')
 assert np.isfinite(g2).all()
 for label,v,p,limit in [('resolved',u,np.ones(len(u)),1),('among_confirmed',t[t.confirmed],u.s2,5.),('departure_standardized',t,u.s1*u.s2,20.)]:
  masses=v.groupby(CP).size()
  x1=features(v).to_numpy();x2=features(u).to_numpy()
  for cap in [None,limit] if limit!=1 else [None]:
   w=1./np.asarray(p)
   if cap:w=np.minimum(w,cap)
   q=u.assign(w=w)
   full=masses.reindex(pd.MultiIndex.from_frame(q[CP])).to_numpy()
   assert full.min()>0
   wt=q.w.to_numpy()*full/q.groupby(CP).w.transform('sum').to_numpy()
   assert abs(wt.sum()-len(v))<1.e-7
   a=paired(q,label,wt)
   sig=np.std(x1,axis=0)
   def dist(wt):
    return abs(np.average(x2,axis=0,weights=wt)-x1.mean(0))/np.maximum(sig,1.e-9)
   val0=dist(np.ones(len(q)))
   val=dist(wt)
   info=dict(pool=pool,target=label,cap=0. if cap is None else cap,selected=len(u),target_n=len(v),ess=wt.sum()**2/(wt@wt),min_p=np.min(p),q05=np.quantile(p,.05),median_p=np.median(p),max_w=wt.max(),n_capped=0 if cap is None else int((1./np.asarray(p)>cap).sum()),max_smd0=val0.max(),max_smd=val.max(),mean_smd0=val0.mean(),mean_smd=val.mean())
   diag.append(info)
   rows.append(dict(pool=pool,cap=info['cap'],metric='concentration',**a))
   rows.append(dict(pool=pool,cap=info['cap'],metric='hub',tag=label,n=len(u),C0=100*np.average(g1,weights=wt),C1=100*np.average(g2,weights=wt),**avg(u.orig,g2-g1,wt)))
   rows.append(dict(pool=pool,cap=info['cap'],metric='D',tag=label,n=len(u),**avg(u.orig,u.p0.ne(u.p1),wt)))
 return rows,diag
def run():
 b=pd.read_parquet(R/'private/predictors.pq')
 ss=[];meas=[];diagnostics=[];tip=[];qq=[]
 for pool,where in [('main',b.B<=2014),('second',b.B>2014)]:
  t=prob(b[where&b.p0.gt(0)].copy())
  t[['a','s1','s2']].to_parquet(R/('private/pr_'+pool+'.pq'),index=False)
  a=strata_metrics(t);qq.append(a.assign(pool=pool))
  for i,j in [('departure','known_return'),('known_return','matched_origin'),('matched_origin','matched_destination'),('departure','matched_destination')]:
   ss.append(dict(pool=pool,source=i,target=j,n=int(a.located.sum()),before=100*np.average(a[i],weights=a.located),after=100*np.average(a[j],weights=a.located),**avg(a.orig,a[j]-a[i],a.located)))
  r,d=standard(t,pool)
  meas.extend(r);diagnostics.extend(d)
  tip.append(dict(pool=pool,**tipping(t)))
 print(save26(ss,'selection_stages')[['pool','source','target','before','after','value','lo','hi']].round(3).to_string(index=False))
 print(save26(meas,'standardized')[lambda u:u.metric.eq('concentration')][['pool','cap','tag','value','lo','hi','p']].round(5).to_string(index=False))
 save26(diagnostics,'selection_diagnostics')
 print(save26(tip,'selection_unknown').round(3).to_string(index=False))
 save26(pd.concat(qq),'selection_cells')
if __name__=='__main__':run()
