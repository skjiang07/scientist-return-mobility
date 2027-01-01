"""Internal validation before fixing which of the already returned, located people enter D.
Does not model whether the focal author returned to the country or was locatable.
"""
from base25 import *
from forecast25 import options
from scipy.optimize import minimize
from scipy.special import expit
from itertools import combinations
def go():
 a=pd.read_parquet(private('joint_locations'))
 d=pd.concat([load(p).assign(cohort=p)for p in ('main','second')],ignore_index=True)
 assert d.a.is_unique
 n=len(d);idx=a.person.to_numpy()
 assert np.array_equal(d.a.values[idx],a.a) and (a.chosen.sum()==n)
 assert int((a.r==a.p0).sum())==n
 same=a.r.eq(a.p0).to_numpy()
 cols=['mass','n','numinst','topic_groups','topic_intensity','distance','colleague','own']
 # Only regional activity, distances and pre-departure histories. The test person's outcome and hub label
 # enter the evaluation, never either feature vector.
 x0=np.log1p(a[cols].to_numpy(float))
 home=a[same].set_index('person').sort_index()
 alt=a[~same].groupby('person').agg({k:'sum'for k in cols})
 assert len(home)==len(alt)==len(d)
 feat=pd.DataFrame(dict(age=np.log1p(d.age),period=(d.B-2005)/10.,prior_gap=d.lastA-d.prevA,host_delay=d.firstH-d.lastA,num_regions=np.log(a.groupby('person').size())))
 for j in range(2,5):feat['domain'+str(j)]=d.dom.eq(j)*1.
 for name in ['mass','n','numinst','topic_groups','topic_intensity','own','colleague']:
  feat['origin_'+name]=np.log1p(home[name])
  feat['else_'+name]=np.log1p(alt[name])
 feat['near_distance']=np.log1p(a[~same].groupby('person').distance.min())
 assert feat.notna().all().all()
 X=feat.to_numpy(float)
 Y=d.D.to_numpy(float)
 geos=sorted(d.orig.unique());nc=len(geos)
 main=d.cohort.eq('main').to_numpy();early=(d.L.le(2014)&d.k.le(5)).to_numpy()
 country=pd.Categorical(d.orig,categories=geos).codes
 fold=np.where(main,country,nc)
 def fit(tr):
  x=X[tr];y=Y[tr]
  mean=x.mean(0);sd=x.std(0);sd[sd<1.e-12]=1.
  z=(x-mean)/sd
  # L2 penalty on standardised non-intercept parameters. One half the squared norm.
  def obj(b):
   val=z@b[1:]+b[0];er=expit(val)-y
   return np.logaddexp(0.,val).sum()-y@val+.5*b[1:]@b[1:],np.r_[er.sum(),er@z+b[1:]]
  result=minimize(obj,np.zeros(z.shape[1]+1),jac=True,method='L-BFGS-B',options={'ftol':1.e-13,'gtol':1.e-7,'maxiter':150})
  assert result.success and np.max(abs(result.jac))/tr.sum()<1.e-5
  b=result.x;v=b[1:]/sd
  return np.r_[b[0]-v@mean,v]
 fitted=np.zeros((nc+1,n))
 def fill(s,t,b):
  sel=fold==t
  if s<nc:sel&=country!=s
  fitted[s,sel]=expit(b[0]+X[sel]@b[1:])
 params=[]
 for s in range(nc):
  b=fit(main&(country!=s));fill(nc,s,b)
  params.append(dict(held_out=geos[s],**dict(zip(['intercept']+list(feat),b))))
 b=fit(early);fill(nc,nc,b);params.append(dict(held_out='future',**dict(zip(['intercept']+list(feat),b))))
 csvout(params,'route_model')
 for i,j in combinations(range(nc),2):
  b=fit(main&(country!=i)&(country!=j));fill(i,j,b);fill(j,i,b)
 for i in range(nc):fill(i,nc,fit(early&(country!=i)))
 assert np.array_equal(fitted>0,np.arange(nc+1)[:,None]!=country[None,:])
 printlog('joint S/D fits completed')
 coef=np.load(NEW/'slopes_full.npy')
 code_key=['cohort','orig','period']
 # id per candidate-region cell and group memberships
 blk,levels=pd.factorize(pd.MultiIndex.from_frame(d[code_key]),sort=True)
 vid,vkeys=pd.factorize(pd.MultiIndex.from_arrays([blk[idx],a.r]),sort=True)
 bb=np.array([k[0]for k in vkeys])
 nb=len(levels)
 d0=np.bincount(blk)
 assert (d0>1).all()
 def dot(p):return np.bincount(blk,p,minlength=nb)
 def coll(prob):
  return (np.bincount(bb,np.bincount(vid,prob)**2,minlength=nb)-np.bincount(blk[idx],prob**2,minlength=nb))/(d0-1)
 before=coll(same.astype(float));after=coll(a.chosen.to_numpy(float))
 sub=a.loc[~same&d.D.to_numpy()[idx]]
 original=pd.read_parquet(private('alternatives'))
 assert np.array_equal(sub.a,original.a) and np.array_equal(sub.r,original.r) and np.allclose(sub[cols],original[cols])
 old_prob=np.load(NEW/'probabilities_full.npy')
 hub=a.hub.to_numpy();front=d.h0.to_numpy();back=d.h1.to_numpy()
 oldrows=~same&d.D.to_numpy()[idx]
 first=np.r_[0,np.flatnonzero(np.diff(idx))+1]
 base=pd.DataFrame(list(levels),columns=code_key).assign(n=d0,old=before,after=after)
 zD=d.D.to_numpy();U=1.-front;H=front*1.
 totals=[];cms=[];xx=[]
 for nm in range(nc+1):
  omitted=geos[nm] if nm<nc else 'none'
  move=fitted[nm];enrolled=country!=nm
  # move destination among alternatives, home kept apart from the softmax
  u=(x0*coef[nm,fold[idx]]).sum(axis=1)
  u[same]=-np.inf
  p=np.exp(u-np.maximum.reduceat(u,first)[idx])
  p=p/np.add.reduceat(p,first)[idx]
  keep_orig=oldrows&enrolled[idx]
  assert np.allclose(p[keep_orig],old_prob[nm][old_prob[nm]>0],rtol=2.e-6,atol=1.e-9)
  p=p*move[idx];p[same]=np.where(enrolled,1.-move,0.)
  assert np.allclose(np.add.reduceat(p,first),enrolled.astype(float))
  hitby=np.bincount(idx,p*hub,minlength=n)
  C=coll(p)
  for cohort,g in [('main',main),('second',~main)]:
   ok=enrolled&g
   select=(base.cohort.eq(cohort)&base.orig.ne(omitted)).values
   assert d0[select].sum()==ok.sum()
   def add(key,pre,actual,est,unit='pp'):
    totals.append(dict(cohort=cohort,omitted=omitted,metric=key,unit=unit,n=ok.sum(),before=pre,observed=actual,predicted=est,error=actual-est))
   add('C',100*before[select].sum()/ok.sum(),100*after[select].sum()/ok.sum(),100*C[select].sum()/ok.sum())
   add('Hub',100*H[ok].mean(),100*back[ok].mean(),100*hitby[ok].mean())
   uh0=U*back;uh1=U*hitby;hu0=H*(1.-back);hu1=H*(1.-hitby)
   add('D',np.nan,100*zD[ok].mean(),100*move[ok].mean())
   for lab,group in [('U',U),('H',H)]:
    sl=ok&(group>0)
    add(lab+'_D',np.nan,100*zD[sl].mean(),100*move[sl].mean())
   for lab,real,expct in [('UH',uh0,uh1),('HU',hu0,hu1)]:
    add(lab,np.nan,100*real[ok].mean(),100*expct[ok].mean())
   add('U_to_H_cond_D',np.nan,100*uh0[ok].sum()/(U[ok]*zD[ok]).sum(),100*uh1[ok].sum()/(U[ok]*move[ok]).sum())
   if nm==nc:
    micros=base[select].assign(pred=C[select])
    for j,x in micros.groupby('orig'):
     ss=ok&(d.orig.to_numpy()==j)
     stats=dict(cohort=cohort,orig=j,n=ss.sum(),observed_change=100*(x.after-x.old).sum()/x.n.sum(),forecast_change=100*(x.pred-x.old).sum()/x.n.sum(),UH=uh0[ss].sum(),HU=hu0[ss].sum(),predicted_UH=uh1[ss].sum(),predicted_HU=hu1[ss].sum(),real_D=zD[ss].sum(),predicted_D=move[ss].sum(),D_brier=((zD[ss]-move[ss])**2).mean(),predicted_net=uh1[ss].sum()-hu1[ss].sum(),real_net=uh0[ss].sum()-hu0[ss].sum())
     cms.append(stats)
 s=csvout(totals,'joint_deletions')
 cc=csvout(cms,'joint_country')
 for (tag,metric),x in s.groupby(['cohort','metric']):
  o=x[x.omitted=='none'].iloc[0]
  v=x[x.omitted!='none'].error.to_numpy()
  se=((nc-1)/nc*np.sum((v-v.mean())**2))**.5
  z=student.ppf(.975,nc-1)
  rr=cc[cc.cohort==tag]
  q=dict(cohort=tag,metric=metric,n=o.n,clusters=nc,before=o.before,observed=o.observed,predicted=o.predicted,value=o.error,lo=o.error-z*se,hi=o.error+z*se,p=2*student.sf(abs(o.error/se),nc-1))
  if metric=='C':
   q['mae']=np.average(abs(rr.observed_change-rr.forecast_change),weights=rr.n)
   q['same_decline_status']=((rr.observed_change<-1.e-9)==(rr.forecast_change<-1.e-9)).sum()
  xx.append(q)
 fs=csvout(xx,'joint_tests')
 print(fs[['cohort','metric','before','observed','predicted','value','lo','hi','p','mae','same_decline_status']].round(3).to_string(index=False))
 print(cc.groupby('cohort')[['UH','HU','predicted_UH','predicted_HU']].sum())
if __name__=='__main__':
 options(True);go()
