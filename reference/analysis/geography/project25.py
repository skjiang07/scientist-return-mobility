"""Expected co-location, given observed same-region returns and the identities of region changers."""
from base25 import *
def projected(d,alt,prob,countries):
 # Count the expected distinct pairs by summing over regions:
 # sum_r (sum_i p_ir)^2 - sum_ir p_ir^2. Costs no simulated draws.
 records=[];profiles=[]
 for key,g in d.groupby(CP):
  n=len(g)
  if n<2:continue
  ix=alt.index[(alt.orig==key[0])&(alt.period==key[1])].to_numpy()
  s=g[g.S].p0;old=g.p0;now=g.p1
  dest=alt.loc[ix,'r'].to_numpy()
  loc=np.unique(np.r_[old,now,dest])
  base=np.bincount(np.searchsorted(loc,s),minlength=len(loc))
  b0=np.bincount(np.searchsorted(loc,old),minlength=len(loc))
  b1=np.bincount(np.searchsorted(loc,now),minlength=len(loc))
  both=n*(n-1)
  co0=b0@(b0-1)/both;co1=b1@(b1-1)/both
  outside0=countries.index(key[0])
  ref=[]
  for j in range(len(countries)+1):
   if j==outside0:ref.append(np.nan);continue
   y=prob[min(j,len(prob)-1),ix]
   tot=np.bincount(np.searchsorted(loc,dest),weights=y,minlength=len(loc))+base
   assert np.isclose(tot.sum(),n)
   ref.append((tot@tot-y@y-len(s))/both)
  profiles.append(ref)
  records.append(dict(orig=key[0],period=key[1],n=n,obs=co1,old=co0,expected=ref[-1]))
 m=pd.DataFrame(records)
 profile=np.array(profiles)
 corrected=profile-m.old.to_numpy()[:,None]
 residual=m.obs.to_numpy()[:,None]-profile
 rows=[]
 for title,z in [('projected_change',corrected),('observed_minus_projected',residual)]:
  w=m.n.to_numpy()[:,None]*np.isfinite(z)
  q=np.nansum(z*w,axis=0)/w.sum(0)*100
  n=len(countries);value=q[-1]
  se=np.sqrt((n-1)/n*np.sum((q[:-1]-q[:-1].mean())**2))
  t=student.ppf(.975,n-1)
  test=avg(m.orig,z[:,-1],m.n)
  assert abs(test['value']-value)<1.e-8
  rows.append(dict(metric=title,n=m.n.sum(),blocks=len(m),before=100*np.average(m.old,weights=m.n),after=100*np.average(m.obs,weights=m.n),expected=100*np.average(m.expected,weights=m.n),refit_lo=value-t*se,refit_hi=value+t*se,refit_p=2*student.sf(abs(value/se),n-1),refit_low=q[:-1].min(),refit_high=q[:-1].max(),**test))
 return rows,m
def run():
 a=pd.read_parquet(private('alternatives'))
 countries=sorted(a.orig.unique());rows=[];detail=[];summary=[]
 for model in ['field_raw','full','context']:
  if model=='field_raw':score=a.q_mass.values[None,:]
  else:score=np.load(NEW/('probabilities_'+model+'.npy'))
  for name in ['main','second']:
   d=load(name);sel=a[a.cohort==name]
   p,blocks=projected(d,sel,score,countries)
   sub=[]
   for cc,k in blocks.groupby('orig'):
    fields={z:100*np.average(k[z],weights=k.n) for z in ['old','obs','expected']}
    sub.append(dict(model=model,pool=name,orig=cc,n=k.n.sum(),**fields,change=fields['obs']-fields['old'],projected=fields['expected']-fields['old'],resid=fields['obs']-fields['expected']))
   detail.extend(sub)
   temp=pd.DataFrame(sub)
   for lim in [1,200]:
    q=temp[temp.n>=lim]
    mean=lambda x:np.average(x,weights=q.n)
    summary.append(dict(model=model,pool=name,min_n=lim,n=q.n.sum(),countries=len(q),declines=(q.change<0).sum(),predicted_declines=(q.projected<0).sum(),correct_sign=((q.change<0)==(q.projected<0)).sum(),mae=mean(q.resid.abs()),rmse=np.sqrt(mean(q.resid**2)),nochange_mae=mean(q.change.abs()),bias=mean(q.resid),minimum=q.resid.min(),maximum=q.resid.max()))
   if model=='field_raw':
    old=pd.read_csv(RES/'stages.csv').query("pool==@name and reference=='field' and metric=='concentration' and den=='S_fixed'").iloc[0]
    assert np.isclose(p[1]['value'],old.value)
   for r in p:rows.append(dict(model=model,pool=name,**r))
 csvout(summary,'projected_errors');csvout(detail,'projected_country');diag=csvout(rows,'projected_concentration')
 print(diag[['pool','model','metric','before','expected','after','value','lo','hi','refit_lo','refit_hi','refit_p']].round(3).to_string(index=False))
if __name__=='__main__':run()
