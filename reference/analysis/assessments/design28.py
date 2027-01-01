"""Sample sizes for a new stratified review. Does NOT draw any cases or generate any labels.
Anticipated design variance for the O correction with finite population sampling.
"""
from reverse28 import init,Regression,save
import pandas as pd,numpy as np
def alloc(n,nk,a):
 # Integer allocation to minimise sum a_h/n_h, require two in every non-census stratum.
 nk=np.asarray(nk);x=np.minimum(nk,2)
 assert n>=x.sum() and n<=nk.sum()
 while x.sum()<n:
  merit=np.where(x<nk,a/(x*(x+1)),-1)
  x[np.argmax(merit)]+=1
 return x
def run():
 b,d=init()
 # Use signed marginal influence in percentage points for a change to the outcome, X held fixed.
 for k,ex in [('unadjusted',[]),('supply',[b.ln,b.ls])]:
  m=Regression(100*b._y,b.h0,ex,b.wt,b.cell,b.orig)
  b[k]=100*b.wt*m.x/m.Sxx
 assert (np.abs(b.unadjusted-100*b.wt/2700*np.where(b.H,1,-1))<1e-10).all()
 O=b[b.O].copy()
 O['band']=pd.cut(O.wt,[0,.25,.5,.75,1.00001],labels=['low','middle_low','middle_high','high']).astype(str)
 O['used']=O.vote.notna()
 O['dispute']=O.vote.eq(1)
 assert O.used.sum()==10 and O.dispute.sum()==2
 f=[]
 for (arm,shape),v in O.groupby(['arm','shape']):
  f.append(dict(arm=arm,shape=shape,frame=len(v),prev=v.used.sum(),prev_both=v.dispute.sum(),prev_split=v.vote.eq(.5).sum(),fresh=(~v.used).sum(),O_wt=v.wt.sum(),pp=v.unadjusted.sum(),adjusted_pp=v.supply.sum(),effective=v.wt.sum()**2/np.sum(v.wt.values**2),full_frame=len(d[d.route.eq('O')&d.arm.eq(arm)&d['shape'].eq(shape)])))
 print(save(f,'O_design_frame').round(3).to_string(index=False))
 z=O[~O.used].copy()
 assert len(z)==3866
 strata=[]
 for (arm,shape,band),v in z.groupby(['arm','shape','band']):
  r=dict(arm=arm,shape=shape,band=band,N=len(v),wt=v.wt.sum())
  for k in ['unadjusted','supply']:
   r.update({k+'_sq':np.mean(v[k]**2),k+'_var':v[k].var(ddof=1) if len(v)>1 else 0.})
  strata.append(r)
 u=pd.DataFrame(strata);N=u.N.values
 # one-one, two-one, other-multiple, PER arm
 plans={60:(30,15,15),100:(52,23,25),120:(60,30,30),150:(80,35,35),180:(96,42,42),200:(110,40,50),240:(132,48,60),300:(165,60,75),400:(220,70,110),500:(280,80,140)}
 table=[]
 for per,m in plans.items():
  n=np.zeros(len(u),int)
  for (arm,shape),g in u.groupby(['arm','shape']):
   ix=g.index.to_numpy()
   nn=m[['one-one','two-one','other-multiple'].index(shape)]
   # Based on known design weights, not pilot response frequencies.
   a=N[ix]**2*u.unadjusted_sq.to_numpy()[ix]
   n[ix]=alloc(nn,N[ix],a)
  assert sum(n)==2*per
  if per in (120,150,200,240):u['n'+str(2*per)]=n
  for p in [.05,.10,.20,.50]:
   for control in ['unadjusted','supply']:
    # HT estimator of a linear total of fixed known coefficients times binary votes.
    # Expected finite-population variance for independent Bernoulli ratings (case level).
    anticipated=p*(1-p)*u[control+'_sq'].values+p**2*u[control+'_var'].values
    vs=(1-n/N)*N**2*anticipated/n
    row=dict(controls=control,budget=n.sum(),per_arm=per,single=m[0],two_one=m[1],other_multiple=m[2],discordance=p,additional_95_halfwidth_pp=1.95996398454*np.sqrt(vs.sum()))
    for arm in ['hub','other']:
     full=O[O.arm.eq(arm)].unadjusted.sum()
     row[arm+'_rate_hw_pct']=195.996398454*np.sqrt(vs[u.arm.eq(arm).values].sum())/abs(full) if control=='unadjusted' else np.nan
    table.append(row)
 print(save(table,'O_precision').query("controls=='unadjusted' and discordance==.1").round(3).to_string(index=False))
 save(u,'O_allocation')
if __name__=='__main__':run()
