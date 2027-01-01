"""Does an additional prior contact indicator improve destination predictions?
Country held-out prediction with pairwise training exclusions for country jackknife."""
from core26 import *
from itertools import combinations
def run():
 a=pd.read_parquet(private('alternatives'))
 q=pd.read_parquet(R/'private/destination_links.pq')
 columns=['mass','n','numinst','topic_groups','topic_intensity','distance','own']
 a['indicator']=pd.MultiIndex.from_frame(a[['a','r']]).isin(pd.MultiIndex.from_frame(q[['a','r']]))
 cov=np.c_[np.log1p(a[columns].to_numpy(float)),a.indicator.astype(float)]
 persons,n=np.unique(a.person,return_counts=True)
 ii=np.r_[0,n.cumsum()[:-1]]
 chosen=a.chosen.to_numpy()
 assert np.array_equal(a.person[chosen],persons) and np.array_equal(persons,np.arange(len(persons)))
 g=a.iloc[ii].reset_index(drop=True)
 codes=sorted(g.orig.unique());M=len(codes)
 nation=pd.Categorical(g.orig,categories=codes).codes
 main=g.cohort.eq('main').to_numpy()
 known=main&(g.L<=2014).to_numpy()&(g.k<=5).to_numpy()
 anycontact=np.maximum.reduceat(a.indicator.to_numpy(),ii)
 anyown=np.maximum.reduceat(a.own.to_numpy()>0,ii)
 hub=a.hub.to_numpy(float)
 fits=[];results={}
 for label,dx in [('history',len(columns)),('with_contacts',len(columns)+1)]:
  x=np.ascontiguousarray(cov[:,:dx]);target=x[chosen]
  vals=np.full((M+1,len(g),4),np.nan)
  def fit(tr,b=None):
   z=x[np.repeat(tr,n)];c=n[tr];idx=np.r_[0,c.cumsum()[:-1]];y=target[tr].sum(axis=0)
   if b is None:b=np.zeros(dx)
   def calc(b):
    u=z@b
    mx=np.maximum.reduceat(u,idx)
    e=np.exp(u-np.repeat(mx,c))
    den=np.add.reduceat(e,idx)
    loss=(mx+np.log(den)).sum()-y@b
    prob=e/np.repeat(den,c)
    return loss,prob
   for it in range(50):
    loss,prob=calc(b)
    grad=prob@z-y
    if np.abs(grad).max()<len(c)*2.e-8:break
    mat=prob[:,None]*z
    pred=np.add.reduceat(mat,idx,axis=0)
    H=z.T@mat-pred.T@pred
    direction=np.linalg.solve(H,grad)
    step=1.
    while step>1.e-7 and calc(b-step*direction)[0]>loss-1.e-4*step*(direction@grad)+1.e-10:step*=.5
    b=b-step*direction
   assert np.abs(grad).max()<len(c)*1.e-6
   return b
  def record(test,b,delid=M):
   mask=np.repeat(test,n);c=n[test];beg=np.r_[0,c.cumsum()[:-1]]
   zz=x[mask]@b
   e=np.exp(zz-np.repeat(np.maximum.reduceat(zz,beg),c));p=e/np.repeat(np.add.reduceat(e,beg),c)
   assert np.allclose(np.add.reduceat(p,beg),1.)
   ok=chosen[mask]
   win=p==np.repeat(np.maximum.reduceat(p,beg),c)
   region=np.add.reduceat((p-ok.astype(float))**2,beg)
   logloss=-np.log(p[ok])
   score=(win/np.repeat(np.add.reduceat(win.astype(float),beg),c))[ok]
   hubscore=(np.add.reduceat(p*hub[mask],beg)-hub[mask][ok])**2
   vals[delid,test]=np.c_[region,logloss,score,hubscore]
  b=fit(main)
  warm=[]
  for i,cc in enumerate(codes):
   tr=main&(nation!=i);est=fit(tr,b);warm.append(est);record(main&(nation==i),est)
   fits.append(dict(model=label,sample=cc,ntrain=tr.sum(),ntest=(main&(nation==i)).sum(),**dict(zip(columns+['indicator'],est))))
  old=fit(known,b)
  record(~main,old)
  fits.append(dict(model=label,sample='future',ntrain=known.sum(),ntest=(~main).sum(),**dict(zip(columns+['indicator'],old))))
  for i in range(M):
   record((~main)&(nation!=i),fit(known&(nation!=i),old),i)
  for k,(i,j) in enumerate(combinations(range(M),2)):
   est=fit(main&(nation!=i)&(nation!=j),(warm[i]+warm[j])*.5)
   record(main&(nation==j),est,i)
   record(main&(nation==i),est,j)
   if k%100==99:printlog('refit pairs',label,k+1)
  results[label]=vals
 save26(fits,'contact_coefficients')
 rows=[];ccrows=[]
 for tag,mask in [('main',main),('second',~main)]:
  A=results['history']; B=results['with_contacts']
  for sp,ii2 in [('all',mask),('prior_contact',mask&anycontact),('no_other_own',mask&(~anyown))]:
   for j,metric in enumerate(['brier','logloss','hit','hub_brier']):
    deltas=[]
    for i in range(M+1):
     filt=ii2&(nation!=i)
     diff=(B[i,filt,j]-A[i,filt,j]).mean()
     deltas.append(diff)
     if i<M:
      sta=ii2&(nation==i)
      if sta.any():
       ccrows.append(dict(cohort=tag,subset=sp,measure=metric,orig=codes[i],n=sta.sum(),mean_delta=(B[-1,sta,j]-A[-1,sta,j]).mean(),deletion_delta=diff))
    rows.append(dict(cohort=tag,subset=sp,measure=metric,n=int(ii2.sum()),matches=int(a.indicator.to_numpy()[chosen][ii2].sum()),before=A[-1,ii2,j].mean(),after=B[-1,ii2,j].mean(),**refit_t(deltas[:-1],deltas[-1])))
 save26(ccrows,'contact_prediction_countries')
 t=save26(rows,'contact_prediction')
 print(t.query('measure=="brier"').round(6).to_string(index=False))
 ex=pd.read_csv(OUT26/'contact_exchange.csv')
 pv=np.array([ex[ex.tag=='main_field'].p.iloc[0],t.query('cohort=="main" and subset=="all" and measure=="brier"').p.iloc[0]])
 save26(dict(test=['within_cell','held_country'],p=pv,adjusted=holm(pv)),'contact_multiplicity')
if __name__=='__main__':run()
