"""Sensitivity of A contrasts to O cases judged separate. No rater observation is overwritten.
Resample countries for both parts of a given draw. Scenarios fix rates, counts and size covariates.
"""
from pathways28 import cohort,save,c,PRIOR,R
from number_of_institutions import Regression
from scipy.optimize import brentq
import numpy as np,pandas as pd
def read(t):return pd.read_csv(PRIOR/'table'/(t+'.csv'),float_precision='round_trip')
def init():
 d,x,review=cohort()
 b,sgn,den=c.hub_cells(d,d.route.eq('A'))
 b['cell']=b.groupby(['orig','period','dom']).ngroup()
 assert b.cell.nunique()==215 and len(b)==10258 and abs(b.wt.sum()-5400)<1e-8
 b['O']=b.route.eq('O');b['H']=b.arm.eq('hub')
 assert ((b.O&b.H).sum(),(b.O&~b.H).sum())==(2835,1041)
 return b,d
def flags(b):
 n=b.O&~b.H;h=b.O&b.H;y=b['shape'].eq('two-one');m=~b['shape'].eq('one-one')
 ab=n&b.vote.eq(1);assert sum(ab)==2 and (y&ab).sum()==2
 sel={'nonhub_O':n,'hub_O':h,'two_cases':ab,'nonhub_two_one':n&y,'both_two_one':b.O&y,'nonhub_all_multi':n&m,'nonhub_one_one':n&~m,'nonhub_missing_name':n&~b.printed}
 return pd.DataFrame(sel).astype(float)
def run():
 b,d=init(); wt=b.wt.values; f=flags(b);types=f.columns.tolist();F=f.values;K=len(types)
 raw=read('planned').set_index('procedure'); tab=read('country_weights');mapr=read('mapping')
 sup=read('supply').query("uncertainty=='country_plus_review'").set_index(['procedure','controls'])
 cases=read('crossproducts')
 # Compare signal across both calibration schemes, which share the same raters.
 scenario={'baseline':{},'two_cases':{'two_cases':1.},'nonhub_two_one':{'nonhub_two_one':1.},
 'both_two_one':{'both_two_one':1.},'nonhub_all_multi':{'nonhub_all_multi':1.},
 'nonhub_missing_name':{'nonhub_missing_name':1.},
 'only_nonhub_5pct':{'nonhub_O':.05},'only_nonhub_10pct':{'nonhub_O':.10},
 'only_nonhub_20pct':{'nonhub_O':.2},'equal_10pct':{'nonhub_O':.10,'hub_O':.10},
 'equal_20pct':{'nonhub_O':.2,'hub_O':.2},
 'pilot_fractional_naive':{'nonhub_O':.5,'hub_O':1/12},
 'pilot_unanimous_naive':{'nonhub_O':.5},'nonhub_excess_5pct':{'nonhub_O':.10,'hub_O':.05},
 'nonhub_excess_10pct':{'nonhub_O':.15,'hub_O':.05}}
 rr=[];tr=[];coefs=[]
 def record(rd,ctl,base,yd,coef,draw):
  def prior_est():
   if ctl=='none':return raw.loc[rd,['estimate','lo','hi']].astype(float)
   return sup.loc[(rd,ctl),['calibrated','lo','hi']].astype(float)
  np.testing.assert_allclose(np.r_[base,np.quantile(yd,[.025,.975])],prior_est(),rtol=0,atol=1e-7)
  for j,n in enumerate(types):
   coefs.append(dict(procedure=rd,controls=ctl,subset=n,persons=int(F[:,j].sum()),effective_mass=wt@F[:,j],effect_pp=coef[j]))
  for n,q in scenario.items():
   v=np.array([q.get(a,0) for a in types])
   dd=yd+draw@v;val=base+coef@v;lo,hi=np.quantile(dd,[.025,.975])
   rr.append(dict(procedure=rd,controls=ctl,scenario=n,value=val,lo=lo,hi=hi,change=val-base,reps=len(dd)))
  for h in [0,.05,.10,.20]:
   def g(u):return float(np.quantile(yd+draw[:,0]*u+draw[:,1]*h,.025))
   assert np.mean(draw[:,0]<0)>.999
   pt=-(base+coef[1]*h)/coef[0];fixed=-(np.quantile(yd,.025)+coef[1]*h)/coef[0]
   edge=brentq(g,0,1) if g(0)>0 and g(1)<0 else 0. if g(0)<=0 else np.nan
   assert np.isfinite(edge) and (abs(g(edge))<1e-7 or (edge==0 and g(0)<=0))
   tr.append(dict(procedure=rd,controls=ctl,hub_pct=h*100,zero_point_nonhub_pct=100*pt,zero_lower_nonhub_pct=100*edge,lower0=g(0),fixed_shift_pct=100*fixed,point_diff_pct=100*(pt-h),lower_diff_pct=100*(edge-h)))
 rng=np.random.default_rng(1);reg_rng=np.random.default_rng(938772)
 freq=reg_rng.multinomial(24,np.full(24,1/24),size=100000)
 sign=np.repeat([1.,-1.],3)
 for rd in ['reader1','reader2']:
  m=mapr.query('procedure==@rd');ct=tab.query('reader==@rd')
  sc=m.separate_weight.values;nf=m.n.values;p=m.rate.fillna(0).values
  codes=np.column_stack([(b.arm.eq(z.origin)&b[rd].eq(z.label)).to_numpy(float)for z in m.itertuples()])
  assert np.array_equal(codes.sum(1),b.route.eq('A'))
  rr0=np.asarray(pd.Categorical(b.orig,categories=ct.orig).codes,int)
  xx=(2*b.h0-1).values*wt
  cont=np.zeros((24,K));np.add.at(cont,rr0,xx[:,None]*F)
  den=ct.mass.to_numpy();cells=ct.iloc[:,3:].to_numpy(float)*sign
  coef=cont.sum(0)*100/den.sum()
  np.testing.assert_allclose(coef[[0,1,3,5]],[-36.8327357705627,36.0136465413688,-3.15581828794597,-11.1295602529423],atol=1.e-9)
  base=100*cells.sum(0)@p/den.sum();yd=[];draw=[]
  for k in range(20000):
   pr=rng.beta(sc+.5,nf-sc+.5);ix=rng.integers(0,24,size=24)
   mult=100/den[ix].sum()
   yd.append(mult*cells[ix].sum(0)@pr);draw.append(mult*cont[ix].sum(0))
  record(rd,'none',base,np.array(yd),coef,np.stack(draw))
  rates=reg_rng.beta(.5+sc,.5+nf-sc,size=(100000,6))
  for j,ctl in enumerate(['none','ln','ln+ls']):
   X=b[['h0','ln','ls'][:j+1]].astype(float)
   wg=pd.Series(wt).groupby(b.cell).transform('sum')
   within=(X-X.mul(wt,axis='rows').groupby(b.cell).transform('sum').div(wg,axis='rows')).to_numpy()
   u=cases.query("controls==@ctl and procedure==@rd").sort_values('origin')
   assert list(u.origin)==sorted(b.orig.unique())
   width=1+j
   xx=u[[f'm{i}{k}'for i in range(width)for k in range(width)]].values
   xy=u[[f'y{i}{k}'for i in range(width)for k in range(6)]].values
   masks=[b.orig.eq(v).to_numpy() for v in u.origin]
   def matrix(A):
    return np.stack([within[g].T@(wt[g,None]*A[g]) for g in masks]).reshape(24,-1)
   np.testing.assert_allclose(matrix(within),xx,atol=1e-8)
   np.testing.assert_allclose(matrix(codes),xy,atol=1e-8)
   xf=matrix(F)
   params=np.linalg.solve(xx.sum(0).reshape(width,width),np.hstack((xy.sum(0).reshape(width,6),xf.sum(0).reshape(width,K))))[0]*100
   mod=Regression(100*codes@p,b.h0,[b[t]for t in ['ln','ls'][:j]],b.wt,b.cell,b.orig)
   np.testing.assert_allclose(params[:6]@p,mod.theta,atol=1e-8)
   np.testing.assert_allclose(params[6:],100*(wt*mod.x)@F/mod.Sxx,atol=1e-8)
   if j==0:
    np.testing.assert_allclose(params[6:],coef,atol=1e-8)
    continue
   qx=(freq@xx).reshape(-1,width,width)
   inv=np.linalg.inv(qx)[:,0,:]
   pred=np.einsum('ij,ijk->ik',inv,(freq@xy).reshape(-1,width,6))*100
   dy=np.einsum('ij,ijk->ik',inv,(freq@xf).reshape(-1,width,K))*100
   record(rd,ctl,mod.theta,(pred*rates).sum(1),params[6:],dy)
 save(coefs,'exposure')
 print(save(tr,'threshold').query('hub_pct==0').round(4).to_string(index=False))
 print(save(rr,'scenario').query("scenario in ['baseline','two_cases','nonhub_two_one']").round(4).to_string(index=False))
if __name__=='__main__':run()
