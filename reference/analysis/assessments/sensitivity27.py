"""Robustness to fractional votes, empty cells and the choice of calibrator."""
from review27 import *
def ci(x):
 v=np.quantile(x,[.025,.975])
 return dict(lo=v[0],hi=v[1])
def run():
 d,st=original()
 z=d.loc[d.route=='A'].copy()
 run=[]
 reps=100000;seed=27260
 rng=np.random.default_rng(seed)
 gg=st.loc[readers[0]].index
 assert st.loc[readers[1]].index.equals(gg)
 rsel=rng.multinomial(len(gg),np.ones(len(gg))/len(gg),size=reps)
 sam={}
 for rd in readers:
  sub=st.loc[rd]
  frac=rsel@sub[cols].to_numpy()*100/(rsel@sub.mass.to_numpy())[:,None]
  w=sub[cols].sum().to_numpy()*100/sub.mass.sum()
  n,y=params(d,rd)
  for scen,ds,value in [('repeat',d,'split'),('first_person',d,'one'),('second_person',d,'two'),('unanimous',d,'both'),('at_least_one',d,'either'),('short70',d.loc[d.short],'split'),('other70',d.loc[~d.short],'split')]:
   N,S=params(ds,rd,value)
   p=S/np.maximum(N,1)
   beta=rng.beta(.5+S,.5+N-S,size=(reps,6))
   assert ((N==0)==(n==0)).all()
   result=np.sum(frac[:,:3]*beta[:,:3],1)-np.sum(frac[:,3:]*beta[:,3:],1)
   point=w[:3]@p[:3]-w[3:]@p[3:]
   run.append(dict(procedure=rd,scenario=scen,estimate=point,**ci(result),n=N.sum(),empty_bound=w[N==0].sum(),draws=reps))
  # Contrast of the two calibration estimates on exactly the same ratings and country draws.
  # Use within-origin paired exponential weights so that no observed classification cell disappears.
  sam[rd]=dict(w=w,frac=frac)
 rng=np.random.default_rng(27426)
 dist=[]
 for k in range(0,reps,5000):
  q=rng.exponential(size=(5000,len(z)))
  u=[]
  for rd in readers:
   slots=np.array([cats.index((g,t)) for g,t in zip(z.old_region,z[rd])])
   b=np.eye(6)[slots]
   v=(q*z.split.values)@b
   wr=q@b
   alpha=np.divide(v,wr,out=np.zeros_like(v),where=wr>0)
   ll=(alpha*sam[rd]['frac'][k:k+len(q)])@np.array([1,1,1,-1,-1,-1])
   u.append(ll)
  dist.append(np.column_stack(u))
 tab=write(pd.DataFrame(run),'rater_sensitivity')
 vals=tab.loc[tab.scenario=='repeat','estimate'].to_numpy()
 arr=np.vstack(dist);dc=arr[:,1]-arr[:,0]
 bb=write(pd.DataFrame([dict(procedure=k,estimate=p,**ci(a),draws=reps)for k,p,a in zip([*readers,'model_minus_program'],[*vals,vals[1]-vals[0]],[arr[:,0],arr[:,1],dc])]),'paired_methods')
 print(tab.round(4).to_string(index=False))
 print(bb.round(4).to_string(index=False))
 out=d[d.route=='O'].copy()
 print('O votes by arm')
 print(out.groupby('old_region')[['both','either','split']].agg(['size','sum']))
if __name__=='__main__':run()
