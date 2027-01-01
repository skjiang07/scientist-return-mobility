from exchange20 import *
def support(q,rule,keys=K0,alt=''):
 if alt=='nocontacts':q=q[~q.linked]
 q=q[~q[rule]].copy()
 rows=[]
 for j,(k,z) in enumerate(q.groupby(keys,observed=True)):
  n=len(z)
  if n<=1:continue
  s=np.equal.outer(z.p0.values,z.p1.values)
  allowed=~codeset(z,z,rule,alt)
  assert np.diag(allowed).all()
  part=connected_components(csr_matrix(allowed),connection='strong')[1]
  # an edge is feasible iff it can be completed to a permutation, hence on a directed cycle
  feas=allowed & (part[:,None]==part[None,:])
  chg=(feas&s).any(1)&(feas&~s).any(1)
  def target(t):
   cost=np.where(feas,t,2*n)
   ind=linear_sum_assignment(cost)
   assert np.all(feas[ind])
   return int(s[ind].sum())
  mn=target(s);mx=target(~s)
  rows.append([*k,n,mn,mx,int(np.trace(s)),int(chg.sum()),int((feas.sum(1)==1).sum()),int((feas&s).any(1).sum()),int((~(feas&~s).any(1)).sum())])
 out=pd.DataFrame(rows,columns=keys+['n','mn','mx','obs','any_flip','locked','possible','obligatory'])
 return out
if __name__=='__main__':
 q=frame();rows=[]
 for r in 'OGP':
  for alt in ['', 'nocontacts'] if r=='G'else ['']:
   x=support(q,r,alt=alt)
   if alt=='':y=rd('C1_'+r,R)
   else:y=cond(q,r,nmc=16000,alt=alt)
   assert (x.any_flip==y.varies).all() and (x.locked==y.self).all()
   sig=x.mx>x.mn
   xs=x[sig];ys=y[sig]
   rows.append(dict(rule=r,subsample=alt or 'primary',n=x.n.sum(),cells=len(x),variable_count_cells=int(sig.sum()),n_variable_cells=xs.n.sum(),n_can_flip=x.any_flip.sum(),n_can_flip_in_variable_cells=xs.any_flip.sum(),n_locked=x.locked.sum(),n_always_home=x.obligatory.sum(),n_never_home=(x.n-x.possible).sum(),N_min_sum=x.mn.sum(),N_max_sum=x.mx.sum(),sum_actual=x.obs.sum(),sum_ref=y.expect.sum(),gap_pp=100*(x.obs.sum()-y.expect.sum())/x.n.sum(),**{'vary_'+k:v for k,v in condstat(ys).items()}))
 z=pd.DataFrame(rows);table(z,'C1_assignment_support');print(z.T.to_string())
