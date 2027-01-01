from counts20 import *
def balance(q,keys=KD):
 b=q.groupby(keys+['h0'],observed=True).size().unstack().dropna()
 valid=b.min(axis=1).rename('weight')
 p=q.merge(valid.reset_index(),on=keys).copy().reset_index(drop=True)
 p['ix']=p.groupby(keys,observed=True).ngroup()
 p['w']=p.weight/p.groupby(['ix','h0']).a.transform('size')
 return p
def minmax(q,x,keys=KD):
 e=q.groupby(keys+['h0'])[x].agg(['min','max']).unstack().dropna()
 bounds=pd.DataFrame(dict(left=e['min'].max(axis=1),right=e['max'].min(axis=1)))
 v=q.merge(bounds.reset_index(),on=keys)
 return v[v[x].between(v.left,v.right)].copy()
def regression(q,ctrl,exhaustive=False):
 g,clusters=pd.factorize(q.orig,sort=True)
 ng=len(clusters);w=q.w.to_numpy()
 m=q[['A','h0']+ctrl].astype(float)
 den=q.groupby('ix').w.transform('sum')
 x=(m-(m.mul(w,axis=0)).groupby(q.ix).transform('sum').div(den,axis=0)).values * np.sqrt(w[:,None])
 G=np.stack([x[g==i].T@x[g==i] for i in range(ng)])
 T=G.sum(0)
 coef=np.linalg.lstsq(T[1:,1:],T[1:,0],rcond=1e-12)[0]
 loo=np.array([np.linalg.lstsq(B[1:,1:],B[1:,0],rcond=1e-12)[0][0]for B in T-G])
 se=np.sqrt((ng-1)*np.var(loo))
 half=se*stats.t.ppf(.975,ng-1)
 check=np.linalg.lstsq(x[:,1:],x[:,0],rcond=1e-12)[0][0]
 assert np.isclose(coef[0],check)
 gross=T[1,0]/T[1,1]
 out=dict(cells=q.ix.nunique(),N=len(q),h=int(q.h0.sum()),other=int((1-q.h0).sum()),W=round(q.w.sum()/2),systems=ng,eff=1/np.sum((np.bincount(g,w)/w.sum())**2),regions=q.p0.nunique(),controls='+'.join(ctrl) or 'none',raw=gross,adjusted=coef[0],low=coef[0]-half,high=coef[0]+half,loo_min=loo.min(),loo_max=loo.max(),rel_residual_variance=1-(T[1,2:]@np.linalg.pinv(T[2:,2:])@T[2:,1])/T[1,1])
 if exhaustive:
  z=x[:,2:]; xx=x[:,1]; y=x[:,0]
  from scipy.linalg import qr
  u=qr(z,mode="economic")[0]
  residual=xx-u@(u.T@xx)
  v=y-u@(u.T@y)
  scores=np.bincount(g,residual*v)
  den=residual@residual
  masses=np.bincount(g,residual*residual)/den
  left=np.stack([np.bincount(g,residual*a) for a in u.T],axis=1)
  right=np.stack([np.bincount(g,v*a) for a in u.T],axis=1)
  Q=np.diag(scores)-np.outer(masses,scores)-left@right.T
  assert np.isclose(coef[0],scores.sum()/den)
  threshold=abs(np.sum(scores))/np.linalg.norm(Q.sum(1))
  n=2**(ng-1)
  totals=np.zeros(2,dtype=int)
  for i in range(0,n,32768):
   signs=1.-2.*((np.arange(i,min(n,i+32768))[:,None]>>np.arange(ng))&1)
   test=np.abs(signs@scores)/np.linalg.norm(signs@Q.T,axis=1)
   totals+=np.array([np.sum(test>=threshold*eps)for eps in (1-1e-6,1-1e-11)])
  out.update(dict(unique_signs=n,t=threshold,bigger=totals[0],wild_enumerated=totals[0]/n,wild_tighter=totals[1]/n))
 return out
def inspect(q,r='O',cut=10,all_checks=True):
 e=q.copy()
 e['A']=100.*(e.S&~e[r]);e['n']=e['n'+r];e['s']=e['s'+r]
 e['ln']=np.log1p(e.n);e['ls']=np.log1p(e.s)
 e['nb']=np.floor(np.log2(1+e.n)).astype(int)
 e['sb']=np.floor(np.log2(1+e.s)).astype(int)
 e['nhalf']=np.floor(2*np.log2(1+e.n)).astype(int)
 e['ln2']=(e.ln-4)**2;e['ls2']=(e.ls-9)**2
 n=['ln'];both=['ln','ls'];quad=['ln','ln2'];allc=['ln','ls','ln2','ls2']
 out=[]
 for lab,t,keys,controls in [('all',e,KD,[[],n,both,quad,allc]),('within_range',minmax(e,'n'),KD,[[],n,both]),('2xN',e,KD+['nb'],[[],n,both]),('sqrt2xN',e,KD+['nhalf'],[[],n]),('2xN+2xS',e,KD+['nb','sb'],[[],both]),('field',e,K0,[[],n,both]),('field_2xN',e,K0+['nb'],[[],n,both])]:
  if not all_checks and lab not in ['all','2xN']: continue
  d=balance(t,keys)
  for ctrl in controls:
   a=regression(d,ctrl,exhaustive=(all_checks and r=='O' and lab=='all' and ctrl in [n,both]))
   out.append(dict(cut=cut,rule=r,subsample=lab,**a))
 return pd.DataFrame(out)
if __name__=='__main__':
 out=[]
 for cut in (10,5,20):
  q=pd.read_pickle(R/f'counts{cut}.pkl')
  for r in 'OGP':
   t=inspect(q,r,cut,cut==10)
   out.append(t);table(pd.concat(out),'C3_supply_overlap')
   print(cut,r,t.iloc[:5][['N','raw','adjusted','low','high']].round(3).to_numpy(),flush=True)
   if 'wild_enumerated' in t:print(t.wild_enumerated.dropna().tolist(),flush=True)
