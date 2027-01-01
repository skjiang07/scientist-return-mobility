from sample20 import *
from scipy.optimize import linear_sum_assignment
from numba import njit
def frame(sec=False):
 allr=pd.read_pickle(R/'cases.pkl')
 q=allr[(allr.secondary==sec)&allr.known].reset_index(drop=True)
 q['one']=1
 return q
def codeset(old,new,rule,alt=''):
 if alt=='nocontacts':
  a=old.prev
 elif rule=='O':a=old.f
 else:a=old.fg
 if rule=='O'and alt!='nocontacts': b=new.t
 else:b=new.tg
 m=np.array([[not w.isdisjoint(v) for v in b]for w in a],np.bool_)
 if rule=='P':
  m|=np.array([[not w.isdisjoint(v) for v in new.ts]for w in old.fs],np.bool_)
 return m
@njit(cache=True)
def exact_cond(bar):
 # Exact marginal assignment probabilities from forward and backward subset counts.
 n=len(bar);N=1<<n
 f=np.zeros(N);rev=np.zeros(N);rank=np.zeros(N,dtype=np.int32)
 f[0]=1;rev[N-1]=1
 for s in range(1,N):rank[s]=rank[s>>1]+s%2
 for i in range(N-1):
  u=rank[i];v=N-1-i;w=rank[v]-1
  for j in range(n):
   mask=1<<j
   if i&mask:continue
   if not bar[u,j]:f[i|mask]+=f[i]
   if not bar[w,j]:rev[v-mask]+=rev[v]
 mat=np.zeros((n,n))
 for i in range(N-1):
  u=rank[i]
  for j in range(n):
   mask=1<<j
   if i&mask==0 and not bar[u,j]:mat[u,j]+=f[i]*rev[i|mask]
 return mat/f[-1]
@njit(cache=True)
def sample_cond(bar,start,seed,steps):
 # Randomised feasible start, samples admissible rearrangements approximately
 # via symmetric two-, three- and four-cycle moves. Includes self-transitions.
 np.random.seed(seed)
 n=len(bar)
 p=start.copy();acc=np.zeros((n,n))
 burn=300
 for s in range(burn+steps):
  for _ in range(n):
   i=np.random.randint(n);j=np.random.randint(n)
   if i==j or bar[i,p[j]]:continue
   mode=np.random.randint(10)
   if mode<6:
    if not bar[j,p[i]]:
     p[i],p[j]=p[j],p[i]
   elif mode<9:
    k=np.random.randint(n)
    if i!=k and j!=k and not bar[j,p[k]] and not bar[k,p[i]]:
     p[i],p[j],p[k]=p[j],p[k],p[i]
   else:
    k=np.random.randint(n);l=np.random.randint(n)
    if i!=k and j!=k and i!=l and j!=l and k!=l and not bar[j,p[k]] and not bar[k,p[l]] and not bar[l,p[i]]:
     p[i],p[j],p[k],p[l]=p[j],p[k],p[l],p[i]
  if s>=burn:
   for i in range(n):acc[i,p[i]]+=1
 return acc/steps
def prob(bar,seed=77,nmc=12000):
 n=len(bar)
 assert not np.diag(bar).any()
 if not bar.any():return np.ones((n,n))/n,0
 if n<=15:q=exact_cond(bar);kind=1
 else:
  start=linear_sum_assignment(np.random.default_rng(seed).random(bar.shape)+bar*1e4)[1].astype('int64')
  assert not bar[np.arange(n),start].any()
  q=sample_cond(bar,start,seed,nmc);kind=2
 assert np.max(abs(q.sum(0)-1))<1e-7 and np.max(abs(q.sum(1)-1))<1e-7
 assert q[bar].sum()==0
 return q,kind
def testval(num,den,lab):
 g=pd.DataFrame({'g':np.asarray(lab),'n':np.asarray(num,dtype=float),'w':np.asarray(den,dtype=float)}).groupby('g').sum();m=g.n.sum()/g.w.sum()
 v=(g.n.sum()-g.n)/(g.w.sum()-g.w);se=np.sqrt((len(v)-1)*np.var(v))
 half=stats.t.ppf(.975,len(v)-1)*se
 return dict(est=m,lo=m-half,hi=m+half,G=len(v),pos=int((g.n>1e-8).sum()),min1=v.min(),max1=v.max(),eff=1/((g.w/g.w.sum())**2).sum())
def fit(x,w,lab):return testval(np.asarray(x)*np.asarray(w),w,lab)
K0=['orig','period','field'];KD=['orig','period','dom']
def cond(q,rule='O',keys=K0,seed=78231,nmc=9000,alt='',nocells=False):
 if alt=='nocontacts':q=q[~q.linked]
 q=q[~q[rule]].copy()
 rows=[]
 for j,(k,z)in enumerate(q.groupby(keys,observed=True)):
  n=len(z)
  if n==1 or (nocells and z.p0.nunique()<2):continue
  s=np.equal.outer(z.p0.values,z.p1.values)
  barred=codeset(z,z,rule,alt)
  p,meth=prob(barred,seed+j,nmc)
  need=(p*s).sum(1)
  rows.append([*k,n,np.trace(s),need.sum(),meth,len(set(z.p0)),len(set(z.p1)),int((np.diag(p)>1-1e-10).sum()),int(((need>1e-10)&(need<1-1e-10)).sum()),int(barred.sum())])
 cols=keys+['n','actual','expect','method','n0','n1','self','varies','nbar']
 t=pd.DataFrame(rows,columns=cols)
 t['ex']=100*(t.actual-t.expect)/t.n
 return t
def condstat(t):
 e=100*t.expect.sum()/t.n.sum()
 return dict(n=t.n.sum(),cells=len(t),obs=100*t.actual.sum()/t.n.sum(),exp=e,rel=t.actual.sum()/t.expect.sum(),exact_n=t.n[t.method<2].sum(),forced=t.self.sum(),vary=t.varies.sum(),**fit(t.ex,t.n,t.orig))
def temporal(q,r='O',keys=K0,seed=38765,nmc=9000):
 # All returnees and the conditioned subset. Also hold everybody in the same denominator on both components.
 a=cond(q,r,keys+['late'],seed,nmc)
 bb=[]
 for k,z in q.groupby(keys+['late'],observed=True):
  s=np.equal.outer(z.p0.values,z.p1.values)
  o=codeset(z,z,r)
  assert np.array_equal(np.diag(o),z[r]) and not np.any(o&~s)
  bb.append([*k,len(z),100*(np.diag(o).mean()-o.mean()),100*(np.diag(s).mean()-s.mean()),100*o.mean(),100*np.diag(o).mean()])
 b=pd.DataFrame(bb,columns=keys+['late','N','OE','SE','Og','Ob'])
 u=a.merge(b,on=keys+['late'])
 u['AE']=u.SE-u.OE
 u['Q']=u.ex*u.n/u.N
 u['RG']=100*u.expect/u.n
 u['RO']=100*u.actual/u.n
 e=u[u.late==0].merge(u[u.late==1],on=keys,suffixes=('0','1'))
 e['w']=e[['n0','n1']].min(axis=1)
 e['w_all']=e[['N0','N1']].min(axis=1)
 for f in ['OE','SE','AE','ex','Q','RG','Og','Ob','RO']:
  e['d'+f]=e[f+'1']-e[f+'0']
 e['change']=e.dex-e.dOE
 e['same_den']=e.dAE-e.dOE
 e['freerate']=e.dQ-e.dOE
 return e
def tstat(e,wt='w',what='change'):
 return dict(n=int((e.N1+e.N0).sum()),nfree=int((e.n1+e.n0).sum()),cells=len(e),weight=e[wt].sum(),**{c:np.average(e[c],weights=e[wt])for c in ['OE0','OE1','ex0','ex1','dOE','dex','dAE','dSE','dQ','RG0','RG1','Og0','Og1','Ob0','Ob1','RO0','RO1']},**fit(e[what],e[wt],e.orig))
def principal():
 q=frame()
 ar=[];br=[];cr=[];cells=[]
 for r in 'OGP':
  a=cond(q,r,nmc=30000)
  b=temporal(q,r,nmc=30000)
  for k,v in [('C1',a),('C2',b)]:
   v.to_csv(R/f'{k}_{r}.csv',index=False)
   cells.append(dict(rule=r,test=k,**(condstat(v) if k=='C1' else tstat(v))))
  print(r,'C1',condstat(a),'C2',tstat(b),flush=True)
  for orig,t in q.groupby(KD):
   o=codeset(t,t,r)
   s=np.equal.outer(t.p0.values,t.p1.values)
   ar.append([r,*orig,len(t),np.trace(o),np.trace(s),o.sum()/len(t),s.sum()/len(t)])
  for key in ['O','G','P']:
   if key!=r:continue
   y=(q.S&~q[key]).astype(float)
   c=q.assign(y=y).groupby(KD+['h0']).y.agg(['mean','size']).unstack().dropna()
   t=c['mean'];w=c['size'].min(axis=1);x=t[1]-t[0]
   z=pd.DataFrame({'c':x,'w':w,'n':c['size'].sum(axis=1)}).reset_index()
   z.to_csv(R/f'C3_{r}.csv',index=False)
   cr.append(dict(rule=r,**fit(x*100,w,c.index.get_level_values(0))))
 t=pd.DataFrame(ar,columns=['rule']+KD+['n','o','s','eo','es']).groupby('rule')[['n','o','s','eo','es']].sum()
 t['share']=100*(t.o-t.eo)/(t.s-t.es)
 print(t);print(pd.DataFrame(cr))
 table(t.reset_index(),'reread_ledger');table(pd.DataFrame(cells),'independent_C1_C2');table(pd.DataFrame(cr),'independent_C3')
if __name__=='__main__':principal()
