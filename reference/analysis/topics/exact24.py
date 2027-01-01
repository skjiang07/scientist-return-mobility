"""Uniform conditional assignments with row-specific exclusions.

Start from the observed perfect matching. An allowed edge i->j is feasible
iff it lies in the same strongly connected component as the diagonal.
Factor the assignment by SCC. For small blocks, marginal probabilities
are permanent ratios from subset recursion. Larger ones use an alternating
walk with a hole. Delete one matched edge uniformly. Its unmatched row
draws uniformly from its allowed columns, displacing the previous owner.
Stop when the hole is filled. Every completed sequence has a reverse with
the same probability (reverse row sequence, same product of reciprocal
degrees and same first-row probability). Symmetric truncation rejects
long walks. Any required alternating cycle has positive probability.
Both chains retain self-transitions. No forced move away from own record.
"""
from env24 import *
from numba import njit
from scipy.sparse.csgraph import connected_components
from scipy.optimize import linear_sum_assignment
import itertools
@njit(cache=True)
def exact(A):
 n=len(A);N=1<<n
 ways=np.zeros(N);remaining=np.zeros(N);rank=np.zeros(N,np.int32)
 ways[0]=1;remaining[N-1]=1
 for x in range(1,N):rank[x]=rank[x>>1]+(x&1)
 for s in range(N-1):
  r=rank[s]
  if not ways[s]:continue
  for j in range(n):
   if A[r,j] and not (s&(1<<j)):ways[s+(1<<j)]+=ways[s]
 out=np.zeros((n,n))
 for s in range(N-2,-1,-1):
  r=rank[s]
  if not ways[s]:continue
  for j in range(n):
   if A[r,j] and not(s&(1<<j)):
    v=remaining[s+(1<<j)]
    remaining[s]+=v
    out[r,j]+=ways[s]*v
 assert ways[N-1]>0
 return out/ways[N-1]
@njit(cache=True)
def walk(A,start,seed,steps,burn):
 np.random.seed(seed)
 n=len(A);p=start.copy();who=np.zeros(n,np.int64)
 edges=np.zeros((n,n),np.int32);degree=np.zeros(n,np.int32)
 for i in range(n):
  for j in range(n):
   if A[i,j]:
    edges[i,degree[i]]=j
    degree[i]+=1
 acc=np.zeros((n,n),np.float64);fail=0;change=0
 for step in range(steps+burn):
  for i in range(n):who[p[i]]=i
  q=p.copy()
  u=np.random.randint(n);free=q[u]
  for k in range(24*n+50):
   v=edges[u,np.random.randint(degree[u])]
   q[u]=v
   if v==free:
    p=q
    if k>0:change+=1
    break
   w=who[v];who[v]=u;u=w
  else:fail+=1
  if step>=burn:
   for i in range(n):acc[i,p[i]]+=1.
 return acc/steps,fail,change
def solve(A,local,seed=220501,sweeps=4500,details=True):
 A=np.ascontiguousarray(A,dtype=bool)
 n=len(A)
 assert (n>0 and np.diag(A).all()) and local.shape==A.shape
 ncomp,comp=connected_components(sp.csr_matrix(A),connection='strong')
 feas=A&(comp[:,None]==comp[None,:])
 pm=np.zeros((n,n));pm2=pm.copy()
 flips=(feas&local).any(1)&(feas&~local).any(1)
 locked=feas.sum(1)==1
 mn=mx=fails=mcsize=mcnum=steps=0;vary=np.zeros(n,bool)
 rng=np.random.default_rng(seed)
 for i in range(ncomp):
  t=np.flatnonzero(comp==i);idx=np.ix_(t,t);f=feas[idx];z=local[idx];k=len(t)
  if k==1:
   pm[t,t]=pm2[t,t]=1.
   mn+=int(z[0,0]);mx+=int(z[0,0]);continue
  def extreme(r):
   opt=linear_sum_assignment(np.where(f,z.astype(float)*r,k+1))
   assert f[opt].all()
   return int(z[opt].sum())
  a,b=extreme(1),extreme(-1)
  mn+=a;mx+=b;vary[t]=b>a
  if f.all():
   pm[idx]=pm2[idx]=1/k
  elif k<=15:
   pm[idx]=pm2[idx]=exact(f)
  else:
   alt=linear_sum_assignment(np.where(f,rng.random(f.shape),k+1))[1].astype('int64')
   assert f[np.arange(k),alt].all()
   burn=400
   for j,(mat,s)in enumerate(((pm,np.arange(k,dtype='int64')),(pm2,alt))):
    r,fail,change=walk(f,s,int(rng.integers(1,2100000000)),sweeps,burn)
    mat[idx]=r
    fails+=fail
    assert change>0
    steps+=sweeps+burn
   mcsize+=k;mcnum+=1
 assert mn<=np.trace(local)<=mx
 assert np.allclose(pm.sum(1),1) and np.allclose(pm.sum(0),1)
 assert np.allclose(pm2.sum(1),1)and np.allclose(pm2.sum(0),1)
 assert not np.any((pm+pm2)[~feas]>0)
 p=(pm+pm2)*0.5
 return dict(p=p,flips=flips,locked=locked,vary=vary,lo=mn,hi=mx,chain=(pm-pm2),edges=feas.sum(1),mcsize=mcsize,mcnum=mcnum,reject=fails,steps=steps,feasible=feas)
def verify():
 rng=np.random.default_rng(52)
 checks=0;maxerr=0.;merr=0
 for n in range(2,9):
  for p in (0.24,.58,.82):
   A=rng.uniform(size=(n,n))<=p;np.fill_diagonal(A,1)
   t=rng.integers(0,2,size=A.shape,dtype='int8').astype(bool)
   vals=[];ids=np.arange(n);prob=np.zeros_like(A,dtype=float)
   for per in itertools.permutations(range(n)):
    if A[ids,per].all():
     prob[ids,per]+=1;vals.append(t[ids,per].sum())
   prob/=len(vals)
   sol=solve(A,t)
   assert (sol['lo'],sol['hi'])==(min(vals),max(vals))
   assert np.all((prob>0)==sol['feasible'])
   maxerr=max(maxerr,np.max(abs(sol['p']-prob)))
   checks+=1
 for n,p in [(5,.4),(10,.5),(14,.45),(16,.55),(18,.32)]:
  A=rng.uniform(size=(n,n))<p;np.fill_diagonal(A,1)
  prob=exact(A)
  hat,_,_=walk(A,np.arange(n),7138+n,75000,700)
  merr=max(merr,np.max(abs(hat-prob)))
 assert maxerr<1e-10 and merr<.025
 out=dict(enumerated_blocks=checks,max_exact_err=maxerr,mc_checks=5,max_pairwise_MC_error=merr)
 print(out);tojson('solver_checks',out)
if __name__=='__main__':verify()
