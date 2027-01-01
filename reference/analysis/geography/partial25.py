"""Sensitivity to ambiguous endpoints. The observed national affiliation is held fixed.
Restrictions on named regions are scenarios, not claims about actual residence."""
from base25 import *
from scipy.optimize import milp,Bounds,LinearConstraint,linear_sum_assignment
from scipy.sparse import lil_matrix
from itertools import product
from collections import Counter
def fobj(x):return int(np.sum(x*(x-1)))
def minco(b,opt):
 if not opt:return fobj(b)
 z=Counter(j for s in opt for j in s)
 starts=np.r_[0,np.cumsum([z[k]for k in range(len(b))])]
 costs=np.full((len(opt),starts[-1]),10**8,dtype='int32')
 for i,q in enumerate(opt):
  for j in q:costs[i,starts[j]:starts[j+1]]=2*(int(b[j])+np.arange(z[j]))
 a,r=linear_sum_assignment(costs)
 return fobj(b)+int(costs[a,r].sum())
def maxco(b,opt):
 # If moving an assignment from j to k strictly increases concentration
 # even using the maximum attainable mass in j and minimum in k, it is never optimal.
 b=b.copy(); opt=list(opt)
 while opt:
  caps=b.copy()
  for s in opt:caps[list(s)]+=1
  new=[];changed=False
  for q in opt:
   L=max(b[i] for i in q)
   possible=tuple(i for i in q if caps[i]>L)
   assert possible
   if len(possible)<len(q):changed=True
   if len(possible)==1:
    b[possible[0]]+=1
   else:new.append(possible)
  opt=new
  if not changed:break
 if not opt:return fobj(b)
 # Each possible total m_r uses the first m_r unit increments. Binary prefixes enforce this.
 z=Counter(opt);edges=[(i,j)for i,s in enumerate(z)for j in s]
 u=Counter(j for s in opt for j in s)
 slots=[(j,t)for j in u for t in range(u[j])]
 a=len(z)+len(b); h=a+len(slots)-len(u);n=len(edges)+len(slots)
 M=lil_matrix((h,n),dtype=float)
 bottom=np.r_[list(z.values()),np.zeros(len(b)),np.zeros(h-a)]
 top=np.r_[bottom[:a],np.full(h-a,np.inf)]
 cost=np.zeros(n);ub=np.ones(n)
 for k,(i,j)in enumerate(edges):
  M[i,k]=1;M[len(z)+j,k]=1;ub[k]=bottom[i]
 for k,(j,t)in enumerate(slots,len(edges)):
  M[len(z)+j,k]=-1;cost[k]=-2*(b[j]+t)
  if t>0:
   M[a,k-1]=1;M[a,k]=-1;a+=1
 assert a==h
 res=milp(cost,integrality=np.ones(n),bounds=Bounds(0,ub),constraints=LinearConstraint(M.tocsr(),bottom,top),options={'mip_rel_gap':0.,'time_limit':15.0})
 if not res.success:raise ValueError(str(res))
 assert abs(res.fun-round(res.fun))<1.e-5
 return fobj(b)-int(round(res.fun))
def coordinate(lst,narea,solve=True):
 x=np.zeros(narea,dtype=int);opt=[];z=np.zeros(narea);norm=0
 for s in lst:
  if len(s)==1:x[s[0]]+=1
  else:opt.append(tuple(s))
  z[list(s)]+=1/len(s);norm+=1/len(s)
 d=len(lst)*(len(lst)-1)
 even=(z@z-norm)/d
 if solve:
  mn=minco(x,opt)/d;mx=maxco(x,opt)/d
 else:
  # Relax the candidate restrictions on all non-singletons to get an outer envelope.
  lo=x.copy();hi=x.copy()
  for _ in opt:lo[np.argmin(lo)]+=1
  hi[np.argmax(x)]+=len(opt)
  mn=fobj(lo)/d;mx=fobj(hi)/d
 assert mn-1e-9<=even<=mx+1e-9
 return mn,even,mx
def diag(k,t,h,alls,mode):
 regs={r:j for j,r in enumerate(alls)};J=len(regs);H=set(h.r[h.hub==1])
 out=[];P=[];Q=[];full=tuple(range(J));flag=np.zeros(J,dtype=int)
 flag[[regs[r]for r in H]]=1
 for v in t.itertuples():
  def sel(s,absent,p):
   if mode=='unbounded' and p==0:return full
   if mode=='offmap' and absent:return full
   if len(s)==0:return full
   return tuple(regs[r]for r in s)
  u=sel(v.initial,v.initial_missing,v.p0); w=sel(v.final,v.final_missing,v.p1)
  P.append(u);Q.append(w)
  p=flag[list(u)];q=flag[list(w)]
  ph=p.mean();qh=q.mean()
  same=len(set(u)&set(w)); sameU=sum(flag[i]==0 for i in set(u)&set(w))
  UH=int((len(u)-p.sum())*q.sum());UU=int((len(u)-p.sum())*(len(w)-q.sum())-sameU)
  per=len(u)*len(w)
  out.append([q.min()-p.max(),qh-ph,q.max()-p.min(),int(UH==per),UH/per,int(UH>0),int(UU==per),UU/per,int(UU>0),1-same/per,
    int(p.min()==p.max()and q.min()==q.max()),(qh-ph)*int(p.min()==p.max()and q.min()==q.max()),ph,qh])
 r=pd.DataFrame(out,columns='gmin gmid gmax hit_def hit hit_may avoid_def avoid avoid_may D exact gdef origin_h destination_h'.split())
 a,b,c=coordinate(P,J,mode=='listed');x,y,z=coordinate(Q,J,mode=='listed')
 return dict(orig=k[0],period=k[1],n=len(t),**r.sum().to_dict(),cmin=x-c,cmid=y-b,cmax=z-a,origin_c=b,dest_c=y)
def tests():
 for i in range(90):
  rng=np.random.default_rng(i+112)
  z=rng.integers(0,6,4)
  opt=[tuple(rng.choice(4,int(rng.choice([2,2,3])),replace=False)) for j in range(i%7+1)]
  nums=[fobj(z+np.bincount(k,minlength=4)) for k in product(*opt)]
  assert minco(z,opt)==min(nums)and maxco(z,opt)==max(nums)
 printlog('90 enumeration tests passed')
def main():
 tests()
 d=pd.read_parquet(private('locall'))
 h=ranked(active5())
 maps={k:v for k,v in h.groupby(CP)}
 opts={k:[v for v,u in rc().items() if u[:2]==k] for k in settings.ORIGINS}
 have0=d.p0>0;have1=d.p1>0;both=d.initial.str.len().gt(0)&d.final.str.len().gt(0)
 lst=[('main',have0&have1,'listed'),('known_start_named_end',have0&both,'listed'),('known_start_offmap',have0,'offmap'),('known_start_free',have0,'unbounded'),
   ('all_names_complete',both&~(d.initial_missing|d.final_missing),'listed'),('both_named',both,'listed'),('any_incomplete_free',d.a.notna(),'offmap'),('all_free',d.a.notna(),'unbounded')]
 out=[];cells=[];srows=[]
 for name,ok,mode in lst:
  r=[]
  for k,t in d[ok].groupby(CP):
   assert len(t)>=2
   q=diag(k,t,maps[k],opts[k[0]],mode)
   r.append(q)
  v=pd.DataFrame(r);cells.append(v.assign(scenario=name));t=v.sum(numeric_only=True)
  mean=lambda key:np.average(v[key]*100,weights=v.n)
  f=dict(scenario=name,mode=mode,n=t.n,known_status=t.exact,both_status_G=100*t.gdef/t.exact,before=100*t.origin_h/t.n,after=100*t.destination_h/t.n,Glo=100*t.gmin/t.n,G=100*t.gmid/t.n,Ghi=100*t.gmax/t.n,
    UDtoH_lo=100*t.hit_def/(t.hit_def+t.avoid_may),UDtoH=100*t.hit/(t.hit+t.avoid),UDtoH_hi=100*t.hit_may/(t.hit_may+t.avoid_def),
    C0=mean('origin_c'),C1=mean('dest_c'),Clo=mean('cmin'),C=mean('cmid'),Chi=mean('cmax'),concentration_exact_endpoints=mode=='listed')
  out.append(f)
  for label in ['gmin','gmid','gmax','cmin','cmid','cmax']:
   y=v[label] if label.startswith('c') else v[label]/v.n
   srows.append(dict(scenario=name,quantity=label,n=t.n,**avg(v.orig,y,v.n)))
  printlog(name,len(d[ok]),'C bounds',round(f['Clo'],3),round(f['Chi'],3),'G bounds',round(f['Glo'],3),round(f['Ghi'],3))
 csvout(out,'missing');csvout(pd.concat(cells),'missing_cells');csvout(srows,'missing_tests')
if __name__=='__main__':main()
