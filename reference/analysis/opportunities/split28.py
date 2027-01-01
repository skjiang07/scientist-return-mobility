"""Compare real and artificial splits on common support. No attribution to causal mechanisms."""
from matched28 import *
from exact24 import njit,exact
@njit(cache=True)
def fast(A,L,ii):
 n=len(ii)
 reach=np.empty((n,n),np.bool_)
 for j in range(n):
  for k in range(n):reach[j,k]=A[ii[j],ii[k]]
 for r in range(n):
  for i in range(n):
   if reach[i,r]:
    for j in range(n):
     if reach[r,j]:reach[i,j]=True
 signed=0.;flips=0;seen=np.zeros(n,np.bool_);ids=np.zeros(n,np.int64)
 for i in range(n):
  if seen[i]:continue
  m=0
  for j in range(n):
   if reach[i,j] and reach[j,i]:
    ids[m]=ii[j];m+=1;seen[j]=True
  if m==1:continue
  F=np.empty((m,m),np.bool_);Y=np.empty((m,m),np.bool_)
  full=True;mov=0;obs=0
  for r in range(m):
   yes=no=False
   for j in range(m):
    y=L[ids[r],ids[j]];ok=A[ids[r],ids[j]];F[r,j]=ok;Y[r,j]=y
    if not ok:full=False
    elif y:yes=True
    else:no=True
   if Y[r,r]:obs+=1
   if yes and no:mov+=1
  flips+=mov
  if mov==0:continue
  if full:signed+=obs-Y.sum()/m
  elif m<=15:signed+=obs-(exact(F)*Y).sum()
  else:return 0.,0,False
 return signed,flips,True

def eval_block(A,L,ix,seed):
 s,f,ok=fast(A,L,ix)
 if ok:return s,f,0
 m=np.ix_(ix,ix);q=solve(A[m],L[m],seed,12000)
 return np.trace(L[m])-(q['p']*L[m]).sum(),q['flips'].sum(),1
def verify():
 rng=np.random.default_rng(157903)
 for n in range(2,11):
  for rep in range(25):
   A=rng.random((n,n))<rng.uniform(.1,.9);np.fill_diagonal(A,True)
   L=rng.random((n,n))<.32; ix=rng.permutation(n);a,b,c=eval_block(A,L,ix,rep)
   truth=solve(A,L,rep)
   assert abs(a-np.trace(L)+(truth['p']*L).sum())<1e-9 and b==truth['flips'].sum()
 printlog('225 artificial-block checks passed')
def paired(st,d,lab,rows,tests):
 vals={}
 for mode in ['F','Fh','Fb']:
  out=pd.DataFrame(index=d.index,columns=['effect','variable','av','possible'],dtype=float)
  blocks=movable=movable_n=0
  for key,g in d.groupby(scheme[mode],sort=True):
   ix=g.index.to_numpy();assert len(ix)>1
   p=st.pair(ix,'identifier');L=p[4];A=st.allowed(p,'bar',True)
   ans=solve(A,L,fingerprint(9034,key,'identifier'),45000)
   ex=(ans['p']*L).sum(1)
   out.loc[ix,['effect','variable','av','possible']]=np.stack([L.diagonal()-ex,ans['flips'],ex,ans['vary']],axis=1)
   blocks+=1;movable+=ans['hi']>ans['lo'];movable_n+=(ans['hi']>ans['lo'])*len(ix)
  assert out.notna().all(axis=None)
  v=out.effect;vals[mode]=v
  stat=pub.Stat(d.orig,100*v,np.ones(len(d)));lo,hi=stat.ci()
  rows.append(dict(pool=lab,method=mode,n=len(d),countries=stat.G,cells=blocks,variable_cells=movable,variable_cells_n=movable_n,variable_people=int(out.variable.sum()),variable_components_n=int(out.possible.sum()),obs=100*d.S.mean(),expected=100*out.av.mean(),value=stat.theta,lo=lo,hi=hi,p=stat.p()))
  printlog(lab,mode,len(d),int(out.variable.sum()),np.round([stat.theta,lo,hi],4))
  if mode=='Fb':
   assert abs(stat.theta-{'main':1.99325277012,'one-one':2.05976869619,'second':.69}[lab])<.005
 for a,b in [('F','Fh'),('Fh','Fb'),('F','Fb')]:
  v=vals[b]-vals[a];stat=pub.Stat(d.orig,100*v,np.ones(len(d)));lo,hi=stat.ci()
  tests.append(dict(pool=lab,change=a+' to '+b,n=len(d),value=stat.theta,lo=lo,hi=hi,p=stat.p()))
 return rows[-1]
def pseudo(st,d,lab,ref,rep=1000):
 rng=np.random.default_rng(fingerprint(2829,lab,'same_sizes')); totals=np.zeros(rep);flips=np.zeros(rep)
 n_const=0;n_jitter=0;retry=checks=0
 for number,(key,g)in enumerate(d.groupby(scheme['Fh'],sort=True)):
  p=st.pair(g.index.to_numpy(),'identifier');L=np.ascontiguousarray(p[4]);A=np.ascontiguousarray(st.allowed(p,'bar',True))
  ixlist=list(g.groupby(['number_band','size_band'],sort=True).indices.values())
  assert sum(map(len,ixlist))==len(g) and min(map(len,ixlist))>=2
  if len(ixlist)==1:
   # Keep exactly the same estimates when no artificial sorting is possible.
   subkey=tuple(g.iloc[0][scheme['Fb']])
   ans=solve(A,L,fingerprint(9034,subkey,'identifier'),45000)
   totals+=np.trace(L)-(ans['p']*L).sum();flips+=ans['flips'].sum()
   n_const+=len(g);continue
  n_jitter+=len(g)
  # Permute packages and keep their two endpoints together. Cache repeated draws of the same set.
  cache={}
  for r in range(rep):
   ords=rng.permutation(len(g));i=0
   for piece in ixlist:
    ix=np.sort(ords[i:i+len(piece)]);i+=len(piece)
    k=tuple(ix)
    if k not in cache:
     a,b,c=eval_block(A,L,ix,fingerprint(lab,number,k));cache[k]=(a,b)
     retry+=c;checks+=1
    aa,bb=cache[k];totals[r]+=aa;flips[r]+=bb
  assert i==len(g)
 assert n_const+n_jitter==len(d)
 average=100*totals/len(d);p025,p975=np.quantile(average,[.025,.975])
 printlog(lab,'random supply labels',round(average.mean(),4),round(p025,4),round(p975,4),'versus',round(ref['value'],4),'draws',rep)
 return dict(pool=lab,reps=rep,n=len(d),n_shuffled=n_jitter,unchanged=n_const,actual=ref['value'],mean=average.mean(),monte_carlo_se=average.std(ddof=1)/np.sqrt(rep),q025=p025,q975=p975,actual_minus_mean=ref['value']-average.mean(),actual_variable=ref['variable_people'],artificial_variable_mean=flips.mean(),unique_subsets=checks,MCfallback=retry)
def go():
 verify()
 rows=[];tests=[];pres=[]
 for lab in ['main','one-one','second']:
  st=Study('second' if lab=='second' else 'main');d=st.d;x=st.affil
  u=(~d.linked)&(~d.identifier)&(d.papers>0)
  if lab=='one-one':
   for t in ['old','new']:u&=d.a.map(x[x[t]].groupby('a').i.nunique()).eq(1)
  v=d[u];z=v.loc[v.groupby(scheme['Fb']).a.transform('size')>=2]
  assert len(z)=={'main':3532,'one-one':2272,'second':826}[lab]
  ref=paired(st,z,lab,rows,tests)
  save28(rows,'same_pool');save28(tests,'same_pool_paired')
  pres.append(pseudo(st,z,lab,ref));save28(pres,'placebo_split')
if __name__=='__main__':go()
