"""Reproduce the archived artificial partitions. Retain country, geometry and assignment-variation diagnostics.
The only stored micro matrices are anonymous local scratch intermediates, never part of a public output."""
from prep30 import *
from collections import defaultdict
import sys
@njit(cache=True)
def fixed(A,L,src,base,ix):
 n=len(ix);x=np.empty((n,n),np.bool_)
 for i in range(n):
  for j in range(n):x[i,j]=A[ix[i],ix[j]]
 for j in range(n):
  for k in range(n):
   if x[k,j]:
    for r in range(n):
     if x[j,r]:x[k,r]=True
 lose=0.;var=0;dups=0
 for i in range(n):
  a=ix[i];vary=False
  for j in range(n):
   b=ix[j]
   if a!=b and src[a]==src[b]:dups+=1
   if x[i,j] and x[j,i] and A[a,b] and L[a,b]!=L[a,a]:vary=True
  if vary:var+=1
  else:lose+=base[a]
 return lose,var,dups,n if dups==n*(n-1) else 0
def build_ord(sets,src,mode,rng,reps):
 # Each row maps the observed slot to the row occupying that slot after shuffling.
 # Within: each subgroup retains its exact composition by region.
 # Geometry: region bundles of equal multiplicity may swap roles before the within shuffle.
 n=len(src);u=np.arange(n,dtype=np.int64);templates=np.concatenate(sets)
 different=np.empty(n,dtype='int32')
 for j,g in enumerate(sets):different[g]=j
 if mode in ('original','another'):
  return np.stack([rng.permutation(n)for i in range(reps)]),n
 sizes=defaultdict(list)
 for h in np.unique(src):
  v=u[src==h];sizes[len(v)].append(v)
 result=np.tile(u,(reps,1))
 for freq,ix in sizes.items():
  a=np.stack(ix);m=len(a)
  if mode=='geometry' and m>1:
   ix2=rng.permuted(np.tile(np.arange(m),(reps,1)),axis=1)
   vals=a[ix2]
   if freq>1:vals=rng.permuted(vals,axis=2)
   result[:,a.ravel()]=vals.reshape(reps,-1)
  elif freq>1:
   vals=rng.permuted(np.tile(a,(reps,1,1)),axis=2)
   result[:,a.ravel()]=vals.reshape(reps,-1)
 assert np.all(np.sort(result[:5],axis=1)==u)
 # Count records capable of assignment to a different subgroup under this design.
 nshift=0
 for freq,ix in sizes.items():
  if mode=='geometry':
   a=np.concatenate(ix)
   if np.unique(different[a]).size>1:nshift+=len(a)
  else:
   for a in ix:
    if np.unique(different[a]).size>1:nshift+=len(a)
 return result[:,templates],nshift
def subeval(A,L,src,base,ix,lab,number,mode,orig,cache):
 key=tuple(ix)
 if key in cache:return cache[key]
 seed=fingerprint(lab,number,key) if mode=='original' else fingerprint(lab,mode,number,key,30895)
 z,v,c=eval_block(A,L,ix,seed)
 q,r,w,t=fixed(A,L,src,base,ix);assert v==r
 # Avoid introducing simulation differences for observed subgroups in matched controls.
 if key in orig and mode!='original':z=orig[key]
 val=np.array([z,v,q,w,t],float);cache[key]=(val,c)
 return val,c
def go(lab,mode,rep):
 dat=pickle.loads((R/'private'/(lab+'.pickle')).read_bytes())
 rng=np.random.default_rng(fingerprint(2829,lab,'same_sizes')if mode=='original'else fingerprint(30657,lab,mode,rep))
 C=sorted(set(g[4]['country']for g in dat))
 totals=np.zeros((len(C),2,rep,5));meta=[];warm=False
 total=sum(a[4]['n'] for a in dat)
 for number,(A,L,src,sets,group,base,fl)in enumerate(dat):
  n=len(A);nat=group['country'];j=C.index(nat);h=group['hub']
  assert abs(sum(group['subscores'].values())-group['real'])<1e-9
  orig=group['subscores'];loss=0.;v0=0
  for sub in sets:
   ix=np.sort(sub);m=np.ix_(ix,ix)
   lo,vi,a,b=fixed(A,L,src,base,ix);loss+=lo;v0+=vi
  assert v0==group['real_v']
  gm={k:v for k,v in group.items()if k!='subscores'};gm['real_fixed_loss']=loss
  gm['real_retained_loss']=group['coarse']-group['real']-loss
  if len(sets)==1:
   art=np.tile(np.array([group['real'],group['real_v'],0.,group['same_pairs'],group['real_pure_n']]),(rep,1));ns=0;cache={};fb=0
  else:
   arr,ns=build_ord(sets,src,mode,rng,rep);cache={};fb=0
   art=np.zeros((rep,5));sizes=list(map(len,sets));pre=0
   for size in sizes:
    ids=arr[:,pre:pre+size].copy();ids.sort(axis=1);pre+=size
    keys,inv=np.unique(ids,axis=0,return_inverse=True);inv=inv.ravel()
    buf=np.empty((len(keys),5))
    for ai,ix in enumerate(keys):
     count=len(cache)
     buf[ai],c=subeval(A,L,src,base,ix,lab,number,mode,orig,cache)
     if count<len(cache):fb+=c
    art+=buf[inv]
   assert pre==n
   if mode in ('within','geometry'):
    assert (art[:,3]==group['same_pairs']).all()and(art[:,4]==group['real_pure_n']).all()
   if not ns:
    assert np.max(abs(art[:,0]-group['real']))<1e-8
  totals[j,h]+=art
  gm.update(eligible=ns,subsets=len(cache),fallback=fb)
  for k,f in enumerate(['art','art_v','art_loss','art_pairs','art_pure']):gm[f]=art[:,k].mean()
  meta.append(gm)
  if number%80==0:printlog('progress',lab,mode,number+1,'of',len(dat))
 tab=pd.DataFrame(meta);name=lab+'_'+mode+'_'+str(rep)
 tab.to_csv(R/'private'/('terms_'+name+'.csv'),index=False,float_format='%.16g')
 np.savez_compressed(R/'private'/(name+'.npz'),nations=np.array(C),totals=totals)
 s=totals[:,:,:,0].sum(axis=(0,1))*100/total
 real=tab.real.sum()*100/total
 printlog(name,'n,origin-label swap eligible,cache,MC',total,int(tab.eligible.sum()),int(tab.subsets.sum()),int(tab.fallback.sum()),'mean,min,max,real,tail',s.mean(),s.min(),s.max(),real,int((s<=real+1e-9).sum()))
 if mode=='original':
  ref=pd.read_csv(prev/'placebo_split.csv').set_index('pool').loc[lab]
  assert rep==1000
  np.testing.assert_allclose([s.mean(),*np.quantile(s,[.025,.975]),s.std(ddof=1)/np.sqrt(rep),tab.art_v.sum(),tab.subsets.sum(),tab.fallback.sum()],[ref['mean'],ref.q025,ref.q975,ref.monte_carlo_se,ref.artificial_variable_mean,ref.unique_subsets,ref.MCfallback],atol=1e-8)
if __name__=='__main__':
 for lab in sys.argv[1].split(','):
  for mode in sys.argv[2].split(','):go(lab,mode,int(sys.argv[3]))
