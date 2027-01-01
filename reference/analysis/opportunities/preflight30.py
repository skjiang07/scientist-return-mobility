"""Validate complete enumeration for small groups and every shuffle's geometric invariants."""
from partition30 import *
import itertools
def main():
 rng=np.random.default_rng(6721)
 rep=100
 L=np.array([[True,True,False,False]]*2+[[False,False,True,True]]*2)
 A=np.ones_like(L);origin=np.array([0,0,1,1],int);base=L.diagonal()-L.mean(1)
 ix=np.arange(4);ex=unres(L);all_assignments=[np.mean([L[i,j]for i,j in enumerate(t)])for t in itertools.permutations(ix)]
 assert abs(ex/4-(1-np.mean(all_assignments)))<1.e-8
 for j in range(2,9):
  A=rng.random((j,j))>.25;np.fill_diagonal(A,True);L=rng.random((j,j))<.45;origin=np.sort(rng.integers(0,4,j))
  solver=solve(A,L);base=L.diagonal()-(solver['p']*L).sum(1);ex2=unres(L)
  for ii in itertools.chain.from_iterable(itertools.combinations(range(j),n)for n in range(2,j+1)):
   u=np.array(ii,dtype=np.int64);m=np.ix_(u,u);a,b,c,d=fixed(A,L,origin,base,u)
   ref=solve(A[m],L[m]);assert np.isclose(a,base[u][~ref['flips']].sum());assert b==ref['flips'].sum()
   assert d==len(u)*int(len(set(origin[u]))==1)
   v,fl,mc=eval_block(A,L,u,33);assert fl==b and np.isclose(v,np.trace(L[m])-(L[m]*ref['p']).sum())
  if j>=4:
   for k in range(2,j-1):
    exp=[]
    for ii in itertools.combinations(range(j),k):
     a=np.asarray(ii);b=np.setdiff1d(np.arange(j),a)
     exp.append(unres(L[np.ix_(a,a)])+unres(L[np.ix_(b,b)]))
    assert np.isclose(np.mean(exp),ex2*(j-2)/(j-1))
 printlog('Exact small-matrix checks passed, including the closed form.')
 for _ in range(150):
  n=int(rng.integers(4,34));src=rng.integers(0,8,n)
  sets=list(np.array_split(rng.permutation(n),int(rng.integers(2,n//2+1))))
  assert min(map(len,sets))>=2
  for mode in ['original','within','geometry']:
   arr,ne=build_ord(sets,src,mode,rng,rep)
   assert np.all(np.sort(arr,axis=1)==np.arange(n))
   if mode!='original':
    s=0
    for group in sets:
     j=src[arr[:,s:s+len(group)]];s+=len(group)
     if mode=='within':assert np.all(j==src[group])
     x=np.bincount(src[group],minlength=8)
     assert np.all(np.sort((j[:,:,None]==np.arange(8)).sum(axis=1),axis=1)==np.sort(x))
 printlog('45,000 allocation checks passed.')
 # Check current data for coverage and whether the diagnostic roots correctly resolve.
 for name in ['main','second']:
  d=load(name)
  assert d.a.nunique()==len(d)
  printlog(name,len(d),d.h0.dtype,d.age.isna().sum(),[f for f in d.columns if 'size' in f],int(d.number.isna().sum()))
if __name__=='__main__':main()
