"""Same scientist, same topic, other domestic regions. Follow-up to the analytic plan. All results are aggregates."""
from supply24 import *
from scipy.sparse import csr_matrix
from scipy.stats import hypergeom
import itertools,math
from numba import njit
R=Path(os.environ['R'])
KLIST=[5,10,20]
@njit(cache=True)
def prob(n,m,k):
 if n<k:return np.nan
 if m<2:return 0.
 if n-m<k-1:return 1.
 # Q=probability the first k-1 are misses
 q=1.
 for j in range(k-1):
  q*=(n-m-j)/(n-j)
 # subtract 0 and 1 hits; a sole hit has k possible positions
 out=1.-q*((n-m-k+1)+k*m)/(n-k+1)
 return max(0.,min(1.,out))
@njit(cache=True)
def integrate(n,m,w,k):
 out=np.zeros(len(n))
 for j in range(len(n)):
  s=0.
  for h in range(len(w)):
   s+=prob(n[j],m[h,j],k)*w[h]
  out[j]=s
 return out
def checks():
 for n in range(1,12):
  for k in range(1,n+1):
   a=list(itertools.combinations(range(n),k))
   for m in range(n+1):
    empirical=sum(sum(i<m for i in v)>1 for v in a)/len(a)
    assert abs(prob(n,m,k)-empirical)<1.e-10
 rng=np.random.default_rng(426265)
 for k in KLIST:
  n=rng.integers(k,2500,1000);m=rng.integers(0,n+1)
  np.testing.assert_allclose(np.array([prob(int(i),int(j),k) for i,j in zip(n,m)]),hypergeom.sf(1,n,m,k),atol=1e-10)
 printlog('Verified the finite-population calculation against all combinations through n=11 and 3,000 larger alternatives.')
def regions():
 a=pd.read_parquet(WORK/'compact/active_authors.pq')
 lookup={}
 for j,start in enumerate((1998,2005,2012)):
  s=a[a.y.between(start-5,start-1)].groupby(['cc','rid'],as_index=False).authors.sum()
  for cc,g in s.sort_values(['authors','rid'],ascending=[False,True]).groupby('cc'):
   rr=g.rid.to_numpy('int64');h=np.arange(len(g))<math.ceil(.20*len(g))
   lookup[(cc,j)]=rr,h
 return lookup
def weighted(x,m):
 a=x[m].copy();q=a.w.to_numpy()
 return float((a.val*q).sum()/q.sum())
def run():
 checks()
 rr=regions()
 e=read('institutions',['family','rprimary'])
 fr=e.groupby('family').rprimary.first().sort_index().to_numpy('int64')
 assert len(fr)==e.family.max()+1 and e.groupby('family').rprimary.nunique().max()==1
 rcode=np.unique(fr);rt=np.full(rcode.max()+1,-1,np.int64)
 rt[rcode]=np.arange(len(rcode));frc=rt[fr]
 all_cols=np.arange(len(fr))
 mapr=csr_matrix((np.ones(len(fr),dtype='int32'),(all_cols,frc)),shape=(len(fr),len(rcode)))
 old=pd.read_parquet(private('known')).groupby('a').family.apply(lambda a:np.unique(a.to_numpy('int64'))).to_dict()
 f=pd.read_parquet(private('port_main'))
 wts={k0:(g.spec.to_numpy('int64'),g.w.to_numpy(float)) for k0,g in f.groupby('index0',sort=False)}
 missing0=0;triples=[];domestic=[]
 for pool in ['main','second']:
  d=pd.read_parquet(R/'private'/('exposure_'+pool+'.pq'))
  cross=[];home=[]
  wh={};uh={}
  for y,g in d.groupby('firstH'):
   with np.load(WORK/'stocks/main'/(str(y)+'.npz'))as info:
    t=info['key'][(info['n']>=3)&(info['y']>=2)]
   idx=(t&131071).astype('int64');topic=(t>>17).astype('int64')
   M=csr_matrix((np.ones(len(idx),dtype='int32'),(topic,idx)),shape=(8192,len(fr)))
   assert M.max()==1 and M.nnz==len(t)
   bytopic=(M@mapr).toarray()
   eligible=np.zeros(len(fr),'bool'); eligible[idx]=True
   count=np.bincount(frc[eligible],minlength=len(rcode))
   assert bytopic.shape[1]==len(rcode)
   assert (bytopic.max(axis=0)<=count).all()
   for z in g.itertuples():
    spec,w=wts[z.index0];assert abs(w.sum()-1)<1.e-6 and len(spec)>0
    R0,h0=rr[z.orig,z.period]
    assert len(R0)>=5
    # first-cell lookup for observed region, even if not active in the national ranking
    if z.p0 in R0:assert int(h0[R0==z.p0][0])==int(z.h0)
    else:missing0+=1;assert z.h0==0
    reg=np.r_[int(z.p0),R0];c=rt[reg]
    assert (c>=0).all()
    own=old[z.a];own=own[eligible[own]]
    values=bytopic[np.ix_(spec,c)].copy()
    N=count[c].copy()
    if len(own):
     row,ix=M[spec,:][:,own].nonzero()
     rm=frc[own]
     N-=np.bincount(rm,minlength=len(count))[c]
     tosub=np.zeros((len(w),len(count)),dtype='int32')
     np.add.at(tosub,(row,rm[ix]),1)
     values-=tosub[:,c]
    assert (N>=0).all() and (values>=0).all() and (values<=N).all()
    seen=(values>0).max(0);two=(values>=2).max(0)
    coverage=w@(values>0);coverage2=w@(values>=2)
    assert int(seen[0])==z.at_least_one and int(two[0])==z.same_topic_two and abs(coverage[0]-z.w_unlinked)<1.e-6
    assert abs(w@values[:,0]-z.n_unlinked)<1.e-6
    aa={'any_one':seen,'any_two':two,'paper_one':coverage,'paper_two':coverage2}
    for k in KLIST:
     unif=integrate(N,values,w,k)
     assert ((unif[np.isfinite(unif)]-coverage2[np.isfinite(unif)])<1.e-8).all()
     assert np.array_equal(np.isfinite(unif),N>=k)
     aa['fixed_'+str(k)]=unif
    aa['average_pool']=N
    home.append(dict(ix=z.Index,**{k:float(a[0])for k,a in aa.items()}))
    for exclusion in ['outside_former','outside_both']:
     mask=R0!=z.p0
     if exclusion=='outside_both':mask&=R0!=z.p1
     for k in [0]+KLIST:
      if k and exclusion=='outside_both':continue
      us=mask&(N[1:]>=k);I=us&h0;J=us&(~h0)
      if not I.any() or not J.any():continue
      lhs=np.flatnonzero(I)+1;rhs=np.flatnonzero(J)+1
      col=['any_one','any_two','paper_two','average_pool']if not k else ['paper_two','fixed_'+str(k),'average_pool']
      record=dict(orig=z.orig,dom=z.dom,period=z.period,h0=z.h0,exclude=exclusion,k=k,hh=len(lhs),uu=len(rhs))
      for name in col:
       A=aa[name]
       record['H_'+name]=float(A[lhs].mean())
       record['U_'+name]=float(A[rhs].mean())
      cross.append(record)
   printlog('lookup verified',pool,int(y),len(g))
  c=pd.DataFrame(cross)
  for (scope,k),u in c.groupby(['exclude','k']):
   for item in ['any_one','any_two','paper_two','fixed_'+str(k),'average_pool']:
    if 'H_'+item not in u or u['H_'+item].isna().all():continue
    assert u['H_'+item].notna().all() and u['U_'+item].notna().all()
    h=u['H_'+item];b=u['U_'+item];fac=100 if item!='average_pool'else 1
    delta=fac*(h-b)
    dirs=delta.groupby(u.orig).mean()
    info=stat(u.orig,delta,np.ones(len(u)))
    triples.append(dict(pool=pool,scope=scope,k=k,item=item,people=len(u),H=fac*h.mean(),U=fac*b.mean(),h_regions=int(u.hh.sum()),u_regions=int(u.uu.sum()),pos=int((dirs>1e-10).sum()),neg=int((dirs< -1e-10).sum()),eq_country=float(dirs.mean()),**info))
  a=d.join(pd.DataFrame(home).set_index('ix'))
  for k in [0]+KLIST:
   b=balance(a,KD,a.average_pool>=k);h=b.h0==1
   for item in (['any_one','any_two','paper_two','average_pool']if k==0 else ['paper_two','fixed_'+str(k),'average_pool']):
    fac=100 if item!='average_pool'else 1
    v=fac*b[item];w=b.weight
    loc=np.average(v[h],weights=w[h]);other=np.average(v[~h],weights=w[~h])
    info=stat(b.orig,2*w*v*(2*h.astype(int)-1),w)
    assert abs(info['value']-(loc-other))<1e-7
    domestic.append(dict(pool=pool,scope='actual_home_balanced',k=k,item=item,people=len(b),H=loc,U=other,**info))
  for name,rows in [('other_regions',triples),('home_regions',domestic)]:
   pd.DataFrame(rows).to_csv(R/'table'/(name+'.csv'),index=False,float_format='%.12g')
 printlog('All 13,150 original home scores reproduced, including origins outside ranked active list',missing0)
if __name__=='__main__':run()
