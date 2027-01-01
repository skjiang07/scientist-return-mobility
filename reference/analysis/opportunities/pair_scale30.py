"""Further robustness: equalise each region pair at the smaller pool, check arbitrary pool sizes and thresholds."""
from crosslookup30 import *
@njit(cache=True)
def matchpool(N,M,w,region,from_r,to_r,hub):
 # Compare all H vs U pairs per person. All pair differences receive weight 1/(H*U).
 out=np.zeros((7,2))
 for i in range(1,len(region)):
  if region[i]==from_r or not hub[i-1]:continue
  for j in range(1,len(region)):
   if region[j]==from_r or hub[j-1]:continue
   k=min(N[i],N[j]);out[0,0]+=1;out[0,1]+=k
   for axis in range(2):
    t=i if axis==0 else j
    n=N[t]
    if k>=1:out[1,axis]+=1
    for pos in range(M.shape[0]):
     m=M[pos,t]
     if k>=1:out[2,axis]+=w[pos]*m/n
     if m>=2:
      out[3,axis]+=w[pos]
      if k>=2:
       out[4,axis]+=w[pos]*prob(n,m,k)
       out[5,axis]+=w[pos]*m*(m-1)/(n*(n-1))
      if region[j]!=to_r and region[i]!=to_r and k>=2:out[6,axis]+=w[pos]*prob(n,m,k)
 return out
def pairrow(z,reg,h0,N,values,w,pool,threshold):
 t=matchpool(N,values,w,reg,int(z.p0),int(z.p1),h0)
 den=t[0,0]; den1=t[1,0]
 rr=reg[1:];b=(rr!=z.p0)&(rr!=z.p1)
 den2=((rr!=z.p0)&(N[1:]>=2)&h0).sum()*((rr!=z.p0)&(N[1:]>=2)&(~h0)).sum()
 den3=(b&h0).sum()*(b&(~h0)).sum()
 assert den1==t[1,1] and den>0
 record=dict(person_index=z.Index,country=z.orig,hub=z.h0,field=z.dom,period=z.period,comparison=pool,threshold=threshold,pairs=den,limited_pool=t[0,1]/den)
 for key,j,k in [('one_group',2,den1),('two_original',3,den),('two_equalised',4,den),('two_groups',5,den2),('two_equalised_outside_both',6,den3)]:
  record[key+'_pairs']=k
  record[key+'_H']=float(t[j,0]/k) if k else np.nan
  record[key+'_U']=float(t[j,1]/k) if k else np.nan
 return record
def export_pair(a):
 by=[];effects=[]
 for (pool,crit),b in pd.DataFrame(a).groupby(['comparison','threshold']):
  parts=['two_original_H','two_original_U','two_equalised_H','two_equalised_U']
  assert not b[parts].isnull().any().any()
  for c,t in b.groupby('country'):
   v=t[parts].mean()*100
   full=v.iloc[0]-v.iloc[1];eq=v.iloc[2]-v.iloc[3]
   by.append(dict(pool=pool,criterion=crit,country=c,n=len(t),pairs=int(t.pairs.sum()),**v.to_dict(),delta_full=full,delta_equal=eq,change=eq-full))
  d=100*((b.two_equalised_H-b.two_equalised_U)-(b.two_original_H-b.two_original_U))
  effects.append(dict(pool=pool,criterion=crit,n=len(b),**stat(b.country,d,np.ones(len(b)),wild=True)))
 pd.DataFrame(by).to_csv(R/'table/coverage_countries.csv',index=False,float_format='%.12g')
 pd.DataFrame(effects).to_csv(R/'table/coverage_changes.csv',index=False,float_format='%.12g')
 rs=[]
 for (pool,minnum),b in pd.DataFrame(a).groupby(['comparison','threshold']):
  for col in ['all','hub','field','period']:
   if col!='all' and (pool!='main' or minnum!=3):continue
   for v,t in ([(0,b)]if col=='all'else b.groupby(col)):
    for k in ['one_group','two_original','two_equalised','two_groups','two_equalised_outside_both']:
     if col!='all'and k not in ['two_original','two_equalised']:continue
     x=t.dropna(subset=[k+'_H',k+'_U'])
     g=x.country;h=x[k+'_H']*100;u=x[k+'_U']*100;d=h-u
     c=d.groupby(g).mean()
     r=stat(g,d,np.ones(len(d)),wild=True)
     rs.append(dict(pool=pool,criterion=minnum,dimension=col,level=v,measure=k,N=len(x),pairs=int(x[k+'_pairs'].sum()),avg_cap=x.limited_pool.mean() if k in ['two_original','two_equalised'] else np.nan,H=h.mean(),U=u.mean(),pos=int((c>1e-9).sum()),negative=int((c< -1e-9).sum()),country_equal=float(c.mean()),**r))
 pd.DataFrame(rs).to_csv(R/'table/paired_regions.csv',index=False,float_format='%.12g')
def checks2():
 rng=np.random.default_rng(52925)
 for size in range(6,23):
  r=np.arange(size);h=(r[1:]<size//2)
  n=rng.integers(0,50,size);m=np.stack([rng.integers(0,n+1)for _ in range(4)])
  w=rng.random(4);w/=w.sum();ref=matchpool(n,m,w,r,1,4,h)
  left=np.flatnonzero((r[1:]!=1)&h)+1;right=np.flatnonzero((r[1:]!=1)&(~h))+1
  v=np.zeros_like(ref)
  for i,j in itertools.product(left,right):
   s=min(n[i],n[j]);v[0]+=[1,s];v[1]+=int(s>=1)
   for col,idx in enumerate([i,j]):
    if s>=1:v[2,col]+=w@m[:,idx]/n[idx]
    v[3,col]+=w@(m[:,idx]>=2)
    if s>=2:
     p=w@hypergeom.sf(1,n[idx],m[:,idx],s)
     v[4,col]+=p
     v[5,col]+=w@hypergeom.sf(1,n[idx],m[:,idx],2)
     if i!=4 and j!=4:v[6,col]+=p
  np.testing.assert_allclose(v,ref,atol=1e-9)
 printlog('Passed region pair benchmark checks')
def repeat():
 checks2()
 rr=regions()
 e=read('institutions',['family','rprimary'])
 fr=e.groupby('family').rprimary.first().sort_index().to_numpy('int64')
 rcode=np.unique(fr);rt=np.full(rcode.max()+1,-1,np.int64);rt[rcode]=np.arange(len(rcode))
 frc=rt[fr];mapr=csr_matrix((np.ones(len(fr),dtype='int32'),(np.arange(len(fr)),frc)),shape=(len(fr),len(rcode)))
 old=pd.read_parquet(private('known')).groupby('a').family.apply(lambda a:np.unique(a.to_numpy('int64'))).to_dict()
 f=pd.read_parquet(private('port_main'));wts={idx:(g.spec.to_numpy('int64'),g.w.to_numpy(float))for idx,g in f.groupby('index0',sort=False)}
 rows=[]
 for lim,yrs in [(3,2),(8,3)]:
  for pool in ['main','second']:
   d=pd.read_parquet(R/'private'/('exposure_'+pool+'.pq'))
   for y,g in d.groupby('firstH'):
    with np.load(WORK/'stocks/main'/(str(y)+'.npz'))as a:
     t=a['key'][(a['n']>=lim)&(a['y']>=yrs)]
    idx=(t&131071).astype('int64');topic=(t>>17).astype('int64')
    M=csr_matrix((np.ones(len(idx),dtype='int32'),(topic,idx)),shape=(8192,len(fr)))
    bytopic=(M@mapr).toarray()
    eligible=np.zeros(len(fr),'bool');eligible[idx]=True
    count=np.bincount(frc[eligible],minlength=len(rcode))
    for z in g.itertuples():
     spec,w=wts[z.index0];R0,h0=rr[z.orig,z.period]
     reg=np.r_[int(z.p0),R0];c=rt[reg];own=old[z.a];own=own[eligible[own]]
     N=count[c].copy();values=bytopic[np.ix_(spec,c)].copy()
     if len(own):
      row,ix=M[spec,:][:,own].nonzero()
      rm=frc[own]
      N-=np.bincount(rm,minlength=len(count))[c]
      tosub=np.zeros((len(w),len(count)),dtype='int32')
      np.add.at(tosub,(row,rm[ix]),1)
      values-=tosub[:,c]
     assert (values<=N).all()and(values>=0).all()
     if lim==3:assert np.isclose(w@values[:,0],z.n_unlinked)
     rows.append(pairrow(z,reg,h0,N,values,w,pool,lim))
   printlog(lim,pool,'lookup complete')
 export_pair(rows)
 vals=pd.read_csv(R/'table/paired_regions.csv').query("criterion==3 and dimension=='all' and measure=='two_original'").set_index('pool')
 old=pd.read_csv(R/'table/other_regions.csv').query("scope=='outside_former' and k==0 and item=='paper_two'").set_index('pool')
 for lab in vals.index:
  cols=['H','U','value','lo','hi','p']
  np.testing.assert_allclose(vals.loc[lab,cols].astype(float).to_numpy(),old.loc[lab,cols].astype(float).to_numpy(),atol=1e-6)
 printlog('All equal-weight region and region-pair mean estimates match.')
if __name__=='__main__':repeat()
