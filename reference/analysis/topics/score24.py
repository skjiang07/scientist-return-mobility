from env24 import *
import scipy.sparse as sp
from scipy.sparse import csr_matrix
from scipy.spatial import distance
def arm(pool,d,inst):
 # Arrays are dense within the broadest comparison group, sparse in full population.
 g=d.groupby(['orig','period','dom']).indices
 ii=np.concatenate([np.repeat(z,len(z)) for z in g.values()]).astype('int32')
 jj=np.concatenate([np.tile(z,len(z)) for z in g.values()]).astype('int32')
 return ii,jj
def keyframe(pool):
 d=load(pool);x=pd.read_parquet(private('inst_'+pool))
 return d,x
def score(pool,mode):
 out=WORK/'scores'/(pool+'_'+mode+'.npz')
 port={'unit':'main'}.get(mode,mode)
 stock={'home':'main','beforelast':'main'}.get(mode,mode)
 d,x=keyframe(pool)
 if mode in ('supply_now','both_now','abroad_now'):
  d=d.assign(firstH=d.L-1)
  stock='main'
 arm1,arm2=arm(pool,d,x)
 personal=pd.read_parquet(private('port_'+port if pool!='wide' else 'port_wide'))
 portfolios=personal[personal.index0.isin(d.index0)]
 e=read('institutions',['i','family','rprimary']).reset_index()
 transform=e.set_index('i')['index' if mode=='unit' else 'family']
 regions=e.rprimary.values if mode=='unit' else e.groupby('family').rprimary.first().sort_index().values
 assert (e.groupby('family').rprimary.nunique().max()==1)
 N=len(d);addr=x[x.new].copy();addr['fid']=addr.i.map(transform)
 absent=addr[addr.fid.isna()]
 assert absent.empty, (len(absent), mode)
 arr=addr.drop_duplicates(['a','fid']).copy()
 pos=pd.Series(d.index,index=d.a)
 keys=arr.fid.to_numpy('int32'); kset,fcode=np.unique(keys,return_inverse=True)
 rec=csr_matrix((np.ones(len(keys)),(fcode,arr.a.map(pos).values)),shape=(len(kset),N))
 assert np.all(rec.sum(axis=0)>0)
 mapped=d.p1.values[arr.a.map(pos).values]
 assert np.all((regions[keys]==mapped)|((pool=='wide')&(mapped==0)))
 urn=np.full(len(regions),-1,'int32');urn[kset]=np.arange(len(kset))
 # For local opportunities use all local organizations, excluding all old affiliates.
 if mode=='main':
  prev=pd.read_parquet(private('known_wide'if pool=='wide'else 'known'))[['a','family']].drop_duplicates()
  prev=prev[prev.a.isin(d.a)]
  of=x[x.old & (x.family>=0)][['a','family']].drop_duplicates()
  def omat(h):
   return csr_matrix((np.ones(len(h),dtype=bool),(h.a.map(pos).values,h.family.values)),shape=(N,len(regions)))
  bef=omat(prev);own=omat(of)
  qualrows=[]
 def blank():return np.zeros(len(arm1),np.float32)
 coverage=blank();weak=blank();rich=blank();cos=blank();logvol=blank();total=blank();peak=blank()
 n_papers=np.zeros(N,'int32');nspec=np.zeros(N,'int32')
 for y,h in d.groupby('firstH'):
  slots=np.zeros(N,'int32');slots[h.index]=np.arange(len(h))
  ids=np.flatnonzero(d.firstH.values[arm1]==y);rr,cc=slots[arm1[ids]],arm2[ids]
  v=portfolios[portfolios.firstH==y];offset=pd.Series(np.arange(len(h)),index=h.index0)
  rk=v.index0.map(offset).values
  freq=csr_matrix((v.w.values,(rk,v.spec)),shape=(len(h),8192))
  n_papers[h.index[rk]]=v.papers
  nspec[h.index]=np.asarray((freq>0).sum(1)).ravel()
  eligible=n_papers[h.index]>0
  assert np.allclose(freq.sum(1).A.ravel(),eligible.astype(float))
  with np.load(WORK/'stocks'/stock/(str(y)+'.npz'))as tab:
   idx=tab['key'];ct=tab['n'];ny=tab['y']
  unit=idx&131071;topic=idx>>17
  ok=(ct>=3)&(ny>=2)
  if mode=='main':
   org=csr_matrix((np.ones(ok.sum()),(topic[ok],unit[ok])),shape=(8192,len(regions)))
   # count matching families per topic in the home region, excluding known workplaces
   totals=org@csr_matrix((np.ones(len(regions)),(np.arange(len(regions)),regions)),shape=(len(regions),regions.max()+1))
   def avail(m):
    a=freq.tocoo(); ri=a.row; spec=a.col
    n=np.asarray(totals[spec,h.p0.values[ri]]).ravel()
    c=np.asarray((org[spec].multiply(m[h.index[ri]])).sum(1)).ravel()
    hits=n-c
    assert (hits>=0).all()
    return np.bincount(ri,weights=hits*a.data,minlength=len(h)),np.bincount(ri,weights=(hits>0)*a.data,minlength=len(h))
   # Prior collaborators outside p0 must not be subtracted from local counts.
   def local(m):
    tmp=m.tocoo();take=(d.p0.values[tmp.row]==regions[tmp.col])
    return csr_matrix((tmp.data[take],(tmp.row[take],tmp.col[take])),shape=m.shape)
   na,wa=avail(local(own));nb,wb=avail(local(bef))
   assert (nb<=na+1e-9).all()
   qualrows.append(pd.DataFrame(dict(rowid=h.index,n_local=na,w_local=wa,n_unlinked=nb,w_unlinked=wb)))
  posj=urn[unit];q=posj>=0
  def mat(y):
   return csr_matrix((y[q].astype('float64'),(topic[q],posj[q])),shape=(8192,len(kset)))@rec
  def binm(a):a.eliminate_zeros();a.data[:]=1;return a
  def dot(freq,cap):
   tab=freq@cap
   return tab.toarray()[rr,cc]
  b=binm(mat(ok))
  coverage[ids]=dot(freq,b)
  if mode=='main':
   weak[ids]=dot(freq,binm(mat(ct>=1)))
   rich[ids]=dot(freq,binm(mat((ct>=8)&(ny>=3))))
   w=mat(ct)
   size=np.asarray(w.sum(0)).ravel()
   total[ids]=np.log1p(size[cc])
   # cosine between the scientist's topic distribution and external topic author counts
   nor=np.sqrt(np.asarray(w.power(2).sum(0)).ravel())
   den=np.sqrt(np.asarray(freq.power(2).sum(1)).ravel())
   cos[ids]=dot(freq,w)/np.maximum(den[rr]*nor[cc],1e-12)
   w.data=np.log1p(w.data)
   logvol[ids]=dot(freq,w)
   peak[ids]=(np.asarray(b.sum(0)).ravel()[cc]>0)
  if y in [1996,2005,2010,2014,2018]:printlog(pool,mode,y,len(h))
 assert np.all(coverage>=0) and np.all(coverage<=1.000001)
 obj=dict(ii=arm1,jj=arm2,score=coverage,papers=n_papers,num_topics=nspec)
 if mode=='main':
  obj.update(weak=weak,rich=rich,cos=cos,logvol=logvol,total=total,active=peak)
  pd.concat(qualrows).sort_values('rowid').to_parquet(private('opps_'+pool),index=False)
 np.savez(out,**obj)
 diag=arm1==arm2
 printlog('scored',pool,mode,len(coverage),'personal',int((n_papers>0).sum()),'median papers',np.median(n_papers),'matched',np.round(coverage[diag].mean(),3))
if __name__=='__main__':
 for mode in sys.argv[1:] or ['main','sub','pinned','home','small','beforelast','unit','short']:
  for pool in ['main','second'] if mode=='main'else ['main']:score(pool,mode)
