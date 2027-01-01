"""Employment-only sensitivity analysis in other ORCID profiles and harmonized comparisons."""
from jobpaths26 import *
def extract():
 files=sorted((R/'private'/'jobs').glob('*.pq'))
 allpaths=[]
 for f in files:
  x=pd.read_parquet(f)
  assert list(x.columns[1:])==list(Entry._fields)
  for _,gr in groupby(x.itertuples(index=False,name=None),key=lambda row:row[0]):
   b=path([Entry(*r[1:])for r in gr])
   if b is not None and b['kind']=='job':allpaths.append(b)
 data=pd.DataFrame(allpaths)
 e=read('institutions',['i','cc','kind','rprimary','family','lon','lat'])
 for j in '01':
  ids=data['j'+j].values
  assert (e.cc.values[ids]==data.orig).all()
  data['p'+j]=e.rprimary.values[ids]
  data['kind'+j]=e.kind.values[ids]
 data=data[(data.kind0=='education')&(data.kind1=='education')].reset_index(drop=True)
 assert len(data)==1547
 assert (data.p0>0).all() and (data.p1>0).all()
 assert (data.j0==data.j1).sum()==614
 data.to_parquet(R/'private/other_jobs.pq',index=False)
 printlog('restored job history set',len(data))
def compare():
 t=pd.read_parquet(R/'private/other_jobs.pq')
 u=load()
 entries=pub.institutions(u)
 kind=read('institutions',['i','kind'])
 ok=entries.merge(kind,on='i',how='left').assign(edu=lambda a:a.kind=='education').groupby('a').edu.min()
 oa=u[u.a.isin(ok[ok].index)].copy()
 printlog('both education only',len(oa))
 pair=t[(t.loc0>0)&(t.loc1>0)].copy()
 ptext=pair.assign(p0=pair.loc0,p1=pair.loc1)
 h=t[t.bothid]
 prep=[]
 for key,m in [('all',t),('identifier_pair',h),('has_client',t[t.anyclient]),('text_pair',pair)]:
  if not len(m):continue
  k=(m.loc0>0)&(m.loc1>0)
  prep.append(dict(subset=key,n=len(m),countries=m.orig.nunique(),D=int(m.p0.ne(m.p1).sum()),text_pair=int(k.sum()),both_agree=int(((m.p0==m.loc0)&(m.p1==m.loc1)).sum()),same_D=int(((m.loc0.eq(m.loc1)==m.p0.eq(m.p1))&k).sum()),identified=int(m.bothid.sum()),n_client=int(m.anyclient.sum())))
 save26(prep,'job_coverage')
 cells=[];flows=[]
 for key,w in [('jobs',t),('both_id',h),('at_least_one_client',t[t.anyclient]),('jobs_in_text_pair',pair),('text',ptext),('OA_education',oa),('OA_all',u)]:
  if len(w)<20:continue
  z=pairframe(w)
  if z.orig.nunique()<6:continue
  cells.append(paired(w,key));flows.append(flow26(w,key))
  if key=='jobs':
   cells.append(paired(w,key+'_min10',minn=10));cells.append(paired(w,key+'_equal',equal=True))
   save26(z,'job_cells')
   sel=hubkey(w,'p0');ter=hubkey(w,'p1')
   printlog('unresolved hub regions',np.sum(~np.isfinite(sel)),np.sum(~np.isfinite(ter)))
   cells.append(paired(w[~w.orig.isin(['IN','JP','KR'])],key+'_without_three'))
 # Compare the two settings exactly in the intersection of origin/period strata,
 # assigning each stratum its ORCID count. Never pool the samples.
 s=pairframe(t)
 for tag,x in [('education',oa),('all',u)]:
  a=pairframe(x);p=s.merge(a,on=CP,validate='1:1',suffixes=['_job','_oa'])
  for src in ['job','oa']:
   w=p.n_job
   cells.append(dict(tag=tag+'_standardized_'+src,n=int(p['n_'+src].sum()),cells=len(p),C0=100*np.average(p['pre_'+src],weights=w),C1=100*np.average(p['post_'+src],weights=w),**avg(p.orig,p['change_'+src],w)))
  cells.append(dict(tag=tag+'_job_minus_oa',cells=len(p),**avg(p.orig,p.change_job-p.change_oa,p.n_job)))
 z=save26(cells,'job_concentration');f=save26(flows,'job_flows')
 print(z[['tag','n','clusters','cells','C0','C1','value','lo','hi','p']].round(4).to_string(index=False))
 print(f[['tag','n','D','D_U','UH','HU','g0','g1','value','lo','hi']].round(4).to_string(index=False))
if __name__=='__main__':
 if not (R/'private/other_jobs.pq').exists():extract()
 compare()
