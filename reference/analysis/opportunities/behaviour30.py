"""Limited exploratory association between measured pre-departure options and observed paths.
Within cell overlap is required in each specification. No evidence on vacancies or causality."""
from supply24 import *
R=Path(os.environ['R'])
def run():
 out=[]
 old=pd.read_parquet(private('known'))
 nold=old[old.own].groupby('a').family.nunique();nco=old[~old.own].groupby('a').family.nunique()
 prof=['logpapers','logtopics','logcareer','self_prior','co_prior','log_number','log_size','year']
 for pool in ['main','second']:
  d=pd.read_parquet(R/'private'/('exposure_'+pool+'.pq'))
  assert not d[['logpapers','logtopics','logcareer','firstH','log_number','log_size']].isna().any(axis=None)
  d['self_prior']=np.log1p(d.a.map(nold).fillna(0))
  d['co_prior']=np.log1p(d.a.map(nco).fillna(0))
  d['year']=d.firstH-2005
  d['local_unlinked']=(d.S==1)&(~d.linked)&(~d.identifier)
  assert (d.identifier<=d.linked).all() and (d.local_unlinked<=d.routeA).all()
  d['origin_hub']=d.h0
  d['h0']=d.same_topic_two.astype(int)
  for slice_name,keep in [('all',np.ones(len(d),bool)),('unlinked',~d.linked)]:
   for reference,mask in [('zero_or_one',keep),('one',keep&(d.at_least_one==1))]:
    for scale in ['field','dom']:
     b=balance(d,['orig','p0','period',scale],mask)
     assert b.groupby(['orig','p0','period',scale]).origin_hub.nunique().max()==1
     if b.orig.nunique()<6 or len(b)<60:continue
     h=b.h0==1; w=b.weight
     for y in (['local_unlinked','routeA','identifier','S'] if slice_name=='all' else ['local_unlinked']):
      r=b[y].astype(float)
      H=float(100*np.average(r[h],weights=w[h]));U=float(100*np.average(r[~h],weights=w[~h]))
      for spec,cols in [('balanced',[]),('adjusted',prof)]:
       q=model(b,r,cols,verify=(pool=='main' and y=='local_unlinked'and scale=='field' and reference=='zero_or_one'))
       if not cols:assert abs(H-U-q['value'])<1.e-6
       out.append(dict(pool=pool,sample=slice_name,reference=reference,scale=scale,outcome=y,specification=spec,raw_many=H,raw_fewer=U,n_ids=int(b.p0.nunique()),**q))
  printlog(pool,len(out),'tests complete')
 t=pd.DataFrame(out)
 t=t.rename(columns={'nh':'n_many'})
 for _,v in t.query("sample=='all'").groupby(['pool','reference','scale','specification']):
  x=v.set_index('outcome')
  assert len(x)==4 and abs(x.loc['S','value']-x.loc['routeA','value']-x.loc['identifier','value'])<1e-7
 t.to_csv(R/'table/return_associations.csv',index=False,float_format='%.12g')
 print(t.query("outcome=='local_unlinked' and specification=='adjusted'")[['pool','sample','reference','scale','n','G','value','lo','hi','p']].round(3).to_string(index=False))
if __name__=='__main__':run()
