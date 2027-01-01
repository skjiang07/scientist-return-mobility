"""Additional diagnostic contrasts on the already constructed country cells, no workbook inputs."""
from stats30 import *
def work(pool='main',rep=1000):
 baseline='original' if rep==1000 else 'another'
 modes=[baseline,'geometry','within']
 if rep!=1000 and pool!='main':return [],[]
 names=[R/'private'/('terms_'+pool+'_'+m+'_'+str(rep)+'.csv')for m in modes]
 if not all(f.exists()for f in names):return [],[]
 x=pd.read_csv(names[0],keep_default_na=False)
 for j,mo in enumerate(modes):
  z=pd.read_csv(names[j],keep_default_na=False)
  assert (z[['cell','n','obs','country','coarse','real','hub']]==x[['cell','n','obs','country','coarse','real','hub']]).all(axis=None)
  x[mo]=z.art
  x['eligible_'+mo]=z.eligible
  x['delta_'+mo]=x.real-z.art
 people=pd.read_parquet(R/'private'/('exposure_'+('second'if pool=='second'else'main')+'.pq'))
 d=people[(~people.identifier)&(~people.linked)&(people.logpapers>0)].copy()
 if pool=='one-one':d=d[d.oneone].copy()
 keys=['orig','period','field','h0'];sub=keys+['number_band','size_band']
 d=d[d.groupby(sub).a.transform('size')>1]
 b=d.groupby(keys,sort=True).agg(dn=('a','size'),seen=('S','sum'),dz=('dom','first'),dzu=('dom','nunique'),two=('same_topic_two','sum'),one=('at_least_one','sum')).reset_index()
 assert b.dzu.max()==1 and len(b)==len(x) and (b.dn==x.n).all() and (b.seen==x.obs).all()
 assert (b.orig==x.country).all() and (b.period==x.period).all() and (b.h0==x.hub).all()
 x['domain']=b.dz;x['field']=b.field;x['two']=b.two;x['one']=b.one
 rows=[];comp=[]
 for lab,l,r in [('coarse - ordinary','coarse',baseline),('coarse - real','coarse','real'),('geometry - ordinary','geometry',baseline),('within - ordinary','within',baseline),('within - geometry','within','geometry')]:
  aff=x.groupby('country',as_index=False).sum(numeric_only=True)
  q=inference(aff.country,100*(aff[l]-aff[r]),aff.n)
  rows.append(dict(pool=pool,reps=rep,contrast=lab,**q))
 for scope in ['field','domain']:
  k=['country','period',scope]
  refs=x.groupby(k+['hub']).n.sum().unstack().dropna().min(axis=1).rename('w')
  t=x.merge(refs.reset_index(),on=k,how='inner')
  t['aw']=t.w/t.groupby(k+['hub']).n.transform('sum')
  mass=t.n*t.aw
  assert np.allclose([mass[t.hub==0].sum(),mass[t.hub==1].sum()],refs.sum())
  for nm in ['obs','coarse','real',baseline,'geometry','within','delta_'+baseline,'delta_geometry','delta_within','one','two']:
   wt=100*t[nm]*t.aw
   H=wt[t.hub==1].sum()/refs.sum();U=wt[t.hub==0].sum()/refs.sum()
   a=pd.DataFrame(dict(origin=t.country,total=2*wt*(2*t.hub-1),mass=mass)).groupby('origin').sum()
   q=inference(a.index,a.total,a.mass,full=a.shape[0]>=6)
   assert np.isclose(H-U,q['delta'])
   comp.append(dict(pool=pool,reps=rep,groups=scope,stat=nm,N=t.n.sum(),Nh=t.n[t.hub==1].sum(),strata=len(refs),mass=refs.sum(),H=H,U=U,**q))
 return rows,comp
if __name__=='__main__':
 trip=[];hub=[]
 for pool in ['main','one-one','second']:
  for reps in [1000,1999]:
   q,r=work(pool,reps)
   trip+=q;hub+=r
 for obj,nam in [(trip,'reference_contrasts'),(hub,'standardised_cohort')]:
  df=pd.DataFrame(obj)
  df.to_csv(R/'table'/(nam+'.csv'),index=False,float_format='%.12g')
  print(df.query("pool=='main' & reps==1000")[[k for k in ['contrast','groups','stat','N','mass','countries','H','U','delta','wild_lo','wild_hi','wild_p']if k in df]].round(3).to_string(index=False))
