"""Compare the directly observed hub gap to two excess gaps with country-paired inference.
Only the support in Supplementary Table 53 is used. No individual is exported."""
from stats30 import *
def contrast(pool):
 cells=pd.read_csv(R/'private'/('cells_'+pool+'.csv'))
 d=pd.read_parquet(R/'private'/('exposure_'+('second' if pool=='second'else 'main')+'.pq'))
 d=d[(~d.linked)&(~d.identifier)&(d.logpapers>0)]
 if pool=='one-one':d=d[d.oneone]
 keys=['orig','period','field','h0'];fine=keys+['number_band','size_band']
 d=d[d.groupby(fine).a.transform('size')>=2]
 check=d.groupby(keys,sort=True).agg(n=('a','size'),obs=('S','sum'),domain=('dom','first'),nd=('dom','nunique')).reset_index()
 for i,j in zip(['orig','period','h0','n','obs'],['country','period','hub','n','obs']):
  assert (check[i]==cells[j]).all(),(i,j)
 assert check.nd.max()==1
 x=cells.copy();x['field']=check.field;x['domain']=check.domain
 prior=pd.read_csv(R/'table/standardised_cohort.csv')
 rows=[]
 for scope in ['field','domain']:
  k=['country','period',scope]
  counts=x.groupby(k+['hub']).n.sum().unstack().dropna()
  weights=counts.min(axis=1).rename('mass').reset_index()
  t=x.merge(weights,on=k)
  t['mul']=t.mass/t.groupby(k+['hub']).n.transform('sum')
  full=t['mul']*t.n
  arms=(t.hub==1);norm=weights.mass.sum()
  assert abs(full[arms].sum()-norm)<1e-7 and abs(full[~arms].sum()-norm)<1.e-7
  vals=[]
  for label,measure in [('obs',t.obs),('coarse',t.coarse),('real',t.real),('expected_hub',t.obs-t.coarse),('expected_supply',t.obs-t.real),('change',t.real-t.coarse)]:
   weighted=100*t['mul']*measure
   H,U=weighted[arms].sum()/norm,weighted[~arms].sum()/norm
   den=full.groupby(t.country).sum();numer=(weighted*(2*t.hub-1)*2).groupby(t.country).sum()
   q=inference(den.index,numer,den,full=den.size>=6)
   assert abs(q['delta']-H+U)<1.e-8
   if label in ['obs','coarse','real']:
    old=prior.query('pool==@pool and reps==1000 and groups==@scope and stat==@label').iloc[0]
    np.testing.assert_allclose([H,U,q['delta'],q['wild_p']],[old.H,old.U,old.delta,old.wild_p],atol=1.e-7)
   rows.append(dict(pool=pool,groups=scope,stat=label,N=t.n.sum(),strata=len(weights),mass=norm,H=H,U=U,**q))
   vals.append(q['delta'])
  np.testing.assert_allclose([vals[3],vals[4],vals[5]],[vals[0]-vals[1],vals[0]-vals[2],vals[2]-vals[1]],atol=1.e-9)
 return rows
if __name__=='__main__':
 o=pd.DataFrame(contrast('main'))
 o.to_csv(R/'table/direct_gap.csv',index=False,float_format='%.12g')
 print(o[['groups','stat','N','H','U','delta','wild_lo','wild_hi','wild_p','exact_p']].round(4).to_string(index=False))
