"""Same link restriction, alternative definitions, time windows and exchange supports.
Exact/long draws, consistent with the other estimates in the revised paper."""
from stats24 import *
R=Path(os.environ['R26'])
def extend():
 records=[]
 for pool in ['main','second']:
  a=Study(pool)
  for tag,opts in [('joint',{}),('site',dict(rule='site')),('deep',dict(sub='n5')),('exact',dict(metric='exact')),('deciles',dict(metric='decile')),('both_years',dict(sub='twice')),('supply',dict(scheme_id='Fb')),('host',dict(scheme_id='Fhost')),('nominal_year',dict(scheme_id='Fyear')),('omit_close',dict(nearest=50))]:
   par=dict(sweeps=45000,seed=9034,**opts)
   out=a.outcome('thorough_'+tag,**par)
   v=c1stat(a.d,out,extrainfo=True)
   if tag=='joint':
    u=pd.read_csv(R/'table/topic_verification.csv').query("pool==@pool and rule=='joint'").iloc[0]
    np.testing.assert_allclose(v['value'],u.value,atol=1.e-6)
   records.append(dict(pool=pool,tag=tag,**v))
 m=pd.DataFrame(records)
 print(m[['pool','tag','n','switch','observed','value','lo','hi','p']].round(4).to_string(index=False))
 m.to_csv(R/'table/topic_extensions.csv',encoding='utf-8-sig',float_format='%.12g',index=False)
if __name__=='__main__':extend()
