"""Select published aggregate statistics without changing values. C2.main.n is weight mass."""
from conf import *
def gather():
 out=[];s=H/'results'
 specs={
 'routes_and_excess':('route.O.main','route.A.main','route.D.main','obs.S.main','exp.S.main','excess.S.main','excess.O.main','excess.A.main','share.all.main'),
 'main_comparisons':('C1.main','C1.obs.main','C1.exp.main','C1.ratio.main','C2.main','C2.region','C2.institution','C3.main','C3.other.main','C3.hub.main','C3.ratio.main','C1.second','C3.second'),
 'number_of_institutions':('supply.C3.none.main','supply.C3.number.main','supply.C3.number_size.main','supply.C3.expected.main','supply.C3.beyond.main'),
 'earlier_links':('pretie.connected.main','pretie.not_connected.main','pretie.part.main'),
 'hub_comparisons':('hub.O.main','hub.S.main','hub.per100.A.main','hub.per100.O.main','hub.per100.S.main'),
 'coauthors':('co.after5.O-A','co.after5.A-D','co.after5_clean.A-D','co.change.O-A'),
 'orcid_job_histories':('orcid.O','orcid.q'),
 }
 keys=['id','rule','n','events','value','lo','hi','p','unit','systems']
 for name,ids in specs.items():
  t=pd.read_csv(s/(name+'.csv'),keep_default_na=False,dtype=str)
  z=t[t.id.isin(ids)&t.rule.isin(['identifier','group','site'])].copy()
  assert set(z.id)==set(ids)
  z.insert(0,'table',name);out.append(z[['table',*keys]])
 x=pd.concat(out);assert x.duplicated(['table','id','rule']).sum()==0
 x.to_csv(Z/'published_selected.csv',index=False)
 print('Selected published rows',len(x))
if __name__=='__main__':gather()
