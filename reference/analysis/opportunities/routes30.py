"""Descriptive accounting check. Hub-origin association on the principal comparable population, using nested definitions."""
from stats30 import *
def run(sample):
 d=pd.read_parquet(Path(os.environ['T'])/'private/ext'/('people_'+sample+'.pq'))
 res=[];tabs=[];detail=[]
 basic=['orig','period','dom']
 for basis in ['standard','field','band','all-unlinked']:
  key=basic if basis in ['standard','all-unlinked'] else basic+['number_band','size_band'] if basis=='band' else basic[:2]+['field']
  g=d.copy()
  if basis=='all-unlinked':g=g[~g.linked & ~g.identifier].copy()
  size=g.groupby(key+['h0']).a.transform('size')
  g['w']=np.minimum(1.,(g.groupby(key).a.transform('size')-size)/size)
  b=g[g.w>0].copy()
  b['A']=b.S-b.identifier.astype(int)
  b['A_no_prior']=b.S*(1-b.linked.astype(int))
  b['A_group']=b.S-b.group.astype(int);b['A_site']=b.S-b.site.astype(int)
  b['S_other']=b.S-b.A_no_prior
  b['one']=1
  q=b[['S','identifier','group','site','A','A_group','A_site','A_no_prior','S_other','one']].mul(b.w,axis=0).groupby([b.orig,b.h0]).sum()
  def turn(k):return q.xs(k,level=1)
  H=turn(1);U=turn(0)
  assert np.allclose(H.one,U.one)and np.allclose(H.A+H.identifier,H.S)and np.allclose(U.A+U.identifier,U.S)
  if basis=='standard' and sample=='main':assert len(b)==10258 and len(H)==24 and abs(H.one.sum()-2700)<1.e-9
  head=dict(pool=sample,basis=basis,people=len(b),arm_mass=H.one.sum())
  incl=['S','identifier','group','site','A','A_group','A_site','A_no_prior','S_other']if basis=='standard'else ['S','A','A_no_prior']
  for j in incl:
   if basis=='all-unlinked'and j!='S':continue
   hv,uv=100*H[j].sum()/H.one.sum(),100*U[j].sum()/U.one.sum()
   inf=inference(H.index,100*(H[j]-U[j]),H.one,False)
   st=pub.Stat(H.index,100*(H[j]-U[j]).to_numpy(),H.one.to_numpy());lo,hi=st.ci()
   res.append(dict(**head,outcome=j,H=hv,U=uv,lo=lo,hi=hi,**inf))
   if j in ('A','A_group','A_site','A_no_prior'):
    # A is the product of the same-place rate and the share without shared identifier given same place.
    h,u=H.sum(),U.sum()
    a,c=h.S/h.one,u.S/u.one
    k,m=h[j]/h.S,u[j]/u.S
    quantity=100*(a-c)*(k+m)/2;part=100*(a+c)*(k-m)/2
    assert abs(quantity+part-(hv-uv))<1.e-8
    tabs.append(dict(**head,outcome=j,H_rate=100*a,U_rate=100*c,H_composition=100*k,U_composition=100*m,diff=hv-uv,rate_term=quantity,composition_term=part))
   if basis=='standard':
    for country in H.index:
     mass=H.loc[country,'one']
     detail.append(dict(pool=sample,outcome=j,country=country,arm_n=mass,H=100*H.loc[country,j]/mass,U=100*U.loc[country,j]/mass))
 return res,tabs,detail
if __name__=='__main__':
 a,b=run('main'),run('second')
 for i,f in enumerate(['observed_routes','descriptive_identity','route_systems']):
  t=pd.DataFrame(a[i]+b[i])
  t.to_csv(R/'table'/(f+'.csv'),index=False,float_format='%.12g')
  if i==0:print(t[(t.pool=='main')&(t.basis=='standard')][['outcome','H','U','delta','lo','hi','wild_p']].round(5).to_string(index=False))
