"""Geographical definitions for the same assignment law. Hub status is always
evaluated for the origin administrative region. Merged areas, radii and threshold
tests do not define independent validation of a relocation or an employer.
"""
from stats24 import *
import geopandas as gp,pycountry
def polygons():
 file=next(top.glob('GHS_FUA*.zip'))
 md=json.loads((top/'fua.json').read_text())
 sha=hashlib.sha256(file.read_bytes()).hexdigest()
 assert sha==md['sha256']=='d54de59b82b8c4d64a710f90ccd554975a3be92233f14115ac154094c3549979'
 a=gp.read_file('/vsizip/'+str(file.resolve())+'/'+file.stem+'.gpkg',engine='pyogrio',columns=['eFUA_ID','Cntry_ISO'])
 g=read('institutions',['i','cc','lon','lat'])
 v=gp.GeoDataFrame(g[['cc']],geometry=gp.points_from_xy(g.lon,g.lat,crs=4326)).to_crs(a.crs)
 a.loc[~a.geometry.is_valid,'geometry']=a.loc[~a.geometry.is_valid,'geometry'].make_valid()
 assert a.geometry.is_valid.all()and a.eFUA_ID.is_unique
 u=gp.sjoin(v,a,how='left',predicate='within')
 assert u.index.is_unique and np.array_equal(u.index,g.index)
 flag=u.Cntry_ISO.eq(u.cc.map({q.alpha_2:q.alpha_3 for q in pycountry.countries}))
 code=u.eFUA_ID.where(flag,0).astype(int)
 test=profile_root/'private/fua.npy'
 prior=None
 if test.exists():prior=bool(np.array_equal(code,np.load(test)))
 printlog('fua codes',flag.sum(),len(u),prior)
 tojson('fua_map_check',dict(**md,mapped=int(flag.sum()),total=len(flag),areas=len(a),same_as_previous=prior))
 return pd.Series(code.to_numpy(),index=g.i)
def where(a,labels):
 t=a.affil.copy();t['area']=t.i.map(labels).fillna(0).astype(int)
 def part(k):
  tab=t[t[k]].groupby('a').area.agg(['min','max'])
  m=tab['min'].where(tab['min']==tab['max'],0)
  return a.d.a.map(m).fillna(0).to_numpy()
 return part('old'),part('new')
def distances(a,ix):
 l=[a.origin[k]for k in ix];r=[a.dest[k]for k in ix]
 assert all(len(x)>0 for x in l+r)
 off=lambda z:np.cumsum([0]+[len(x)for x in z])[:-1]
 x=cdist(np.concatenate(l),np.concatenate(r))
 d=np.minimum.reduceat(np.minimum.reduceat(x,off(l)),off(r),axis=1)
 return 2*pub.EARTH*np.arcsin(np.minimum(1,d/(2*pub.EARTH)))/1000.
def run(a,tag,rule,geo,before,after):
 d=a.d;tar=tag.startswith('hub')
 free=~d[rule].to_numpy()
 if not tar:free&=~d.linked.to_numpy()
 eligible=(before>0)&(after>0)if geo=='fua' else np.ones(len(d),bool)
 keys=KD if tar else K
 def blank():
  z=pd.DataFrame(dict(keep=False,free=free,obs=0.,exp=0.,switch=False,variable=False,chain=0.0),index=d.index)
  if tar:z['keep']=eligible
  return z
 out={}
 for name,s in d[free&eligible].groupby(keys):
  ix=s.index.to_numpy()
  if len(s)<2 and not tar:continue
  pair=a.pair(ix,rule)
  ok=a.allowed(pair,'preserve' if tar else 'bar',True)
  sw=45000 if rule=='identifier'and geo=='all' else 18000
  if a.pool=='second' and geo=='all':sw=4500
  r=solve(ok,pair[4],fingerprint(9034 if a.pool=='main'else 341,name,rule),sw)
  p=r['p'];feas=r['feasible'];u=pair[4]
  tests={'admin':u}
  if geo=='fua':tests['fua']=(before[ix,None]==after[ix][None,:])
  else:
   km=distances(a,ix)
   tests['same_coords']=km<=.001
   tests['admin_far']=u&(km>.001)
   tests['admin_same_coords']=u&(km<=.001)
   for dist in (10,25,50,100):
    tests['km'+str(dist)]=(km<=dist)
   tests['km50_far']=(km<=50)&(km>.001)
  for k,v in tests.items():
   if k not in out:out[k]=blank()
   z=out[k]
   for col,w in dict(keep=True,obs=np.diag(v).astype(float),exp=(p*v).sum(1),switch=(feas&v).any(1)&(feas&~v).any(1),chain=(r['chain']*v).sum(1)).items():z[col].values[ix]=w
 for k,z in out.items():
  z['diff']=z.obs-z.exp
  assert np.max(abs(z.loc[~z.switch,'diff'].values))<1e-6
 if 'admin_far' in out:
  assert np.allclose(out['admin']['diff'],out['admin_far']['diff']+out['admin_same_coords']['diff'])
 if geo=='all' and rule=='identifier':
  x=optget(tag,a.pool);y=out['admin']
  assert (x.keep==y.keep).all() and np.allclose(x.exp[x.keep],y.exp[y.keep],atol=.0000001) and np.array_equal(x.obs[x.keep],y.obs[y.keep])
 data=[];p0=out['admin']
 for k,z in out.items():
  flag=dict(pool=a.pool,tag=tag,boundary=rule,sample=geo,metric=k,eligible=int(eligible.sum()))
  if tar:
   b=balance(d,inside=eligible)
   if (z.obs[b.index].sum()==0) or (z.loc[b.index[b.h0==0],'obs'].sum()==0):continue
   vals=hubstat(d,z,inside=eligible,plus=True)[0]
   if k!='admin':vals.update(pref(hubdiff(d,z,p0,inside=eligible),'vs_admin_'))
  else:
   w=z.keep
   if sum(z.loc[w,'obs'])==0:continue
   vals=dict(n=w.sum(),switch=z.switch.sum(),observed=100*z.obs[w].mean(),expected=100*z.exp[w].mean(),chain=100*z.chain[w].mean(),**stat(d.loc[w,'orig'],z.loc[w,'diff'],np.ones(w.sum()),100))
   if k!='admin':vals.update(pref(c1diff(d,z,p0),'vs_admin_'))
  data.append({**flag,**vals})
 printlog('geography',a.pool,tag,rule,geo,[(x['metric'],round(x['value'],3))for x in data])
 return data
def thresholds(a):
 d=a.d;pool=a.pool
 t=pd.read_parquet(WORK/'compact/active_authors.pq')
 cutoff=[]
 for j,start in enumerate((1998,2005,2012)):
  v=t[t.y.between(start-5,start-1)].groupby(['cc','rid'],as_index=False).authors.sum()
  v=v.sort_values(['authors','rid'],ascending=[False,True])
  v['rank']=v.groupby('cc').cumcount()+1;v['total']=v.groupby('cc').rid.transform('size');v['period']=j
  cutoff.append(v)
 tb=pd.concat(cutoff).set_index(['period','rid'])
 rr=tb.reindex(pd.MultiIndex.from_frame(d[['period','p0']]))
 assert not rr['rank'].isna().any()
 vals=[]
 for level in [.1,.15,.2,.25,.3,1/3,.4]:
  e=d.copy();e['h0']=(rr['rank']<=np.ceil(level*rr.total)).to_numpy().astype(int)
  if level==.2:assert np.array_equal(e.h0,d.h0)
  for tag in ['hub_initial','hub_joint','hub_joint_group','hub_joint_site']:
   z=optget(tag,pool)
   val=hubstat(e,z,plus=True)[0]
   vals.append(dict(pool=pool,top=level,tag=tag,**val))
 return vals
if __name__=='__main__':
 labs=polygons()
 v=[];h=[];cut=[]
 for pool in ['main','second']:
  a=Study(pool)
  before,after=where(a,labs)
  for rule in (['identifier','site']if pool=='main'else ['identifier']):
   for geo in (['all','fua'] if rule=='identifier'else['all']):
    v+=run(a,'joint',rule,geo,before,after);csvout(v,'spatial_local')
    h+=run(a,'hub_joint',rule,geo,before,after);csvout(h,'spatial_hub')
  cut+=thresholds(a);csvout(cut,'thresholds')
