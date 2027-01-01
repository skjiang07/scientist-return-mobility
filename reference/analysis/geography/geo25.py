from base25 import *
from spread25 import cells,agg
from flows25 import counts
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
def func_areas(d):
 labels=polygons()
 x=pub.institutions(d)
 x['fua']=x.i.map(labels).fillna(0).astype(int)
 z=d.copy()
 for col,idx in [('old',0),('new',1)]:
  t=x[x[col]].groupby('a').fua.agg(['min','max'])
  z['p'+str(idx)]=z.a.map(t['min'].where(t['min']==t['max'],0)).fillna(0).astype(int)
 z=z[(z.p0>0)&(z.p1>0)]
 ix=read('institutions',['i','cc']);ix['fua']=ix.i.map(labels)
 db=dbnew();db.register('ix',ix)
 c=db.sql(f"""with labelled as (
   select a,y,min(fua) as r,min(cc) as orig from read_parquet('{WORK}/compact/active/*.pq') join ix using(i)
   where y<=2011 group by a,y having min(fua)>0 and min(fua)=max(fua))
   select orig,r,y,count(*)as n from labelled group by all order by all""").df()
 db.close()
 status=ranked(active5(c));assert status.groupby('r').orig.nunique().max()==1
 t=attach(z,status)
 known=t[['rank0','rank1']].notna().all(axis=1)
 main=t[known&(t.J>=5)].reset_index(drop=True)
 g=d[d.a.isin(main.a)].reset_index(drop=True)
 printlog('urban',len(d),len(z),known.sum(),len(main),main.orig.nunique(),main.J.min())
 return main,status,g
def execute():
 d=load()
 h=ranked(active5())
 alt=[];tt=[];bycountry=[]
 def add(tag,z,h=h,con=True,run=True):
  z=z.reset_index(drop=True)
  c=counts(z)
  if run:
   ud=z[z.D&(z.h0==0)]
   for label,w,r in [('net',z,z.G),('UD',ud,ud.h1),('UD_prior',ud,ud.delta)]:
    for key,v in avg(w.orig,r).items():c[label+'_'+key]=v
  if con:
   group=cells(z,h,full=False)
   for stat in ['distinct','gini']:
    for k,v in agg(group,stat).items():
     if k!='metric':c[stat+'_'+k]=v
  c['tag']=tag
  alt.append(c)
  printlog(tag,len(z),round(c['Uh_pct'],2),round(c['G'],2),round(c.get('distinct_value',np.nan),2))
 a0=active5()
 for thr in [.05,.1,.15,.2,.25,.3,1/3,.4,.5]:
  stat=ranked(a0,thr=thr)
  x=attach(d,stat)
  lab='cut_'+str(round(thr*100))
  add(lab,x,stat,con=thr==.2)
  for cc,g in x.groupby('orig'):
   tt.append(dict(orig=cc,threshold=thr,**counts(g)))
 flag=set([f'cut_{x}'for x in [5,10,15,20,25,30,33,40,50]])
 q0=[x for x in alt if x['tag']in flag]
 for label in ['net_p','UD_prior_p']:
  for ix,adj in enumerate(holm([q[label]for q in q0])):
   q0[ix][label+'_holm9']=adj
 fixed=pd.concat([h[h.period==0].assign(period=j)for j in range(3)],ignore_index=True)
 add('fixed_1993_97',attach(d,fixed),fixed,False)
 va=np.load(NEW/'fields.npz')['external'][:,0]
 ex=act();ex.n=va[ex.r.values,ex.y.values-1993]
 aex=ranked(active5(ex))
 add('excluding_sample',attach(d,aex),aex,False)
 annual=pd.read_parquet(private('annual'))
 for v,w in [('B',5),('L',5),('L',1)]:
  z=pd.concat([annual[annual.y.between(yr-w,yr-1)].groupby(['orig','r'],as_index=False).n.sum().assign(**{v:yr})for yr in sorted(d[v].unique())])
  label=['orig',v];a=ranked(z,label)
  add('rolling_'+v+str(w),attach(d,a,label),a,False)
 for m in [['IN'],['IN','JP','KR'],['IN','JP','KR','CN'],['US','CN'],['US','CN','IN','JP','KR']]:
  add('without_'+'_'.join(m),d[~d.orig.isin(m)])
 for k,g in d.groupby('dom'):add('dom_'+str(k),g)
 for k,g in d.groupby('period'):add('period_'+str(k),g)
 for k,g in d.groupby('late'):add('late_'+str(k),g)
 r=pd.read_parquet(private('locall'))
 row=r.set_index('a')
 post=d.join(row[['post-1','post1','post2','post3','pre','earlier']],on='a')
 add('same_two_years',post[post['post-1']==post.p1])
 add('same_prior_and_next',post[(post['post-1']==post.p1)&(post.post1==post.p1)&(post.L<=2023)])
 for j in [1,2,3]:
  y=post['post'+str(j)]
  good=post.L.le(2024-j)&(y>0)&np.array([rc().get(r,'??')[:2]==c for r,c in zip(y,post.orig)])
  sub=post[good]
  add('same_sample_Lplus'+str(j),sub)
  add('at_Lplus'+str(j),attach(sub.assign(p1=y[good]),h))
  z=good & y.eq(post.p1)
  add('persistent_to_'+str(j),post[z])
 end=r[(r.pre>0)&(r.p1>0)]
 add('both_one_year',attach(end.assign(p0=end.pre),h))
 u=post[post['post-1']>0]
 add('earlier_endpoint',attach(u.assign(p1=u['post-1']),h))
 # HHI by functional urban areas, using the preceding urban distribution and
 # recomputing which urban areas qualify as hubs. Compare exactly the same people.
 metro,status,paired=func_areas(d)
 add('functional_areas',metro,status)
 add('admin_on_urban',paired,h)
 for tag,g in [('functional_areas',metro),('admin_on_urban',paired)]:
  for cc,k in g.groupby('orig'):bycountry.append(dict(geo=tag,orig=cc,**counts(k)))
 csvout(alt,'robustness');csvout(tt,'thresholds_by_country');csvout(bycountry,'urban_countries')
if __name__=='__main__':execute()
