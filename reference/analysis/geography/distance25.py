"""Geographic checks for domestic cross-region returns. No residence or travel distance inferred."""
from base25 import *
from spread25 import cells,agg
from flows25 import counts
from geo25 import polygons
def distance(d):
 inst=read('institutions',['i','lon','lat'])
 labels=polygons()
 x=pub.institutions(d).merge(inst,on='i',how='left')
 x['fua']=x.i.map(labels)
 x=x.drop_duplicates(['a','old','new','i'])
 k=x[['a','old','new','lat','lon','fua']]
 v=k[k.old].merge(k[k.new],on='a',suffixes=('0','1'))
 la=np.radians(v.lat0.astype(float));lb=np.radians(v.lat1.astype(float))
 w=np.sin((la-lb)/2.)**2+np.cos(la)*np.cos(lb)*np.sin(np.radians(v.lon0-v.lon1)/2.)**2
 v['km']=12742.0176*np.arcsin(np.sqrt(w.clip(0.,1.)))
 v['common']=(v.fua0==v.fua1)&(v.fua0>0)
 v['unmapped']=(v.fua0==0)|(v.fua1==0)
 t=v.groupby('a').agg(km=('km','min'),maxkm=('km','max'),num=('km','size'),finite=('km','count'),common=('common','max'),unmapped=('unmapped','max'))
 r=d.join(t,on='a');r['known']=r.num==r.finite
 r.loc[~r.known,'km']=np.nan
 return r
def main():
 h=ranked(active5())
 d=load()
 q=distance(d[d.D])
 ar=[]
 for path,g in q.groupby('path'):
  ar.append(dict(path=path,n=len(g),certain=g.known.sum(),median=g.km.median(),q1=g.km.quantile(.25),q3=g.km.quantile(.75),under50=g.km.lt(50).sum(),under100=g.km.lt(100).sum(),over500=g.km.ge(500).sum(),shared_urban=g.common.sum(),any_unknown_FUA=g.unmapped.sum()))
 print(csvout(ar,'distance').round(1).to_string(index=False))
 rows=[]
 # Keep short cross-boundary changes at origin. This retains the same initial population.
 # A separate diagnostic drops these cases from both endpoint distributions.
 cond=[(str(t)+'km',q.km>=t)for t in [0,25,50,100,250,500]]
 cond+=[('no_shared_city',~q.common),('mapped_distinct_cities',~q.common&~q.unmapped)]
 for name,ok in cond:
  ex=q[~ok].a
  for operation in ('freeze','omit'):
   if operation=='omit':v=d[~d.a.isin(ex)]
   else:
    v=d.copy()
    v.loc[v.a.isin(ex),'p1']=v.p0
   y=attach(v,h)
   co=cells(y,h,False)
   entry=dict(method=operation,criterion=name,removed=len(ex),**counts(y))
   k=y[y.D&y.h0.eq(0)]
   for label,r in [('C',agg(co)),('G',avg(y.orig,y.G)),('UD',avg(k.orig,k.h1))]:entry.update({label+'_'+m:t for m,t in r.items()})
   rows.append(entry)
 p=csvout(rows,'distance_tests')
 print(p[p.method=='freeze'][['criterion','removed','D','UH','HU','Uh_pct','G','C_value','C_lo','C_hi']].round(3).to_string(index=False))
 # Named destinations: report only pooled cells with ten or more records
 area=pd.read_csv(Path(os.environ['RETURN_GEOGRAPHY'])/'admin1CodesASCII.txt',sep='\t',header=None,quoting=3).set_index(0)[1].to_dict()
 ids=[]
 for (country,path),g in q.groupby(['orig','path']):
  for where,key in [('origin','p0'),('destination','p1')]:
   for rank,(r,v) in enumerate(g[key].value_counts().sort_index().sort_values(ascending=False,kind='stable').items()):
    if v<10:break
    tag=rc()[r]
    ids.append(dict(orig=country,path=path,side=where,rank=rank+1,id_region=tag,region=area.get(tag,tag),n=v,pool=len(g),percent=v/len(g)*100))
 out=csvout(ids,'destinations_10')
 print(out[(out['rank']<=2)&out.path.isin(['UH','HU'])&(out.side=='destination')&out.orig.isin(['IN','CN','JP','KR','US'])][['orig','path','region','n','pool']].to_string(index=False))
if __name__=='__main__':main()
