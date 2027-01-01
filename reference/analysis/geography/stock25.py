"""Annual attribution to a recorded stock. Each selected profile enters once, at L.
The no-record comparison and the home-region comparison have different meanings."""
from spread25 import *
def prepare():
 ac=pd.read_parquet(private('annual'))
 h=ranked(active5())
 units={k:v.set_index('r').n for k,v in ac.groupby(['orig','y'])}
 # Three hub definitions for the annual test: same initial year in every wave; common lag; contemporaneous.
 for pool in ['main','second']:
  d=load(pool);out=[];re=[]
  anchored={key:set(s.r[s.hub==1]) for key,s in h.groupby(CP)}
  for (country,yr),g in d.groupby(['orig','L']):
   v=units[country,yr]
   u=pd.concat([units[country,i]for i in range(yr-5,yr)]).groupby(level=0).sum()
   areas=np.unique(np.r_[v.index,u.index,g.p0.values,g.p1.values])
   def mass(t):return t.reindex(areas).fillna(0).to_numpy().astype(float)
   pre=mass(g.p0.value_counts());post=mass(g.p1.value_counts());lag=mass(u)
   obs=mass(v);other=obs-post;assert (other>=0).all()and (obs>=post).all()
   home=other+pre
   assert obs.sum()==home.sum()and np.allclose(post.sum(),len(g))
   def hubstatus(items):
    idx=np.lexsort((areas,-items))
    mask=np.zeros(len(areas),bool)
    mask[idx[:int(np.ceil(.2*np.sum(items>0)))]]=True
    return mask
   hubs=hubstatus(lag)
   sorted_lag=np.where(lag>0,lag,0)
   now=hubstatus(obs)
   # Use a fixed universe in the annual Gini. The HHI does not require a geographic ordering.
   aux=dict(orig=country,L=yr,n=len(g),departing_hubs=g.h0.sum(),returning_hubs=g.h1.sum(),active=obs.sum(),J=len(areas),
     original_in_lagH=pre@hubs,observed_in_lagH=post@hubs,active_in_lagH=obs@hubs)
   for key,x in [('observed',obs),('origin',home),('other',other)]:
    dd=distribution(x)
    dd['hubs']=x@hubs/x.sum()
    dd['nowhubs']=x@now/x.sum()
    dd['oldhubs']=x@np.isin(areas,list(anchored[country,0]))/x.sum()
    for m in ('hhi','distinct','gini','hubs','nowhubs','oldhubs','top'):
     aux[key+'_'+m]=dd[m]
   out.append(aux)
  r=pd.DataFrame(out)
  printlog(pool, 'active years, systems, returnees, matches',len(r),r.orig.nunique(),r.n.sum(),r.active.sum())
  csvout(r,'population_'+pool)
  for m in ('hhi','distinct','gini','hubs','nowhubs','oldhubs','top'):
   for ref in ['origin','other']:
    x=r['observed_'+m]-r[ref+'_'+m]
    for w in ['active','country','equalblock','n']:
     wt={'active':r.active,'country':r.active/r.groupby('orig').active.transform('sum'),'equalblock':np.ones(len(r)),'n':r.n}[w]
     a=avg(r.orig,x,wt,mul=10000,ci=(w in ['active','country']))
     re.append(dict(pool=pool,reference=ref,weight=w,metric=m,n=r.n.sum(),population=r.active.sum(),blocks=len(r),observed_pct=np.average(r['observed_'+m]*100,weights=wt),
                    comparator_pct=np.average(r[ref+'_'+m]*100,weights=wt),**a))
  csvout(re,'stock_tests_'+pool)
  print(pd.DataFrame(re).query("weight=='active' & metric in ('hhi','gini','hubs')")[['reference','metric','observed_pct','comparator_pct','value','lo','hi','p']].round(6).to_string(index=False))
if __name__=='__main__':prepare()
