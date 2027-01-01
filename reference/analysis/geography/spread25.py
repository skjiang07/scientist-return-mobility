"""Paired concentration of the same returnees across domestic areas."""
from base25 import *
def distribution(y):
 # all measures use common support, including locations with zero returnees
 y=np.asarray(y,float);N=y.sum();p=y/N; hhi=p@p
 return dict(hhi=hhi,distinct=((y-1)@p)/(N-1)if N>1 else np.nan,
   eff_regions=1/hhi,entropy=-(p[p>0]*np.log(p[p>0])).sum(),
   gini=((np.arange(len(y))*2-len(y)+1)@np.sort(p))/len(y),
   top=p.max(),occupied=(p>0).sum())
measures=['distinct','hhi','gini','top','entropy','eff_regions','occupied','emd']
def changes(g,b,full=True):
 # use same set of country-period regions including 0s and add unranked terminals if present
 area=np.unique(np.r_[g.p0.to_numpy(),g.p1.to_numpy(),b.r.values])
 n=len(g); u,v=[np.bincount(np.searchsorted(area,x),minlength=len(area)).astype(float)for x in [g.p0,g.p1]]
 z=dict(orig=g.orig.iloc[0],period=g.period.iloc[0],n=n,J=len(area),n_D=int((g.p0!=g.p1).sum()),net=int(g.G.sum()),H_change=g.G.mean())
 z['l1']=.5*abs(v-u).sum()/n
 z['eff']=z['l1']*n/z['n_D'] if z['n_D'] else np.nan
 x,y=distribution(u),distribution(v)
 for k in x:
  z[k+'_pre']=x[k];z[k+'_post']=y[k];z[k]=y[k]-x[k]
 if n>1 and full:
  # exact accounting decomposition. Sum of changes in squared shares by flow direction.
  s=pd.Series((u+v)/(n-1),index=area)
  gain=g.p1.map(s)-g.p0.map(s)
  assert abs(gain.mean()-z['distinct'])<1e-11
  for p in ['UU','UH','HU','HH']:
   z['part_'+p]=gain[g.path.eq(p)].sum()/n
  z['U_only']=distribution(np.bincount(np.searchsorted(area,np.where(g.h0==0,g.p1,g.p0)),minlength=len(area)))['distinct']-x['distinct']
  z['H_only']=distribution(np.bincount(np.searchsorted(area,np.where(g.h0==1,g.p1,g.p0)),minlength=len(area)))['distinct']-x['distinct']
  z['U_attr']=(z['U_only']+z['distinct']-z['H_only'])*.5
  z['H_attr']=z['distinct']-z['U_attr']
 return z
def cells(d,hub,full=True):
 loc={k:v for k,v in hub.groupby(CP)}
 return pd.DataFrame([changes(g,loc[key],full=full)for key,g in d.groupby(CP)])
def agg(c,metric='distinct',weight='n',ci=True):
 t=c[c.n>1].dropna(subset=[metric]);n=len(t)
 w=t.n.astype(float)
 if weight=='pair':w=w*(w-1)
 if weight=='country':w=w/t.groupby('orig').n.transform('sum')
 if weight=='equalcell':w=np.ones(len(t))
 mul=1 if metric in ['eff_regions','entropy','occupied']else 100
 a=dict(metric=metric,weight=weight,n_obs=t.n.sum(),blocks=n,**avg(t.orig,t[metric],w,mul,ci))
 if (metric+'_pre')in t:
  a.update(before=mul*np.average(t[metric+'_pre'],weights=w),after=mul*np.average(t[metric+'_post'],weights=w))
 return a
def summary():
 wt=[];allc=[];s=[];de=[];dims=[];h=ranked(active5())
 for pool in ['main','second','five_years']:
  d=load(pool)
  for scope,t in [('all',d),('D',d[d.D]),('H',d[d.h0==1]),('U',d[d.h0==0])]:
   c=cells(t,h)
   c['pool']=pool;c['scope']=scope
   allc.append(c)
   if pool=='main'and scope=='all':
    for gp in ['orig','period']:
     for j,sub in c.groupby(gp):
      a=dict(by=gp,level=j,n=sub.n.sum(),n_D=sub.n_D.sum(),net=sub.net.sum())
      for stat in ['H_change','distinct','gini','eff_regions','l1','entropy']:
       r=agg(sub,stat,ci=gp!='orig')
       for k in ('before','after','value','lo','hi','p'):
        if k in r:a[stat+'_'+k]=r[k]
      dims.append(a)
   metrics=['distinct','gini','eff_regions','entropy','hhi','top','occupied','l1']
   if scope=='all' and pool=='main':metrics+=['part_'+x for x in ('UU','UH','HU','HH')]+['U_only','H_only','U_attr','H_attr']
   for metric in metrics:
    for w in (['n','pair','country','equalcell'] if metric=='distinct'else ['n']):
     wt.append(dict(pool=pool,scope=scope,**agg(c,metric,w)))
   assert c.n.sum()==len(t)
  c=allc[-4]
  for orig in [None]+sorted(d.orig.unique()):
   sub=d if orig is None else d[d.orig==orig]
   r0=np.select([sub['rank0'].eq(1),sub.h0==1,sub['rank0']<=np.ceil(sub.J*.4)],['first','other_hub','next'],default='rest')
   r1=np.select([sub['rank1'].eq(1),sub.h1==1,sub['rank1']<=np.ceil(sub.J*.4)],['first','other_hub','next'],default='rest')
   for rank in ['first','other_hub','next','rest']:
    a=(r0==rank);b=(r1==rank)
    res=avg(sub.orig,b*1.-a) if orig is None else {}
    s.append(dict(pool=pool,orig=orig or 'ALL',tier=rank,n=len(sub),before=a.sum(),after=b.sum(),net=int(b.sum())-int(a.sum()),pre_share=100*a.mean(),post_share=100*b.mean(),outflow=(a&~b).sum(),inflow=(~a&b).sum(),**res))
    if orig is None:
     for j in ['first','other_hub','next','rest']:
      ok=a&(r1==j)
      de.append(dict(pool=pool,former=rank,returned=j,n=ok.sum(),D=(sub.D&ok).sum()))
   assert sub['rank0'].notna().all()and sub['rank1'].notna().all()
  if pool=='main':
   printlog(pool,agg(c),agg(c,'gini'),agg(c,'eff_regions'))
 csvout(wt,'concentration');csvout(pd.concat(allc,ignore_index=True),'concentration_blocks');csvout(dims,'concentration_groups')
 csvout(s,'tiers');csvout(de,'tier_flows')
if __name__=='__main__':summary()
