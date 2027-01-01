"""Statistics on individuals or smaller-arm-balanced country x period x domain cells.
Cluster intervals for differences follow the archived manuscript code.
Ratio intervals jackknife the log of the ratio of aggregated multiples.
"""
from runs24 import *
import warnings
from functools import lru_cache
def optget(tag,pool='main'):
 path=WORK/'solutions'/(pool+'_'+tag+'_hi.pq')
 return get(tag+('_hi' if path.is_file() else ''),pool)
def pref(d,lead=''):return {lead+k:v for k,v in d.items()}
def stat(g,num,den,scale=1,wild=True,alpha=.05):
 g=np.asarray(g);b=pub.Stat(g,scale*np.asarray(num),np.asarray(den))
 out=dict(value=b.theta,G=b.G,Neff=b.effective())
 if b.G<3:return out
 if b.se()>1e-10:
  low,high,jp,mn,mx=b.jackknife()
  out.update(jlo=low,jhi=high,jp=jp,loo_min=mn,loo_max=mx)
  if wild and b.G>=6:
   lo,hi=b.ci(alpha=alpha)
   out.update(lo=lo,hi=hi,p=b.p())
 else:out.update(jlo=b.theta,jhi=b.theta)
 return out
def jk_ratio(Z):
 Z=np.asarray(Z,float)
 G=len(Z)-1
 if not np.isfinite(Z).all() or (Z<=1e-12).any() or len(Z)<4:return dict(rr=Z[0],estimable=False)
 se=np.sqrt(G-1)*np.log(Z[1:]).std()
 c=stats.t.ppf(.975,G-1)
 sl=np.log(Z[0]);p=2*stats.t.sf(abs(sl/se),G-1) if se else np.nan
 se2=Z[1:].std()*np.sqrt(G-1)
 return dict(rr=Z[0],rlo=np.exp(sl-c*se),rhi=np.exp(sl+c*se),rp=p,rjklo=Z[0]-c*se2,rjkhi=Z[0]+c*se2,rrmin=Z[1:].min(),rrmax=Z[1:].max(),estimable=True)
@lru_cache(maxsize=10)
def boots(g):
 return np.random.default_rng(777+g).multinomial(g,[1/g]*g,25000).astype(float)
def ratio_summ(z,bootstrap=False):
 # rows are additive weighted totals for a country, columns hub obs, other obs, hub expectation, other expectation, group mass
 z=np.asarray(z)
 g=len(z)
 totals=z.sum(0)
 t=np.vstack([totals,totals-z])
 with np.errstate(divide='ignore',invalid='ignore'):
  def ratio(y):
   return (y[:,0]*y[:,3])/(y[:,1]*y[:,2])
  r=ratio(t)
  rr=jk_ratio(r)
  if bootstrap and g>=4:
   br=ratio(boots(g)@z)
   rr['bootlo'],rr['boothi']=np.nanquantile(br,[.025,.975])
   rr['bootvalid']=np.isfinite(br).sum()
 return rr,r
def c1stat(d,t,subset=None,extrainfo=False,verbose=False):
 z=t.keep.to_numpy().copy()
 if subset is not None:z &=np.asarray(subset)
 q=t[z]
 dd=d[z];n=len(q)
 if n==0:return dict(n=0)
 a=q.obs.values;b=q.exp.values
 m=stat(dd.orig,100*(a-b),np.ones(n),wild=True)
 tbl=pd.DataFrame(dict(group=dd.orig,obs=a,ex=b,change=a-b,switch=q.switch,n=1)).groupby('group').sum()
 mt=np.array(tbl[['obs','ex']])
 with np.errstate(divide='ignore',invalid='ignore'):
  tt=np.vstack([mt.sum(0),mt.sum(0)-mt]);r=jk_ratio(tt[:,0]/tt[:,1])
 eps=1.e-7
 out=dict(n=n,cells=q.cell.nunique(),observed=100*a.mean(),expected=100*b.mean(),events=int(a.sum()),
          switch=q.switch.sum(),both_regions=q.variable.sum(),in_component=q.component.sum(),locked=q.locked.sum(),mobile_cells=q[q.variable].cell.nunique(),diagonal=q['diag'].mean(),pcan=100*q.switch.mean(),input_fit=100*q.fit.mean(),
          exp_fit=100*q.expfit.mean(),mc_difference=100*q.chain.mean(),min_local=q.minlocal.sum(),max_local=q.maxlocal.sum(),
          pos=int((tbl.change>eps).sum()),neg=int((tbl.change< -eps).sum()),flat=int((abs(tbl.change)<=eps).sum()),**m,**r)
 if extrainfo:
  for k in ['switch','variable','component']:
   v=q.loc[q[k]]
   if len(v):
    e=stat(d.orig.loc[v.index],100*v['diff'],np.ones(len(v)))
    out.update(pref(e,k+'_'))
  out['switch_n_hub']=int((q.switch&(dd.h0==1)).sum());out['switch_n_other']=q.switch.sum()-out['switch_n_hub']
  out['expected_nonhub']=q.exp[dd.h0==0].sum()
  out['mean_topics']=float(dd.ntop.mean())
  if not np.isnan(q.expco.sum()):
   out['coauthor_link']=100*dd.coauthor.mean()
   out['exp_coauthor']=100*q.expco.mean()
   out['prior_link']=100*dd.linked.mean()
   out['exp_link']=100*q.explt.mean()
  out['expected_cos']=q.expcos.mean();out['cos']=dd.cos.mean()
  if verbose:
   probs=boots(len(tbl))@tbl[['change','n']].values
   out['bootlo'],out['boothi']=np.nanquantile(100*probs[:,0]/probs[:,1],[.025,.975])
   mass=tbl.n/tbl.n.sum();out['heaviest']=float(mass.max())
   alt=stat(tbl.index,100*tbl.change/tbl.n,np.ones(len(tbl)))
   out.update(pref(alt,'equal_'))
 return out
def balance(d,keys=KD,inside=None):
 g=d.copy()
 if inside is not None:g=g[np.asarray(inside)].copy()
 g['stratum']=pd.MultiIndex.from_frame(g[keys]).factorize()[0]
 g['bygrp']=g.groupby(['stratum','h0']).a.transform('size')
 g['mass']=g.groupby('stratum').bygrp.transform('min')
 g=g[g.groupby('stratum').h0.transform('nunique')==2].copy()
 g['weight']=g.mass/g.bygrp
 assert abs(g.weight[g.h0==0].sum()-g.weight[g.h0==1].sum())<1e-7
 return g
def aggregates(d,z,keys=KD,inside=None):
 b=balance(d,keys,inside);t=z.loc[b.index]
 y=t.obs;e=t.exp;h=b.h0.astype(float)
 assert (h==1).any()and(h==0).any()
 w=b.weight
 v=pd.DataFrame(dict(orig=b.orig,ho=w*h*y,no=w*(1-h)*y,he=w*h*e,ne=w*(1-h)*e,mass=w*h,nh=h,nu=1-h,sh=h*t.switch,su=(1-h)*t.switch,fh=h*t.free,fu=(1-h)*t.free,wh=w*h*t.switch,wu=w*(1-h)*t.switch,sw=w*(2*h-1)*t.chain,inc=w*t.variable))
 return v.groupby('orig').sum(),b
def hubstat(d,z,keys=KD,inside=None,plus=False,allwild=True):
 c,b=aggregates(d,z,keys,inside)
 ho,no,he,ne,m=c.ho,c.no,c.he,c['ne'],c.mass
 delta=ho-no-he+ne
 h,n,hb,nb=np.array([ho.sum(),no.sum(),he.sum(),ne.sum()])*100/m.sum()
 aux=c[['ho','no','he','ne','mass']].values
 ratio,rr=ratio_summ(aux,plus)
 g=stat(c.index,delta,m,100,allwild)
 positive=(he>1e-8)&(ne>1e-8)
 epsilon=1e-7
 above=(delta>epsilon)
 rless=(ho*ne<no*he-1e-8)
 o=dict(n=len(b),hub=int(c.nh.sum()),other=int(c.nu.sum()),W=m.sum(),cells=b.stratum.nunique(),hubobs=h,nonobs=n,hubbase=hb,nonbase=nb,hx=h-hb,nx=n-nb,raw=h-n,expected=hb-nb,h_mult=h/hb,n_mult=n/nb,hub_switch=int(c.sh.sum()),other_switch=int(c.su.sum()),hub_free=int(c.fh.sum()),other_free=int(c.fu.sum()),hub_weighted_switch=100*c.wh.sum()/m.sum(),other_weighted_switch=100*c.wu.sum()/m.sum(),mc_difference=100*c.sw.sum()/m.sum(),positive_raw=((ho-no)>1e-8).sum(),both_pos=positive.sum(),pos_excess=(above & positive).sum(),smaller_mult=(rless & positive).sum(),both_direction=(above&rless&positive).sum(),**g,**ratio)
 assert abs(o['value']-(o['hx']-o['nx']))<1e-6
 if plus:
  for tag,dd in [('H',ho-he),('U',no-ne),('Xraw',ho-no),('Xexpected',he-ne)]:
   o.update(pref(stat(c.index,dd,m,100),tag+'_'))
  o.update(pref(stat(c.index,delta/m,np.ones(len(m)),100),'equal_'))
  eq=aux/m.values[:,None]
  o['equal_rr']=ratio_summ(eq)[0]['rr']
  bm=boots(len(c))@np.c_[delta,m]
  o['xbootlo'],o['xboothi']=np.quantile(100*bm[:,0]/bm[:,1],[.025,.975])
 return o,c,rr
def hubdiff(d,z1,z0,keys=KD,inside=None):
 teams=[aggregates(d,z,keys,inside)[0]for z in [z0,z1]]
 c0,c1=teams
 assert np.allclose(c0.mass,c1.mass)
 def x(c):return c.ho-c.no-c.he+c['ne']
 a=stat(c0.index,x(c1)-x(c0),c0.mass,100)
 r=[ratio_summ(c[['ho','no','he','ne','mass']].values)[1]for c in teams]
 return {**a,**jk_ratio(r[1]/r[0])}
def c1diff(d,q,q0,m=None):
 mask=q.keep&q0.keep
 if m is not None:mask &=m
 g=d.orig[mask];n=len(g)
 return dict(n=n,**stat(g,q.loc[mask,'diff']-q0.loc[mask,'diff'],np.ones(n),100))
