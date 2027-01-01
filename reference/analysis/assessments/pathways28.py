"""Scope-only stress tests from the local snapshot. No individual data written."""
from project27 import c,make,CA,R as PRIOR,built
from controls28 import save
from pathlib import Path
import os,sys
import numpy as np,pandas as pd
from routes_and_excess import expected
from main_comparisons import change_with_time
R=Path(os.environ['R'])
def cohort():
 d0,review,_=make()
 d=d0.drop(columns=['w','stratum']).copy()
 d['late']=d.k.ge(6).astype(int)
 x=c.institutions(d);d['route0']=d.route
 iy=pd.read_parquet(c.people('institution_years'),columns=['a','i','y'])
 repeat=iy[['a','i','y']].merge(d[['a','L']]).query('y == L-1').merge(x[x.new][['a','i']])
 d['twice']=d.a.isin(repeat.a)
 d['shape']=np.select([(d.nold==1)&(d.nnew==1),(d.nold==2)&(d.nnew==1)],['one-one','two-one'],default='other-multiple')
 return d,x,review
def modal(d,x):
 # Count unique retained publication works, not rows. Do not count a work twice for one institution.
 p=pd.read_parquet(CA.parent/'key_years.pq',columns=['a','wid','when','inst'])
 p=p[p.a.isin(d.a)&p.when.isin(['old','L'])].copy()
 p=p.explode('inst').dropna(subset=['inst']).rename(columns={'inst':'i'})
 p['i']=p.i.astype('int64')
 p['old']=p.when.eq('old')
 p=p.merge(x[['a','i','old']].drop_duplicates(),on=['a','i','old'])
 ct=p.groupby(['a','old','i'],as_index=False).wid.nunique()
 cnt=ct.groupby(['a','old']).wid.transform('max')
 t=ct[cnt==ct.wid].copy()
 t=t[t.groupby(['a','old']).i.transform('size')==1]
 u=t.pivot(index='a',columns='old',values='i').dropna()
 mask=d.a.isin(u.index)
 alt=x.merge(t[['a','old','i']],on=['a','i','old'])
 assert set(d[mask].a)==set(alt.loc[alt.old,'a'])&set(alt.loc[alt.new,'a'])
 return mask,alt
def many(d,x):
 full=np.ones(len(d),bool)
 m,a=modal(d,x)
 oldlast=x.merge(d[['a','lastA']],on='a')
 oldlast=oldlast.loc[~oldlast.old | oldlast.y.eq(oldlast.lastA)].drop(columns='lastA')
 before=d.a.isin(oldlast.loc[oldlast.old,'a'])
 out=[('full',full,x),('one-one',d['shape'].eq('one-one'),x),('omit-two-one',~d['shape'].eq('two-one'),x),('repeat',d.twice,x),('one-one-repeat',d.twice&d['shape'].eq('one-one'),x),('last-origin-year',before,oldlast),('unique-modal',m,a)]
 return out
def summary(s):
 lo,hi=s.ci()
 return dict(value=s.theta,lo=lo,hi=hi,p=s.p(),G=s.G)
def check_geo(z):
 rows=[]
 def pp(v):
  n=len(v); u=v.value_counts();return (u*(u-1)).sum()/(n*(n-1))
 for (iso,p),b in z.groupby(['orig','period'],sort=True):
  if len(b)<2:continue
  rows.append((iso,p,len(b),pp(b.p0),pp(b.p1)))
 a=pd.DataFrame(rows,columns=['orig','period','n','before','after'])
 d=100*a.n.to_numpy(); pre=(a.before*d).sum()/a.n.sum();post=(a.after*d).sum()/a.n.sum()
 return int(a.n.sum()),pre,post,c.Stat(a.orig,d*(a.after-a.before),a.n)
def run():
 d,x,review=cohort()
 values=[];updates=[]
 modes=many(d,x)
 def add(k,st,n,extra=None):
  values.append(dict(definition=name,pool=len(z),rule=rule,contrast=k,n=int(n),**summary(st),**(extra or {})))
 for name,mask,t in modes:
  z=d.loc[mask].copy().reset_index(drop=True)
  xx=t[t.a.isin(z.a)]
  assert z.a.nunique()==len(z) and len(z)==xx.loc[xx.new,'a'].nunique()==xx.loc[xx.old,'a'].nunique()
  S=(z.p0==z.p1).to_numpy()
  for rule in (['identifier','group','site'] if name in ('full','one-one')else['identifier']):
   lk=c.Links(z,xx,rule)
   o=lk.O & S;A=S&~o;assert not (lk.O&~S).any()
   es,eo=expected(z,lk,['orig','period','dom'])
   Xs=S-es;Xo=o-eo
   add('institution_share',c.Stat(z.orig,100*Xo,Xs),len(z),dict(O=o.sum(),A=A.sum(),D=(~S).sum(),region_x=100*Xs.mean(),org_x=100*Xo.mean()))
   u,obs,e=c.regional_return(z,lk,['orig','period','field'])
   add('place_noO',c.Stat(z.orig[u],100*(obs[u]-e[u]),np.ones(int(u.sum()))),u.sum(),dict(obs=obs[u].mean()*100,ref=e[u].mean()*100))
   v,wt=change_with_time(z,lk)
   di=v['institution'][1].to_numpy()-v['institution'][0].to_numpy()
   dr=v['region'][1].to_numpy()-v['region'][0].to_numpy()
   add('time_difference',c.Stat(v.index.get_level_values(0),wt*(dr-di),wt),v['n'].sum().sum(),dict(cells=len(v),delta_org=wt@di/wt.sum(),delta_region=wt@dr/wt.sum()))
   est,level,b=c.hub_difference(z,A)
   add('hub_gap_ID',est,len(b),dict(Ahub=level[1],Aelse=level[0]))
   if rule=='identifier':
    n,pre,post,g=check_geo(z);add('concentration',g,n,dict(pre=pre,post=post))
    for arm in ['hub','other']:
     sel=z.arm.eq(arm);isO=z.route0.eq('O')
     updates.append(dict(definition=name,origin=arm,total=sel.sum(),initial_O=(sel&isO).sum(),O_to_A=(sel&isO&A).sum(),A_to_O=(sel&~isO&o).sum(),flagged_retained=(sel&isO&z.vote.eq(1)).sum(),flagged_to_A=(sel&isO&z.vote.eq(1)&A).sum()))
   print(name,rule,len(z),np.round([v0['value'] for v0 in values if v0['definition']==name and v0['rule']==rule],3),flush=True)
  save(values,'pathways')
  save(updates,'transitions')
 ztab=pd.DataFrame(values)
 for rule0 in ['identifier','group','site']:
  old=pd.read_csv(PRIOR.parent/'revise26/table/restricted_original_tests.csv')
  for contrast,lab in [('C1','place_noO'),('C2','time_difference'),('C3','hub_gap_ID')]:
   a=old.query("tag=='reference' and rule==@rule0 and measure==@contrast").iloc[0]
   b=ztab.query("definition=='full' and rule==@rule0 and contrast==@lab").iloc[0]
   np.testing.assert_allclose(a[['n','value','lo','hi','p']].astype(float),b[['n','value','lo','hi','p']].astype(float),rtol=1e-8,atol=1e-8)
 print('Baseline validation, 3 by 3 tests matched')
 print(pd.DataFrame(updates).query("definition in ('unique-modal','last-origin-year')").to_string(index=False))
if __name__=='__main__':run()
