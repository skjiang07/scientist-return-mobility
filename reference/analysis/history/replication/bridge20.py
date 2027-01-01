from timing20 import *
def bridge(q,r,keys=K0,nmc=17000):
 z=q.copy().reset_index(drop=True)
 vals=np.zeros((len(q),4),float);vals[:,2:]=np.nan
 for j,(k,x)in enumerate(z.groupby(keys)):
  s=np.equal.outer(x.p0.values,x.p1.values)
  o=codeset(x,x,r)
  vals[x.index,:2]=np.c_[o.mean(1),(s&~o).mean(1)]
  y=x[~x[r]]
  if len(y)<1:continue
  t=np.equal.outer(y.p0.values,y.p1.values)
  bar=codeset(y,y,r)
  p,kind=prob(bar,seed=82371+j,nmc=nmc)
  vals[y.index,2:]=np.c_[t.mean(1),np.sum(t*p,axis=1)]
 z[['old_exp','A_exp','free','masked']]=vals
 z['keep']=z.groupby(keys)[r].transform(lambda a:(~a).sum())>1
 z['A']=1.*(z.S&~z[r])
 z['old']=z[r].astype(float)
 z['new_exp']=z.masked.fillna(0)
 z['one']=1.
 out=[]
 for target,d,e in [('all',z,'A_exp'),('all_eligible',z[z.keep],'A_exp'),('conditional_to_all',z,'new_exp'),('eligible_cond_to_all',z[z.keep],'new_exp'),('nonO_unmasked',z[~z[r]&z.keep],'free'),('nonO_masked',z[~z[r]&z.keep],'masked')]:
  obs=100*d.A.mean();exp=100*d[e].mean()
  h=fit(100*(d.A-d[e]),d.one,d.orig)
  out.append(dict(scenario=target,keys=keys[-1],rule=r,n=len(d),observed=obs,expected=exp,**h))
 return z,out
def h_stats(x,keys,phase,r,e):
 b=balance(x,keys)
 cells=[]
 for k,z in b.groupby(keys):
  f=z.groupby('h0')[['A',e]].mean().to_numpy().ravel()
  cells.append([*k,z.weight.iloc[0],len(z),*f])
 d=pd.DataFrame(cells,columns=keys+['w','n','ao','ae','ho','he'])
 def values(a):
  p,q,t,s=a
  return np.array([100*p,100*q,100*t,100*s,100*(p-q),100*(t-s),100*(t-p),100*(s-q),100*(t-s-p+q),p/q,t/s,(t/s)/(p/q),((t/(1-t))/(s/(1-s)))/((p/(1-p))/(q/(1-q)))])
 names=['nonhub_observed','nonhub_expected','hub_observed','hub_expected','nonhub_excess','hub_excess','difference_observed','difference_expected','difference_excess','nonhub_oe','hub_oe','ratio_oe','ratio_or']
 u=d[['ao','ae','ho','he']].values;wt=d.w.to_numpy()
 agg=values(np.average(u,axis=0,weights=wt))
 cv=np.stack([values(np.average(u[d.orig!=h],axis=0,weights=wt[d.orig!=h])) for h in d.orig.unique()])
 se=np.std(cv,axis=0)*np.sqrt(len(cv)-1)
 half=stats.t.ppf(.975,len(cv)-1)*se
 out=[]
 for j,k in enumerate(names):
  h=wild(100*(d.ho-d.he-d.ao+d.ae),d.w,d.orig)if k=='difference_excess'else{}
  out.append(dict(rule=r,keys=keys[-1],scenario=phase,n=len(b),weight=wt.sum(),systems=len(cv),cells=len(d),metric=k,value=agg[j],lo=agg[j]-half[j],hi=agg[j]+half[j],min1=cv[:,j].min(),max1=cv[:,j].max(),**h))
 return out
def hub_departs():
 m=readp('movers');m=m[(m.p0>0)&(m.B<=2014)]
 d=pd.read_pickle(R/'geo_all.pkl')
 p=m.merge(d[['a','O','G','P','S','known','L','k','p1']],how='left',on='a')
 p['returned']=p.L.notna()
 p['placed']=p.known.eq(True)
 p['missing']=p.returned&~p.placed
 p['observed_S']=p.S.eq(True)
 p['observed_O']=p.O.eq(True)&p.placed
 p['observed_A']=p.observed_S&~p.observed_O
 p['observed_D']=p.placed&~p.observed_S
 p['all_return_O']=p.O.eq(True)
 p['unresolved_nonO']=p.missing&~p.all_return_O
 assert (1*p.returned==1*p.placed+1*p.missing).all()
 b=balance(p)
 out=[]
 for k in ['returned','placed','missing','observed_S','observed_O','observed_A','observed_D','all_return_O','unresolved_nonO']:
  t=b.groupby(KD+['h0'])[k].mean().unstack()*100
  w=b.groupby(KD).weight.first()
  lo,high=np.average(t,weights=w,axis=0)
  ww=wild(t[1]-t[0],w,t.index.get_level_values(0))
  out.append(dict(outcome=k,known_start=len(p),n=len(b),systems=b.orig.nunique(),nonhub=lo,hub=high,**ww))
 t=pd.DataFrame(out);table(t,'hub_departures')
 print(t.round(3).to_string(index=False),flush=True)
def calc():
 rows=[];h=[];q=frame()
 for r in 'OGP':
  for keys in [KD,K0]:
   z,out=bridge(q,r,keys)
   rows+=out
   free=z[~z[r]&z.keep]
   for lab,t,e in [('unconditional',z,'A_exp'),('nonO_to_all',z,'new_exp'),('nonO_only',free,'masked')]:
    b=h_stats(t,keys,lab,r,e);h+=b
    if lab=='nonO_to_all' or (r=='O'and lab=='nonO_only'):
     print(r,keys[-1],lab,np.round([v['value'] for v in b],2),flush=True)
   table(pd.DataFrame(h),'hub_scale_check')
   table(pd.DataFrame(rows),'ledger_bridge')
if __name__=='__main__':hub_departs();calc()
