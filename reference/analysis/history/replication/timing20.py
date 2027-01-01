from stress20 import *
from scipy.optimize import brentq
def wild(num,wt,lab,reps=99999,seed=126101):
 b=pd.DataFrame({'g':np.asarray(lab),'v':np.asarray(num)*np.asarray(wt),'m':np.asarray(wt)}).groupby('g').sum()
 a=np.array(b.v);f=np.array(b.m)/b.m.sum();a=a/b.m.sum()
 theta=a.sum()
 if len(a)<6:return dict(mid=theta,lower=np.nan,upper=np.nan,p=np.nan)
 # Sign flips, restricted null, refit weighted mean and studentize. Re-use the same signs when inverting.
 signs=np.random.default_rng(seed).choice(np.array([-1.,1.]),size=(reps,len(a)))
 va=signs@a;vf=signs@f;va2=signs@(a*f);vf2=signs@(f*f)
 def pval(null):
  z=va-null*vf
  denom2=np.sum((a-null*f)**2)-2*z*(va2-null*vf2)+z*z*np.sum(f**2)
  thr=(theta-null)**2/np.sum((a-theta*f)**2)
  return (1+np.sum(z*z>=thr*np.maximum(0,denom2)*(1-1.e-7)))/(1+reps)
 def point(s):
  hi=theta+s*4*np.linalg.norm(a-theta*f)
  for _ in range(8):
   if pval(hi)<.05:break
   hi=theta+2*(hi-theta)
  else:return np.nan
  return brentq(lambda u:pval(u)-.05,*sorted([theta,hi]),xtol=5e-6)
 return dict(mid=theta,lower=point(-1),upper=point(1),p=pval(0))
def cell_based(q,keys,r,bins,nmc=8000,start=334,derange=False):
 x=q.copy();x['bin']=bins
 rows=[]
 for j,(k,z) in enumerate(x.groupby(keys+['bin'],observed=True)):
  no=z[~z[r]];n=len(no);N=len(z)
  if n<2:continue
  s=np.equal.outer(z.p0.values,z.p1.values)
  o=codeset(z,z,r)
  assert np.array_equal(np.diag(o),z[r]) and not np.any(o&~s)
  barred=codeset(no,no,r)
  a=np.equal.outer(no.p0.values,no.p1.values)
  if derange:
   np.fill_diagonal(barred,True)
   idx=linear_sum_assignment(barred.astype(float))[1]
   if np.any(barred[np.arange(n),idx]):continue
   a,barred=a[:,idx],barred[:,idx]
  mat,method=prob(barred,start+j,nmc)
  ro=no.S.mean()*100;rg=(a*mat).sum()*100/n;ob=100*z[r].mean();og=100*o.mean()
  so=100*z.S.mean();sg=100*s.mean()
  if derange:og=(N*og-ob)/(N-1);sg=(N*sg-so)/(N-1)
  ex=ro-rg;oe=ob-og;ae=so-sg-oe;gap=ex-oe
  rows.append([*k,n,N,ro,rg,ex,ob,og,oe,so,sg,ae,gap,ae-oe,ex*n/N-oe,so-sg,method])
 return pd.DataFrame(rows,columns=keys+['bin','n','N','ro','rg','ex','ob','og','oe','so','sg','ae','gap','same_den','scaled','total','method'])
def compare(t,keys,r,lab,keep=None,do_wild=False):
 g=t.set_index(keys+['bin']).unstack().dropna()
 if keep is not None:g=g.loc[g.index.intersection(keep)]
 w=g.n.min(axis=1);w.index=w.index
 lv=g.index.get_level_values('orig')
 bins=sorted(t.bin.unique());rows=[]
 for i,j in combinations(bins,2):
  for y in ['gap','oe','ex','ae','same_den','scaled','total','ob','ro','og','rg']:
   delta=g[y,j]-g[y,i]
   q=fit(delta,w,lv)
   fast=wild(delta,w,lv)if do_wild and y in ['gap','oe','ex','same_den','ae'] else {}
   rows.append(dict(scenario=lab,rule=r,early=i,later=j,metric=y,cells=len(g),N=g.N.sum().sum(),n=g.n.sum().sum(),n_early=g.N[i].sum(),n_later=g.N[j].sum(),weight=w.sum(),first=np.average(g[y,i],weights=w),last=np.average(g[y,j],weights=w),**q,**fast))
  print(lab,r,len(g),int(g.N.sum().sum()),i,j,*[round(float(v['est']),2) for v in rows[-11:-5]],flush=True)
 return pd.DataFrame(rows)
def run():
 q=frame();qs=pd.read_pickle(R/'geo_all.pkl').query('known==True')
 acc=[]
 for r in 'OGP':
  # Exact early vs later as in manuscript, leave one's assigned destination out of the null in the second run.
  for z,name,keys in [(q,'main',K0),(q,'domain',KD),(qs[qs.cfany==0],'no_prior_country',K0)]:
   if name=='main':
    for spec,v in [('with_self',False),('without_self',True)]:
     t=cell_based(z,keys,r,z.late,nmc=18000,start=4031,derange=v)
     if not v:base=t
     else:
      keep=t.set_index(keys+['bin']).unstack().dropna().index
      acc.append(compare(base,keys,r,'paired_with_self',keep=keep,do_wild=True))
     acc.append(compare(t,keys,r,spec,do_wild=True))
   bins=np.select([z.k<=3,z.k<=5],[0,1],default=2)
   t=cell_based(z,keys,r,bins,nmc=18000,start=32811)
   t.to_csv(R/f'3bins_{r}_{name}.csv',index=False)
   acc.append(compare(t,keys,r,'three_'+name,do_wild=True))
   if name=='main':
    xx=z[z.k>=4].copy()
    x=cell_based(xx,keys,r,xx.late,nmc=18000,start=5532)
    acc.append(compare(x,keys,r,'4to5_6to10',do_wild=True))
    # Count/estimate all windows on exactly the three-bin eligible cells, including original pooled contrast.
    keep=t.set_index(keys+['bin']).unstack().dropna().index
    acc.append(compare(base,keys,r,'base_on_three_cells',keep=keep,do_wild=True))
    acc.append(compare(x,keys,r,'late_on_three_cells',keep=keep,do_wild=True))
   table(pd.concat(acc),'C2_time_contrasts')
if __name__=='__main__':run()
