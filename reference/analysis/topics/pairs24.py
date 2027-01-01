"""Two-person conditional checks and conditional choice model.
Each permitted unordered pair supplies factual versus swapped allocations. All ML
coefficients are contrasts of sums within pairs. No row intercept. Estimates use
a country delete-one-cluster refit, never a count of pairs as independent n.
"""
from stats24 import *
from scipy.special import expit
from scipy.optimize import minimize
def data(a,rule='identifier',subset='no_link',bkey=K):
 d=a.d
 take=~d[rule]
 if subset=='no_link':take&=~d.linked
 status=subset=='keep_link'
 out=[]
 m=score_file(a.pool,'main')
 if a.pool=='main':
  sb=score_file('main','sub');assert np.array_equal(m['ii'],sb['ii'])and np.array_equal(m['jj'],sb['jj'])
 for cell,(key,v) in enumerate(d[take].groupby(bkey)):
  ix=v.index.to_numpy();n=len(ix)
  if n<2:continue
  o,lt,level,fit,loc,ids=a.pair(ix,rule)
  ok=~o
  if subset=='no_link':ok&=(lt==0)
  if status:ok&=(lt==lt.diagonal()[:,None])
  l,r=np.where(np.triu(ok&ok.T,1))
  if not len(l):continue
  shift=lambda x:(x[l,l].astype(float)-x[l,r])+(x[r,r].astype(float)-x[r,l])
  h=v.h0.to_numpy();gain=loc[l,l].astype(float)-loc[l,r];g2=loc[r,r].astype(float)-loc[r,l]
  row=pd.DataFrame(dict(one=ix[l],two=ix[r],country=key[0],period=key[1],domain=v.dom.iat[0],cell=cell,n=n,score=shift(fit),samebin=(level[l,l]==level[l,r])&(level[r,r]==level[r,l]),
       exact=np.isclose(fit[l,l],fit[l,r],atol=1e-7,rtol=1e-6)&np.isclose(fit[r,r],fit[r,l],atol=1e-7,rtol=1e-6),
       loc=gain+g2,hgain=gain*h[l]+g2*h[r],ngain=gain*(1-h[l])+g2*(1-h[r]),moves=(abs(gain)+abs(g2)),
       highboth=(v.papers.values[l]>=3)&(v.papers.values[r]>=3),bothactive=m['active'][ids[l,l]]*m['active'][ids[r,r]]*m['active'][ids[l,r]]*m['active'][ids[r,l]],
       sameyear=v.firstH.values[l]==v.firstH.values[r],
       mh1=v.h0.values[l],mh2=v.h0.values[r],zero=shift(fit<=0),full=shift(fit>=1),link=shift(lt>0),own=shift((lt&1)!=0),co=shift((lt&2)!=0),dual=shift(lt==3),fith=shift(fit*h[:,None]),maxdelta=np.maximum(abs(fit[l,l]-fit[l,r]),abs(fit[r,r]-fit[r,l]))))
  for p in ['weak','rich','cos','logvol','total','active']:
   vv=m[p][ids]
   row[p]=shift(vv)
   if p in ('cos','logvol','total'):row[p+'h']=shift(vv*h[:,None])
  if a.pool=='main':row['subfield']=shift(sb['score'][ids])
  out.append(row)
 return pd.concat(out,ignore_index=True)
def check(x,mode):
 t=x[(x['loc']!=0)&mode].copy()
 t['v']=t['loc']>0
 g=t.groupby('country').v.agg(['size','sum'])
 people=pd.unique(t[['one','two']].values.ravel())
 results=dict(pairs=len(t),people=len(people),wins=int(t.v.sum()),losses=int((~t.v).sum()),cells=t.cell.nunique(),countries=len(g),above50=int((g['sum']>.5*g['size']).sum()),observed_win=100*t.v.mean())
 if len(g)>2:
  results.update(stat(t.country,100*(t.v-.5),np.ones(len(t))))
  wg=1/(t.n-1)
  results.update(pref(stat(t.country,100*(t.v-.5)*wg,wg),'weighted_'))
 return results
def condreg(t,cols,weight='cell'):
 country,inv=np.unique(t.country.values,return_inverse=True);G=len(country)
 h=np.array(t[cols],float)
 ok=np.std(h,0)>1e-9
 assert np.all(ok),np.array(cols)[~ok]
 if weight=='cell':w=1/(t.n.values-1)
 elif weight=='full':w=np.ones(len(t))
 elif weight=='country':
  w=1./(t.n-1);w=(w/w.groupby(t.country).transform('sum')).values
 else:raise ValueError(weight)
 ss=np.sqrt((w[:,None]*h**2).sum(0)/w.sum());x=h/ss
 def fit(skip=-1,b0=None):
  z=w*(inv!=skip);z=z/z.sum()
  def obj(b):
   eta=x@b
   return z@np.logaddexp(0,-eta),-((z*expit(-eta))@x)
  r=minimize(obj,np.zeros(x.shape[1]) if b0 is None else b0,jac=True,method='BFGS',options={'gtol':2e-8,'maxiter':200})
  grad=np.abs(r.jac).max()
  assert grad<.00002,(grad,r.message)
  return r.x
 b=fit()
 coef=b/ss
 vary=np.array([fit(i,b)for i in range(G)])/ss
 diagnostic=dict(pairs=len(t),n_people=len(pd.unique(t[['one','two']].values.ravel())),informative=(t['loc']!=0).sum(),n_hub_impact=(t.hgain!=0).sum(),n_nonhub_impact=(t.ngain!=0).sum(),sources_h=t.loc[t.hgain.ne(0),'country'].nunique(),sources_u=t.loc[t.ngain.ne(0),'country'].nunique(),n_country=G,weight=weight)
 out=[]
 con={k:np.eye(len(cols))[j]for j,k in enumerate(cols)}
 if 'hgain'in cols:con['interaction']=con['hgain']-con['ngain']
 for k,vec in con.items():
  val=coef@vec;jack=vary@vec
  se=np.sqrt(G-1)*np.std(jack)
  half=se*stats.t.ppf(.975,G-1)
  out.append(dict(**diagnostic,term=k,b=val,se=se,odds=np.exp(val),lo=np.exp(val-half),hi=np.exp(val+half),p=2*stats.t.sf(abs(val/se),G-1),min1=np.exp(jack.min()),max1=np.exp(jack.max())))
 return out
def core(pool):
 a=Study(pool);simple=[];fits=[]
 for boundary in (rules if pool=='main'else ['identifier']):
  for subset in (['no_link','all','keep_link'] if boundary=='identifier'else ['no_link']):
   x=data(a,boundary,subset)
   x.to_parquet(private('pairs_'+pool+'_'+boundary+'_'+subset),index=False)
   printlog(pool,boundary,subset,len(x))
   masks=[('all',x.n>1),('samebin',x.samebin),('exact',x.exact),('within10',x.maxdelta<=.100001),('exact_active',x.exact&x.bothactive.eq(1)),('exact_n3',x.exact&x.highboth),('sameyear',x.sameyear),('exact_year',x.exact&x.sameyear),('both_positive',x.samebin&x.zero.eq(0)&x.bothactive.eq(1))]
   for k,mask in masks:
    if k=='both_positive':continue
    if not ((x['loc']!=0)&mask).any():continue
    simple.append(dict(pool=pool,boundary=boundary,subset=subset,mask=k,**check(x,mask)))
   if boundary=='group':continue
   fh=['score','cos','logvol','total','zero','full','weak','rich','active']+(['subfield']if pool=='main'else [])
   cnt=['own','co','dual'] if subset=='all'else []
   for tag,use,controls,wt in [('base',x,[],'cell'),('links',x,cnt,'cell'),('fit',x,fh+cnt,'cell'),('fit_full',x,fh+cnt,'full'),('fit_equal',x,fh+cnt,'country'),('hub_fit',x,fh+cnt+['fith','cosh','logvolh','totalh'],'cell'),('exact',x[x.exact],cnt,'cell'),('exact_plus',x[x.exact],cnt+['cos','logvol','total'],'cell')]:
    if tag=='links'and not cnt:continue
    if tag.startswith('exact') and (use['loc']!=0).sum()<50:continue
    for head in [['loc'],['ngain','hgain']]:
     if len(head)==2 and (use.ngain.ne(0).sum()<40 or use.loc[use.ngain.ne(0),'country'].nunique()<6):continue
     r=condreg(use,head+controls,wt)
     for u in r:fits.append(dict(pool=pool,boundary=boundary,subset=subset,model=tag,design='separate' if len(head)>1 else 'pooled',**u))
   csvout(simple,pool+'_pair_sign');csvout(fits,pool+'_pair_likelihood')
 printlog('pair analysis done',pool)
if __name__=='__main__':
 for pool in ['main','second']:core(pool)
