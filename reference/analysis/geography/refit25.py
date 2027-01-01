"""Delete each country and refit each prediction fold. Reuse identical training sets.
This includes coefficient fitting variability, not uncertainty in the underlying affiliation records.
"""
from base25 import *
from itertools import combinations
from scipy.optimize import minimize
def refit():
 a=pd.read_parquet(private('alternatives'));pr=pd.read_parquet(private('predictions'))
 xall=['mass','n','numinst','topic_groups','topic_intensity','distance','colleague','own']
 feat=np.log1p(a[xall].to_numpy(float))
 persons,count=np.unique(a.person,return_counts=True)
 assert np.array_equal(persons,np.arange(len(persons)))
 idx=np.r_[0,count.cumsum()[:-1]]
 den=a.iloc[idx][['person','h0','h1','orig','period','dom','B','L','k','cohort']].reset_index(drop=True)
 truth=a.chosen.to_numpy()
 assert np.array_equal(a.person[truth],persons)
 hub=a.hub.to_numpy()
 main=den.cohort.eq('main').to_numpy()
 old=(den.L.le(2014)&den.k.le(5)).to_numpy()
 countries=sorted(den.orig.unique());nc=len(countries)
 assert nc==25
 co=pd.Categorical(den.orig,categories=countries).codes
 available=pr[pr.model=='field_raw'].sort_values('person')
 assert np.array_equal(persons,available.person)
 params=pd.read_csv(RES/'prediction_fits.csv')
 raw=available.region_score.to_numpy()
 fixed=available.hub_score.to_numpy()
 first=available.hit.to_numpy()
 avgwt={}
 for tag,sel in [('main',main),('second',~main)]:
  u=den[sel];n=u.groupby(CEL+['h0']).size().unstack().dropna().min(axis=1)
  v=u.join(n.rename('cap'),on=CEL)
  avgwt[tag]=((1.-2*v.h0)*v.cap.fillna(0)/v.groupby(CEL+['h0']).person.transform('size')).reindex(den.index,fill_value=0).values
 # predictions[model, deleted_country, row, metric]
 outputs={}
 stats=[]
 groups=[('context',[0,1,2,5,6,7]),('full',list(range(8)))]
 for model,cols in groups:
  x=np.ascontiguousarray(feat[:,cols]);yt=x[truth]
  table=params[params.model==model].set_index('held_out')[[xall[j]for j in cols]]
  mat=np.full((nc,len(den),4),np.nan)
  def run(tr,init):
   xx=x[np.repeat(tr,count)]
   start=np.r_[0,count[tr].cumsum()[:-1]];ct=count[tr]
   target=yt[tr].sum(0)
   def loss(z):
    r=xx@z;m=np.maximum.reduceat(r,start);ex=np.exp(r-np.repeat(m,ct));tot=np.add.reduceat(ex,start)
    return ((np.log(tot)+m).sum()-target@z)/len(ct),((ex/np.repeat(tot,ct))@xx-target)/len(ct)
   r=minimize(loss,init,jac=True,method='L-BFGS-B',options={'gtol':2.e-7,'ftol':1.e-13,'maxiter':180})
   assert r.success and np.max(np.abs(r.jac))<1.e-5,(model,r.message)
   return r.x
  slopes=np.zeros((nc+1,nc+1,len(cols)))
  all_probability=np.zeros((nc+1,len(a)),dtype=float)
  def evalcase(test,b,om=nc):
   mask=np.repeat(test,count);u=x[mask]@b
   ct=count[test];beg=np.r_[0,ct.cumsum()[:-1]]
   ex=np.exp(u-np.repeat(np.maximum.reduceat(u,beg),ct));p=ex/np.repeat(np.add.reduceat(ex,beg),ct)
   all_probability[om,mask]=p
   best=(p==np.repeat(np.maximum.reduceat(p,beg),ct));norm=np.repeat(np.add.reduceat(best.astype(float),beg),ct)
   reg=np.add.reduceat((p-truth[mask].astype(float))**2,beg)
   mh=np.add.reduceat(p*hub[mask],beg)
   return np.c_[mh,reg,(mh-den.h1.to_numpy()[test])**2,(best/norm)[truth[mask]]]
  # With countries i and j both absent, the fit used to test on i when j is deleted
  # is also the one used to test on j when i is deleted.
  for z,(i,j) in enumerate(combinations(range(nc),2)):
   keep=(co!=i)&(co!=j)&main
   start=(table.loc[countries[i]].values+table.loc[countries[j]].values)*.5
   b=run(keep,start)
   for om,target in [(i,j),(j,i)]:
    slopes[om,target]=b
    tst=(co==target)&main;mat[om,tst]=evalcase(tst,b,om)
   if z%50==49:printlog('fold pairs',model,z+1)
  for i in range(nc):
   b=run(old&(co!=i),table.loc['future'].values)
   tst=(~main)&(co!=i)
   slopes[i,nc]=b
   mat[i,tst]=evalcase(tst,b,i)
  base=pr[pr.model==model].sort_values('person')[['predicted','region_score','hub_score','hit']].to_numpy()
  # The very same evaluation routine must independently recover all original scores
  for name,bb in table.iterrows():
   zz=(den.orig.eq(name).to_numpy()&main)if name!='future' else ~main
   slopes[nc,nc if name=='future'else countries.index(name)]=bb.to_numpy(float)
   new=evalcase(zz,bb.to_numpy(float))
   assert np.max(abs(new-base[zz]))<1.e-7
  assert np.allclose(np.add.reduceat(all_probability,idx,axis=1),np.arange(nc+1)[:,None]!=co[None,:])
  if model=='full':np.save(NEW/'slopes_full.npy',slopes)
  np.save(NEW/('probabilities_'+model+'.npy'),all_probability)
  outputs[model]=np.concatenate([mat,base[None,:,:]],axis=0)
 for model,h in outputs.items():
  for tag,mask in [('main',main),('second',~main)]:
   for ix in range(nc+1):
    sel=mask&(co!=ix);b=h[ix,sel];assert np.isfinite(b).all()
    w=avgwt[tag][sel]
    v=den.loc[sel,'h1'].values-b[:,0]
    z=dict(cohort=tag,model=model,deleted=countries[ix]if ix<nc else 'none',n=len(b),
           gap_all=100*v.mean(),gap_U=100*v[den.loc[sel,'h0']==0].mean(),gap_H=100*v[den.loc[sel,'h0']==1].mean(),
           balanced_gap=100*(w@v)/np.maximum(w,0).sum(),
           region_vs_field=(b[:,1]-raw[sel]).mean(),hub_vs_field=(b[:,2]-fixed[sel]).mean(),hit_vs_field=100*(b[:,3]-first[sel]).mean())
    if model=='full':
     context=outputs['context'][ix,sel]
     z.update(region_vs_context=(b[:,1]-context[:,1]).mean(),hub_vs_context=(b[:,2]-context[:,2]).mean(),hit_vs_context=100*(b[:,3]-context[:,3]).mean())
    stats.append(z)
 tab=csvout(stats,'refit_countries')
 items=[]
 for (model,cohort),q in tab.groupby(['model','cohort']):
  for k in list(q.columns)[4:]:
   value=q.loc[q.deleted=='none',k].iloc[0]
   if not np.isfinite(value):continue
   v=q.loc[q.deleted!='none',k].to_numpy()
   z=np.sqrt((nc-1)/nc*np.sum((v-v.mean())**2));mul=student.ppf(.975,nc-1)
   mask=main if cohort=='main' else ~main
   used=mask&(den.h0.eq(0).to_numpy()if k=='gap_U'else den.h0.eq(1).to_numpy()if k=='gap_H'else avgwt[cohort]!=0 if k=='balanced_gap' else True)
   items.append(dict(cohort=cohort,model=model,metric=k,cohort_n=q.n.max(),n=used.sum(),countries=nc,value=value,se=z,lo=value-z*mul,hi=value+z*mul,p=2*student.sf(abs(value/z),nc-1),min1=min(v),max1=max(v)))
 r=csvout(items,'refit_checks')
 print(r.query("model=='full'")[['cohort','metric','value','lo','hi','p']].round(5).to_string(index=False))
if __name__=='__main__':refit()
