"""Held-country and earlier-confirmation prediction of D destinations.
All choice features are constructed without realized destinations of peers.
"""
from base25 import *
from bench25 import individual
from scipy.optimize import minimize

def sphere(e):
 la=np.deg2rad(e.lat.astype(float));lo=np.deg2rad(e.lon.astype(float))
 return np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]
def point(x):
 return x/np.clip(np.sqrt((x**2).sum(1)),1.e-10,None)[:,None]
def options(all_returnees=False):
 d=pd.concat([pd.read_parquet(private('cap_'+p)).query('B>0' if all_returnees else 'D').assign(cohort=p) for p in ('main','second')],ignore_index=True)
 s=d[['a','B','firstH','L','p0','p1','index0','h0','h1','D_field','orig','period','dom','field','cohort','k']].copy()
 topic,_=individual(s.assign(prevA=d.prevA,lastA=d.lastA))
 h=ranked(active5())
 ac=pd.read_parquet(private('annual'))
 e=read('institutions',['i','lon','lat','rprimary'])
 e[['x','y3','z']]=sphere(e)
 e=e.rename(columns={'rprimary':'r'})
 loc=['x','y3','z']
 ins=read('institution_size').merge(e[loc+['r']],left_on='row',right_index=True)
 u=pub.institutions(d)
 start=u[u.old].merge(e,on='i').drop_duplicates(['a','i'])
 ctr=point(start.groupby('a')[loc].mean().reindex(s.a).to_numpy())
 assert np.isfinite(ctr).all()
 ln=read('links_before').merge(e[['i','r']],on='i')
 ln=ln[ln.a.isin(s.a)&ln.r.gt(0)].groupby(['a','r','own']).i.nunique().unstack(fill_value=0)
 ln=ln.rename(columns={True:'own',False:'colleague'})
 w0=[]
 for yr in s.B.unique():
  v=ins[ins.y.between(yr-5,yr-1)]
  act=v.groupby(['r','row']).agg(total=('authors','sum'),used=('y','size')).reset_index()
  # Fractionally split author-years can sum to 9.999999999999998 on one re-run and 10 on another.
  count=act[(act.total.round(9)>=10)&(act.used>=3)].groupby('r').size()
  v=v.dropna(subset=loc)
  coord=v[loc].multiply(v.authors,axis=0).groupby(v.r).sum()
  coord[loc]=point(coord.to_numpy())
  support=ac[ac.y.between(yr-5,yr-1)].groupby(['orig','r']).n.sum().reset_index()
  support=support.join(count.rename('numinst'),on='r').join(coord,on='r').assign(B=yr)
  w0.append(support)
 w=pd.concat(w0,ignore_index=True)
 a=s.reset_index(names='person').merge(w,on=['orig','B'],how='inner',validate='many_to_many')
 a=a.merge(h[['orig','r','period','hub']],how='left',on=['orig','r','period'])
 a=a.join(ln,on=['a','r'])
 a[['own','colleague','numinst','hub']]=a[['own','colleague','numinst','hub']].fillna(0)
 a=a.sort_values(['person','r']).reset_index(drop=True)
 a['chosen']=a.r==a.p1
 assert not a.duplicated(['person','r']).any()and a.person.nunique()==len(s)
 central=a[loc].to_numpy()
 dist=6371.0088*np.arccos(np.clip((central*ctr[a.person]).sum(1),-1.,1.))
 a['no_geo']=np.isnan(dist).astype(float)
 a['distance']=pd.Series(dist).fillna(pd.Series(dist).where(a.p0!=a.r).groupby(a.person).transform('median')).round(3)
 assert a.distance.notna().all()
 f=np.load(NEW/'fields.npz')['stock']
 r=a.r.to_numpy();fl=a.field.to_numpy();yr=a.B.to_numpy()-1993
 a['mass']=f[r,fl,yr-5]+f[r,fl,yr-4]+f[r,fl,yr-3]+f[r,fl,yr-2]+f[r,fl,yr-1]
 own=pd.read_parquet(private('own_activity')).merge(s[['a','B','field']],on='a')
 own=own[(own.y<own.B)&(own.y>=own.B-5)]
 own=own[np.right_shift(own.fields.to_numpy(np.int64),own.field.to_numpy(np.int64))%2==1]
 a['mass']=a.mass-a.set_index(['a','r']).index.map(own.groupby(['a','r']).size()).fillna(0)
 assert a.mass.min()>=0
 for k in ['topic_groups','topic_intensity']:a[k]=topic[k][a.person.to_numpy(),r].astype(float)
 if all_returnees:
  assert a[a.r==a.p0].person.nunique()==len(s)
  a.to_parquet(private('joint_locations'),index=False)
  return
 a=a[a.r!=a.p0].reset_index(drop=True)
 for key in ['mass','topic_groups','topic_intensity']:
  q=a[key]/a.groupby('person')[key].transform('sum')
  a['q_'+key]=q.fillna(1./a.groupby('person').r.transform('size'))
  if key=='mass':
   y=(q*a.hub).groupby(a.person).sum()
   assert np.max(np.abs(y-s.D_field))<1.e-10
  else:
   valid=a.groupby('person')[key].sum()>0
   printlog('opportunity',key,'supported',valid.sum(),'of',len(valid))
 covered=a.groupby('person').chosen.sum()
 assert (covered<=1).all()
 misc=[]
 for cohort,b in a.groupby('cohort'):
  i=s.index[s.cohort==cohort]
  truth=b[b.chosen]
  assert (truth.h1==truth.hub).all()
  misc.append(dict(cohort=cohort,cases=len(i),options=len(b),missed=(covered.loc[i]<1).sum(),missing_coordinates=b.no_geo.sum(),zero_field_actual=(truth.mass==0).sum(),zero_group_actual=(truth.topic_groups==0).sum(),at_least_two=(b.groupby('person').size()>1).sum()))
 print(csvout(misc,'prediction_support').to_string(index=False))
 a=a[a.person.isin(covered[covered==1].index)].reset_index(drop=True)
 a.to_parquet(private('alternatives'),index=False)
def estimate():
 a=pd.read_parquet(private('alternatives'))
 columns=['mass','n','numinst','topic_groups','topic_intensity','distance','colleague','own']
 # Forty choice rows lack geographic support in one country, none chosen.
 # Use the same pre-defined within-person median distance only. Avoid a separating indicator.
 xx=np.log1p(a[columns].to_numpy(float))
 i,c=np.unique(a.person.values,return_counts=True)
 assert np.all(c>0)
 idx=np.r_[0,c.cumsum()[:-1]]
 ref=a.iloc[idx][['person','orig','period','dom','h0','h1','cohort','L','B','k']].reset_index(drop=True)
 selected=np.flatnonzero(a.chosen)
 assert np.array_equal(i,a.person.iloc[selected].to_numpy())
 folds=[];train_main=ref.cohort=='main'
 for country in sorted(ref.orig[train_main].unique()):
  test=train_main&(ref.orig==country)
  folds.append(('country',country,(train_main&~test).to_numpy(),test.to_numpy()))
 folds.append(('forward','future',(train_main&(ref.L<=2014)&(ref.k<=5)).to_numpy(),(~train_main).to_numpy()))
 pred={tag:a['q_'+name].values for tag,name in [('field_raw','mass'),('groups_raw','topic_groups'),('volume_raw','topic_intensity')]}
 models={'field':[0],'scale':[0,1,2],'scale_prof':[0,1,2,3,4],'context':[0,1,2]+list(range(5,len(columns))),'full':list(range(len(columns)))}
 for model in models:pred[model]=np.full(len(a),np.nan)
 fits=[]
 for design,country,tr,te in folds:
  if not te.any():continue
  sel=np.repeat(tr,c);qte=np.repeat(te,c)
  c0=c[tr];begin=np.r_[0,c0.cumsum()[:-1]]
  c1=c[te];b1=np.r_[0,c1.cumsum()[:-1]]
  for model,which in models.items():
   x=np.ascontiguousarray(xx[:,which])
   z=x[sel]
   target=x[selected[tr]].sum(0)
   def fun(b):
    u=z@b
    ma=np.maximum.reduceat(u,begin)
    e=np.exp(u-np.repeat(ma,c0))
    den=np.add.reduceat(e,begin)
    prob=e/np.repeat(den,c0)
    return ((np.log(den)+ma).sum()-target@b)/len(c0),(prob@z-target)/len(c0)
   result=minimize(fun,np.zeros(len(which)),jac=True,method='L-BFGS-B',options={'maxiter':300,'gtol':5.e-8,'ftol':1.e-14})
   assert result.success and max(abs(result.jac))<1.e-5,(country,model,result.message,np.max(abs(result.jac)))
   u=x[qte]@result.x
   e=np.exp(u-np.repeat(np.maximum.reduceat(u,b1),c1))
   pred[model][qte]=e/np.repeat(np.add.reduceat(e,b1),c1)
   fits.append(dict(design=design,held_out=country,model=model,train=len(c0),test=len(c1),max_grad=max(abs(result.jac)),**dict(zip([columns[j]for j in which],result.x))))
  printlog('fold',country,len(c0),len(c1))
 csvout(fits,'prediction_fits')
 q=[]
 for name,p in pred.items():
  assert np.isfinite(p).all() and np.max(np.abs(np.add.reduceat(p,idx)-1.))<1.e-10
  est=np.add.reduceat(p*a.hub.to_numpy(),idx)
  largest=p==np.repeat(np.maximum.reduceat(p,idx),c)
  out=ref.assign(model=name,predicted=est,region_score=1-2*p[selected]+np.add.reduceat(p*p,idx),hub_score=(est-ref.h1)**2,hit=largest[selected]/np.add.reduceat(largest.astype(int),idx),obs_probability=p[selected])
  q.append(out)
 pd.concat(q,ignore_index=True).to_parquet(private('predictions'),index=False)
if __name__=='__main__':
 options();estimate()

def scores():
 a=pd.read_parquet(private('predictions'))
 w=[];comparisons=[];country=[]
 for p,t in a.groupby('cohort'):
  field=t[t.model=='field_raw'].set_index('person')
  other=t[t.model=='context'].set_index('person')
  for model,m in t.groupby('model'):
   d=m.set_index('person')
   assert field.index.equals(d.index)
   for name,z in [('all',d),('U',d[d.h0==0]),('H',d[d.h0==1])]:
    out=dict(cohort=p,model=model,scope=name,n=len(z),observed=100*z.h1.mean(),expected=100*z.predicted.mean(),hit=100*z.hit.mean(),region=z.region_score.mean(),hub=z.hub_score.mean(),**avg(z.orig,z.h1-z.predicted))
    w.append(out)
    if name=='all':
     for comp,cx in [('field_raw',field),('context',other)]:
      if comp==model:continue
      for metric in ['region_score','hub_score','hit']:
       diff=z[metric]-cx[metric]
       comparisons.append(dict(cohort=p,model=model,scope=name,base=comp,metric=metric,n=len(z),**avg(z.orig,diff,mul=1)))
     for cc,j in z.groupby('orig'):
      country.append(dict(cohort=p,model=model,orig=cc,n=len(j),region=j.region_score.mean(),hub=j.hub_score.mean(),hit=100*j.hit.mean(),actual=100*j.h1.mean(),expected=100*j.predicted.mean(),gap=100*(j.h1-j.predicted).mean()))
   # common distribution of country, period and domain
   by=d.groupby(CEL+['h0']).size().unstack().dropna().min(axis=1)
   v=d.reset_index().merge(by.rename('cap').reset_index(),on=CEL)
   wt=v.cap/v.groupby(CEL+['h0']).person.transform('size')
   s0=v.h0==0
   assert abs(wt[s0].sum()-wt[~s0].sum())<1.e-9
   scalar=(1-2*v.h0)*wt
   ag=pub.Stat(v.orig,100*scalar*(v.h1-v.predicted),wt*s0)
   stats=summaries(ag)
   out=dict(cohort=p,model=model,scope='balanced_U_minus_H',n=len(v),observed=100*(scalar*v.h1).sum()/wt[s0].sum(),expected=100*(scalar*v.predicted).sum()/wt[s0].sum(),**stats)
   if model=='field_raw':
    r=pd.read_csv(RES/'standard_D.csv').query('pool==@p and by=="orig.period.dom" and reference=="field"').iloc[0]
    assert abs(out['value']-r.value)<1.e-9
   w.append(out)
 r=csvout(w,'prediction_scores')
 csvout(comparisons,'prediction_comparisons');csvout(country,'prediction_countries')
 print(r[r.scope.isin(['all','balanced_U_minus_H'])][['cohort','model','scope','n','expected','value','lo','hi','p','region','hub','hit']].round(4).to_string(index=False))
if __name__=='__main__':scores()
