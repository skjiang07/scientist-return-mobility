"""Separating prediction of leaving the original region from prediction of the destination.
Predictions for country j exclude j entirely. Repeat after each origin deletion, refitting all models.
The last cohort is predicted only from cases with confirmation by 2014 and within five years."""
from core26 import *
from models26 import *
from itertools import combinations
def features():
 u=pd.read_parquet(R/'private/predictors.pq').set_index('a')
 d=pd.concat([load(p).assign(cohort=p)for p in ['main','second']],ignore_index=True)
 y=u.reindex(d.a).reset_index()
 a=pd.read_parquet(private('joint_locations'))
 assert d.a.is_unique and np.array_equal(a.a,d.a.to_numpy()[a.person])and y.resolved.all()
 orig=a.r.eq(a.p0)
 h=a[orig].set_index('person').sort_index()
 q=a[~orig].groupby('person')
 x=pd.DataFrame({'age':np.log1p(d.age.clip(upper=50)),'B':(d.B-2005)/10,'gap1':d.lastA-d.prevA,'gap2':d.firstH-d.lastA,'gap3':d.B-d.firstH})
 for j in [2,3,4]:x['d'+str(j)]=d.dom.eq(j)*1.
 for k in ['origin_papers','abroad_papers','mean_team','active_years','unclear','ambiguous_host','peers','domestic_peers','old_groups','own_alt','own_other']:
  x[k]=np.log1p(y[k].astype(float))
 base=list(x)
 x['J']=np.log(a.groupby('person').size())
 x['near_dist']=np.log1p(q.distance.min())
 for k in ['n','numinst','mass','topic_groups','topic_intensity']:
  x['in_'+k]=np.log1p(h[k])
  x['out_'+k]=np.log1p(q[k].sum())
 size=base+['J','near_dist','in_n','out_n','in_numinst','out_numinst']
 field=size+['in_mass','out_mass']
 topic=list(x)
 for k in ['old_peers','alt_peers','other_peers','exclusive_alt','exclusive_other','alt_orgs','other_orgs']:
  x[k]=np.log1p(y[k].astype(float))
 old=topic+['old_peers']
 models={'history':base,'scale':size,'field':field,'topic':topic,'old':old,'contacts':old+['alt_peers','other_peers'],'exclusive':old+['exclusive_alt','exclusive_other'],'groups':old+['alt_orgs','other_orgs']}
 assert np.isfinite(x.to_numpy()).all()
 return d,x,y,models
def makepred(d,X):
 ccs=sorted(d.orig.unique());m=len(ccs)
 nation=pd.Categorical(d.orig,categories=ccs).codes
 primary=d.cohort.eq('main').to_numpy()
 yr=(primary&d.L.le(2014).to_numpy()&(d.k.to_numpy()<=5))
 y=d.D.astype(float).to_numpy()
 # row -1: full country holdouts for primary and fixed earlier training for future.
 # other rows: omit the indexed country from training and evaluation.
 v=np.full((m+1,len(y)),np.nan)
 masks=[nation==g for g in range(m)]
 def fit(idx):return train26(X[idx],y[idx],1.)
 def record(k,i,b):
  target=(nation==i)&primary
  v[k,target]=score(X[target],b)
 def later(k):
  ix=(nation!=k)if k<m else np.ones(len(nation),bool)
  b=fit(yr&ix)
  v[k,(~primary)&ix]=score(X[(~primary)&ix],b)
 for i,test in enumerate(masks):
  b=fit(primary&~test)
  record(m,i,b)
  later(i)
 for i,j in combinations(range(m),2):
  b=fit(primary&~masks[i]&~masks[j])
  record(i,j,b);record(j,i,b)
 later(m)
 assert np.array_equal(np.isfinite(v),np.arange(m+1)[:,None]!=nation)
 return v
def run():
 dat,x,prior,models=features()
 cases=[('all',np.ones(len(dat),bool)),('outside_O',~dat.identifier.to_numpy()),('outside_group',~dat.group.to_numpy())]
 rows=[];diff=[];strat=[];ccs=[];cal=[];protocol=[]
 for scope,ok in cases:
  d=dat[ok].reset_index(drop=True);z=x[ok].reset_index(drop=True)
  primary=d.cohort.eq('main').to_numpy()
  y=d.D.to_numpy()*1.
  occ=d.orig.to_numpy()
  losses={};forecasts={}
  for pool,cut in [('main',primary),('later',~primary)]:
   protocol.append(dict(group=scope,pool=pool,test_n=cut.sum(),events=y[cut].sum(),training_pool=int(primary.sum()if pool=='main'else (primary&(d.L<=2014)&(d.k<=5)).sum())))
  for key,cols in models.items():
   if scope=='outside_group'and key not in ['topic','old','contacts']:continue
   printlog('start',scope,key)
   vals=makepred(d,z[cols].to_numpy(float))
   forecasts[key]=vals[-1]
   losses[key]=(vals-y[None,:])**2
   for pool,m in [('main',primary),('later',~primary)]:
    t=vals[:,m]
    b=np.nanmean(losses[key][:,m],axis=1)
    pred=t[-1]; obs=y[m]
    rows.append(dict(group=scope,pool=pool,model=key,n=m.sum(),events=obs.sum(),observed=100*obs.mean(),predicted=100*pred.mean(),auc=auc26(obs,pred),brier=b[-1],brier_se=refit_t(b[:-1],b[-1])['se']))
    if key in ['topic','contacts']:
     u=pd.DataFrame(dict(y=obs,p=pred,orig=occ[m]))
     for j,g in u.groupby(pd.qcut(u.p,10,labels=False,duplicates='drop')):
      cal.append(dict(group=scope,pool=pool,model=key,decile=j+1,n=len(g),observed=100*g.y.mean(),predicted=100*g.p.mean()))
     for cc,g in u.groupby('orig'):
      ccs.append(dict(group=scope,pool=pool,model=key,orig=cc,n=len(g),observed=100*g.y.mean(),predicted=100*g.p.mean(),brier=((g.y-g.p)**2).mean(),auc=auc26(g.y.to_numpy(),g.p.to_numpy())))
  comparisons=[('scale','history'),('field','scale'),('topic','field'),('old','topic'),('contacts','old'),('contacts','topic'),('contacts','history'),('exclusive','old'),('groups','old')]
  for key0,key1 in comparisons:
   if key1 not in losses or key0 not in losses:continue
   l=losses[key0]-losses[key1]
   for pool,m in [('main',primary),('later',~primary)]:
    delta=np.nanmean(l[:,m],axis=1)
    pos=[l[-1,m&(occ==cc)].mean()<0 for cc in sorted(set(occ[m]))]
    diff.append(dict(group=scope,pool=pool,model=key0,reference=key1,n=m.sum(),countries_improved=int(sum(pos)),**refit_t(delta[:-1],delta[-1])))
    if key0 in ['contacts','topic'] and key1 in ['old','field','topic']:
     for col in ['dom','period','h0','late']:
      for v in sorted(d.loc[m,col].unique()):
       ix=m&(d[col].to_numpy()==v)
       strat.append(dict(group=scope,pool=pool,model=key0,reference=key1,stratum=col,level=v,n=int(ix.sum()),events=int(y[ix].sum()),countries=len(set(occ[ix])),delta_brier=l[-1,ix].mean()))
  pred=pd.DataFrame(forecasts)
  pred.insert(0,'a',d.a)
  pred.to_parquet(R/('private/pred_'+scope+'.pq'),index=False)
 result=save26(rows,'route_performance')
 gap=pd.DataFrame(diff)
 block=gap[(gap.pool=='main')&gap.group.isin(['all','outside_O'])&(((gap.model=='contacts')&(gap.reference=='old'))|((gap.model=='topic')&(gap.reference=='field')))]
 assert len(block)==4
 gap.loc[block.index,'p_holm4']=holm(block.p)
 save26(gap,'route_improvement');save26(protocol,'route_training');save26(ccs,'route_country');save26(cal,'route_calibration');save26(strat,'route_splits')
 print(result.query("group=='all'and pool=='main'").round(5).to_string(index=False))
 print(gap.loc[block.index].round(6).to_string(index=False))
if __name__=='__main__':run()
