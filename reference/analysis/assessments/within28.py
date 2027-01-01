"""Audit A in the restricted samples without borrowing automated calibration rates.
The intervals condition on the cohort and account only for stratified A sampling;
they are not intervals for country variation or O misclassification.
"""
from reverse28 import init,Regression,save,read,c
from pathways28 import CA
import pandas as pd,numpy as np
from scipy.stats import t
def run():
 _,d=init()
 u=d[d.route.eq('A')&d.vote.notna()].copy()
 assert u.groupby('arm').size().to_dict()=={'hub':60,'other':60}
 N=d[d.route.eq('A')].groupby('arm').size().to_dict()
 one=d['shape'].eq('one-one');twice=d.twice
 path=CA
 names=pd.concat([pd.read_parquet(path/n,columns=['a','oldname_old','newname_L'])for n in ['reading_quality.pq','reading_A.pq']]).set_index('a')
 assert names.index.is_unique
 readable=d.a.isin(names[names.oldname_old&names.newname_L].index)
 masks={'full':np.ones(len(d),bool),'one-one':one,'omit-two-one':d['shape'].ne('two-one'),'one-one-repeat':one&twice,'named':readable,'one-one-named':one&readable}
 base=read('design').set_index('controls')
 rows=[]
 for label,m in masks.items():
  z=d.loc[m].copy().reset_index(drop=True)
  b,s,den=c.hub_cells(z,z.route.eq('A'))
  cells=b.groupby(['orig','dom','period']).ngroup()
  for ctl,cc in [('none',[]),('ln+ls',[b.ln,b.ls])]:
   fit=Regression(100*b._y,b.h0,cc,b.wt,cells,b.orig)
   signed=100*b.wt.to_numpy()*fit.x/fit.Sxx
   np.testing.assert_allclose(signed@b._y,fit.theta,atol=1e-8)
   alpha=u.a.map(pd.Series(signed,index=b.a)).fillna(0)
   output=dict(subset=label,controls=ctl,pool=len(z),n=len(b),country=b.orig.nunique(),identifier_gap=fit.theta)
   v=fit.theta;var=[]
   for arm,g in u.groupby('arm'):
    obs=alpha.loc[g.index]*(1-g.vote)
    contribution=N[arm]*obs.mean()
    v-=contribution
    var.append(N[arm]**2*(1-len(obs)/N[arm])*obs.var(ddof=1)/len(obs))
    active=g[alpha.loc[g.index].abs()>1e-12]
    output.update({arm+'_n_active':len(active),arm+'_n_both':active.vote.eq(1).sum(),arm+'_n_split':active.vote.eq(.5).sum(),arm+'_n_neither':active.vote.eq(0).sum(),arm+'_subtraction':contribution})
   df=sum(var)**2/sum(j*j/59 for j in var);half=t.ppf(.975,df)*np.sqrt(sum(var))
   if label=='full':
    np.testing.assert_allclose([v,v-half,v+half],base.loc[ctl,['design','lo','hi']].astype(float),atol=1e-7)
   output.update(estimate=v,lower_A_sampling_only=v-half,upper_A_sampling_only=v+half)
   rows.append(output)
 t0=save(rows,'restricted_A_review')
 print(t0[['subset','controls','n','hub_n_active','other_n_active','identifier_gap','estimate','lower_A_sampling_only','upper_A_sampling_only']].round(4).to_string(index=False))
if __name__=='__main__':run()
