"""Direct exploratory comparisons. Same country can appear in both arms.
Holm correction for the finite family of pairwise discipline, time and origin
contrasts below, keeping diagnostics and the publication's family separate.
"""
from stats24 import *
from itertools import combinations
def compare(g,v,w,h,u):
 v,w,h,u=map(np.asarray,(v,w,h,u))
 return diff2(g,v*h,w*h,v*u,w*u)
def diff2(g,y,d,y2,d2):
 y,d,y2,d2=map(np.asarray,(y,d,y2,d2))
 b=pub.Stat(g,y,d,y2,d2)
 lo,hi=b.ci()
 return dict(first_value=y.sum()/d.sum(),second_value=y2.sum()/d2.sum(),value=b.theta,lo=lo,hi=hi,p=b.p(),systems=b.G,systems_both=((b.D!=0)&(b.D0!=0)).sum())
def holm(g):
 v=g.p;ii=np.argsort(v);r=v.iloc[ii]*np.arange(len(v),0,-1);return r.cummax().clip(0.,1.).reindex(v.index)
def point(d,z):
 return pd.DataFrame(dict(orig=d.orig,num=z['diff']*100*z.keep,den=z.keep.astype(int)))
def bytime():
 d=load();q=optget('joint')
 b=balance(d)
 rows=[]
 for what,y in [('unlinked_X',point(d,q)),('hub_DELTA',None),('hub_A',None)]:
  if y is None:
   z=optget('hub_joint').loc[b.index];v=z['diff'] if what=='hub_DELTA'else z.obs
   y=pd.DataFrame(dict(orig=b.orig,num=100*b.weight*(2*b.h0.astype(float)-1)*v,den=b.weight*b.h0))
  for by in ['period','dom']+(['h0','late']if what=='unlinked_X'else []):
   for u,v in combinations(sorted(d[by].unique()),2):
    c=d[by].loc[y.index]
    if len(c[c==v])==0 or len(c[c==u])==0:continue
    rows.append(dict(test=what,by=by,two=v,one=u,**compare(y.orig,y.num,y.den,c==v,c==u)))
 def two(p1,t1,p2,t2,kind):
  z=pd.concat([point(load(p),optget(k,p)).assign(arm=j)for j,(p,k)in enumerate([(p1,t1),(p2,t2)])])
  rows.append(dict(test='new_pool',by=kind,two=p1+'_'+t1,one=p2+'_'+t2,**compare(z.orig,z.num,z.den,z.arm==0,z.arm==1)))
 two('main','joint_late','main','joint_early','late_vs_early')
 two('second','joint','main','joint_early','cohort_5y')
 two('main','joint_hub','main','joint_outside','separate')
 g=pd.DataFrame(rows)
 g['p_holm']=holm(g)
 g['p_holm_within_variable']=g.groupby(['by','test']).p.transform(lambda x:holm(pd.DataFrame({'p':x})))
 csvout(g,'direct_group_contrasts')
def extra():
  rows=[]
  for pool in ['main','second']:
   a=Study(pool);d=a.d
   z=optget('joint',pool);z0=optget('unlinked',pool)
   for name,sub in [('score_positive',d.fit>0),('zero_active',(d.fit==0)&(d.active==1)),('partial_valid',(d.fit.between(.000001,.999999))&(d.papers>=3)&(d.active==1)),('paper3_positive',(d.fit>0)&(d.papers>=3)),('all_work_active',d.active==1),('zero_inactive',(d.fit==0)&(d.active==0)),('both_move',z.switch),('variable_joint',z.variable)]:
    g=c1stat(d,z,sub);g0=c1stat(d,z0,sub)
    take=z.keep&sub
    rows.append(dict(pool=pool,sample=name,**{k:v for k,v in g.items()if k not in ('min_local','max_local')},old=g0['value'],contribution=z.loc[take,'diff'].sum()/z.loc[z.keep,'diff'].sum(),**pref(c1diff(d,z,z0,sub),'paired_')))
  csvout(rows,'conditional_subgroups')
if __name__=='__main__':bytime();extra()
