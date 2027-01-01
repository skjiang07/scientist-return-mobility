"""Stress tests with complete endpoint agreement, explicit career limits and reconstructed cohorts."""
from core26 import *
from main_comparisons import change_with_time
def run():
 out=[]; counts=[];con=[]
 d=load()
 text=pd.read_parquet(R/'private'/'check_main.pq').set_index('a').reindex(d.a)
 q0=(text.r0.to_numpy()==d.p0.to_numpy());q1=(text.r1.to_numpy()==d.p1.to_numpy())
 for name,z in [('main',d),('departures',read('movers').query('B<=2014')),('second',load('second'))]:
  counts.append(dict(pool=name,n=len(z),**{'gt'+str(v):int(z.age.gt(v).sum())for v in [30,40,50,60,80,100]},maximum=int(z.age.max())))
 save26(counts,'career_flags')
 for tag,mask in [('reference',np.ones(len(d),bool)),('limit50',d.age<=50),('limit30',d.age<=30),('text_pair',q0&q1),('text_pair_conservative',q0&q1&(d.age.values<=50)&~text.multi.to_numpy())]:
  z=d.loc[mask].reset_index(drop=True)
  z['late']=z['late'].astype(int)
  x=pub.institutions(z)
  con.append(paired(z,tag))
  for rule in ('identifier','group','site'):
   lk=pub.Links(z,x,rule)
   u,obs,e=pub.regional_return(z,lk,['orig','period','field'])
   c1=pub.Stat(z.orig[u],100*(obs[u]-e[u]),np.ones(int(u.sum())))
   t,w=change_with_time(z,lk)
   dr=t['region'][1].values-t['region'][0].values
   di=t['institution'][1].values-t['institution'][0].values
   c2=pub.Stat(t.index.get_level_values(0),w*(dr-di),w)
   c3,levels,c=pub.hub_difference(z,obs&~lk.O)
   for key,st,n in [('C1',c1,u.sum()),('C2',c2,int(t['n'].sum().sum())),('C3',c3,len(c))]:
    out.append(dict(tag=tag,rule=rule,pool=len(z),measure=key,n=int(n),**summaries(st)))
   printlog('restricted',tag,rule,len(z),round(c1.theta,3),round(c2.theta,3),round(c3.theta,3))
 a=save26(out,'restricted_original_tests')
 b=save26(con,'restricted_geography')
 ref=pd.read_csv(S/'repo/results/main_comparisons.csv')
 z=a[a.tag=='reference']
 for row in z.itertuples():
  v=ref[(ref.id==row.measure+'.main')&(ref.rule==row.rule)]
  assert len(v)==1 and abs(v.value.iloc[0]-row.value)<1.e-7,(v,row)
 printlog('Old nine reproduced')
if __name__=='__main__':run()
