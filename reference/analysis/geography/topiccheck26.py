"""Recompute the specialist exchange in independently readable address subsets.
The same eligibility rule is used for all candidate and realised assignments."""
from stats24 import *
R=Path(os.environ['R26'])
def rerun():
 rows=[]
 for pool in ('main','second'):
  study=Study(pool);d=study.d
  u=pd.read_parquet(R/'private'/('check_'+pool+'.pq')).set_index('a').reindex(d.a)
  usable=(~d.linked)&(~d.identifier)&(d.papers>0)
  ok=(d.p0.to_numpy()==u.r0.to_numpy())&(d.p1.to_numpy()==u.r1.to_numpy())
  for label,mask,mode in [('joint',np.ones(len(d),bool),'F'),('text',ok,'F'),('career',d.age<=50,'F'),('text_career',ok&(d.age<=50),'F'),('text_supply',ok,'Fb'),('career_supply',d.age<=50,'Fb')]:
   keep=(usable&mask)
   obs=[];exp=[];block=[];clusters=[];flips=[];times=[]
   for key,g in d[keep].groupby(scheme[mode],sort=True):
    if len(g)<2:continue
    ix=g.index.values
    pair=study.pair(ix,'identifier')
    local=pair[4]; allowed=study.allowed(pair,'bar',True)
    assert allowed.diagonal().all() and np.array_equal(g.S.to_numpy(),local.diagonal())
    ans=solve(allowed,local,fingerprint(9034,key,'identifier'),45000)
    obs.extend(local.diagonal());exp.extend((ans['p']*local).sum(1));clusters.extend(g.orig);flips.extend(ans['flips']);block.append(len(ix));times.append(ans['steps'])
   obs,exp=np.array(obs),np.array(exp)
   stat=pub.Stat(clusters,100*(obs-exp),np.ones(len(exp)))
   lo,hi=stat.ci()
   rows.append(dict(pool=pool,rule=label,n=len(obs),countries=stat.G,blocks=len(block),flips=sum(flips),events=obs.sum(),observed=100*obs.mean(),expected=100*exp.mean(),value=stat.theta,lo=lo,hi=hi,p=stat.p()))
   printlog(pool,label,len(obs),sum(flips),round(stat.theta,5),round(lo,4),round(hi,4))
   if pool=='main' and label=='joint':
    assert abs(stat.theta-6.21426808402)<1.e-7 and sum(flips)==1628
 df=pd.DataFrame(rows)
 df.to_csv(R/'table/topic_verification.csv',index=False,encoding='utf-8-sig',float_format='%.12g')
if __name__=='__main__':rerun()
