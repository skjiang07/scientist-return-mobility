"""Pre-departure peer coverage and within-origin destination exchange.
With one categorical destination per person, individual match expectations are exactly
the empirical frequency of eligible peer destinations. No random samples are drawn.
"""
from core26 import *
def inputs():
 d=pd.concat([load(p).assign(cohort=p)for p in ['main','second']],ignore_index=True)
 assert d.a.is_unique and d.index0.is_unique
 db=dbnew()
 b=db.sql(f"""select distinct x.a, x.wid, x.y, c.j, c.reg as r, d.p0,d.firstH,d.lastA,d.orig,c.team
 from read_parquet('{PEOPLE}/papers.pq') x join read_parquet('{PEOPLE}/coauthors.pq') c using(index0,wid,y) join d using(a,index0)
 where x.home and x.team<=50 and c.reg>0 and x.y between d.firstH-5 and d.lastA and c.reg<>d.p0 and c.j<>x.a""").df()
 assert b.team.max()<=50
 b=b[b.r.map(rc()).str.split('.').str[0].eq(b.orig)]
 q=b.groupby(['a','r']).agg(npeers=('j','nunique'),papers=('wid','nunique'),tight=('y','max'),maxy=('lastA','first'),minteam=('team','min')).reset_index()
 q['recent']=q.tight>=q.maxy-2
 q['small']=q.minteam<=10
 q.to_parquet(R/'private/destination_links.pq',index=False)
 a=pd.read_parquet(private('joint_locations')).query('r!=p0 and own>0')
 d['prior']=d.a.isin(a.a)
 rows=[]
 for (cohort,route),g in d.groupby(['cohort','D']):
  v=q[q.a.isin(g.a)]
  rows.append(dict(cohort=cohort,D=int(route),n=len(g),own=int(g.prior.sum()),contacts=v.a.nunique(),regions=len(v),known= int((g.a.isin(v.a)&g.prior).sum())))
 save26(rows,'contact_coverage')
 return d,q
def exchange(g,q,tag,variable='field'):
 keys=['orig','p0','period',variable]
 g=g[g.D].copy()
 g['cell']=g.groupby(keys).ngroup()
 g['n']=g.groupby('cell').a.transform('size')
 full=len(g)
 g=g[g.n>=2].copy()
 g['factor']=g.groupby(['cell','p1']).a.transform('size')
 pool=g[['cell','p1','factor']].drop_duplicates().rename(columns={'p1':'r'})
 touched=g[['a','cell','p1']].merge(q[['a','r']],on='a').merge(pool,on=['cell','r'],validate='many_to_one')
 m=touched.groupby('a').factor.sum().reindex(g.a,fill_value=0).to_numpy()
 n=g.n.to_numpy()
 same=g.a.isin(touched[touched.p1==touched.r].a).astype(float).to_numpy()
 switch=(m>0)&(m<n)
 assert np.all((m>=same)&(m<=n-1+same))
 ex=m/n
 peer=(m-same)/(n-1)
 g['observed']=same;g['ex']=ex;g['switch']=switch
 stats=dict(tag=tag,total=full,n=len(g),cells=g.cell.nunique(),possible=int(g.a.isin(q.a).sum()),matches=int(same.sum()),changeable=int(switch.sum()),changed_hits=int(same[switch].sum()),actual=same.mean()*100,expected=ex.mean()*100,others=peer.mean()*100,**avg(g.orig,same-ex))
 stats.update({'peer_'+k:v for k,v in avg(g.orig,same-peer).items() if k in ['value','p','lo','hi']})
 cs=g.groupby('orig').agg(n=('a','size'),observed=('observed','sum'),expected=('ex','sum'),changeable=('switch','sum')).reset_index()
 cs.insert(0,'tag',tag)
 cs['delta']=100*(cs.observed-cs.expected)/cs.n
 stats.update(positive=int((cs.delta>1e-9).sum()),negative=int((cs.delta< -1e-9).sum()))
 return stats,cs
def perform():
 d,q=inputs()
 tests=[];cc=[]
 for tag in ['main','second']:
  x=d[d.cohort.eq(tag)]
  for label,group,links,var in [('field',x,q,'field'),('domain',x,q,'dom'),('year',x.assign(period=x.B),q,'field'),('no_other_own',x[~x.prior],q,'field'),('recent',x,q[q.recent],'field'),('team10',x,q[q.small],'field'),('repeated',x,q[q.papers>=2],'field'),('at_least_two',x,q[q.npeers>=2],'field')]:
   s,c=exchange(group,links,tag+'_'+label,var)
   tests.append(s); cc.append(c)
 save26(pd.concat(cc,ignore_index=True),'contact_countries')
 print(save26(tests,'contact_exchange')[['tag','n','cells','matches','changeable','actual','expected','others','value','lo','hi','p','positive','negative']].round(4).to_string(index=False))
if __name__=='__main__':perform()
