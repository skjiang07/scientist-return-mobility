"""Repeat after extending the collaboration window to the last calendar year
BEFORE the two confirming domestic years. Post-departure links may be anticipatory.
Also restrict to researchers with no known partner group in the original area
apart from their former organization. Exclude whole pre-identified linked groups.
"""
from stats24 import *
import duckdb
def make():
 db=duckdb.connect()
 db.execute('set threads=4')
 db.execute(f"""
 create temp table shared as select wid,j,i from read_parquet('{PEOPLE}/paper_authors/*.pq')
  semi join (select wid from read_parquet('{PEOPLE}/papers.pq')where t<=-2 and team<=50) using(wid)
  where i>0;
 create temp table old as select * from read_parquet('{PEOPLE}/movers.pq');
 """)
 pubrows=db.sql(f"""select o.a,s.i,s.j=o.a as own, min(o.t) as first_t, min(o.y) as fy,
  min(o.team) as small
   from read_parquet('{PEOPLE}/papers.pq')o join shared s using(wid)
   where o.t<=-2 and o.team<=50 group by all""").df()
 own=read('institution_years',['a','i','y'])
 d=pd.concat([load('main'),load('second')])
 own=own.merge(d[['a','L']],on='a')
 own=own[own.y<=own.L-2].assign(first_t=lambda x:x.y-x.L,fy=lambda x:x.y,own=True)
 q=pd.concat([own[['a','i','own','first_t','fy']],pubrows[['a','i','own','first_t','fy']]],ignore_index=True)
 e=read('institutions',['i','family','rprimary'])
 q=q.merge(e,on='i',how='inner')
 q=q.groupby(['a','family','own','rprimary'],as_index=False)[['fy','first_t']].min()
 q['pre']=q.fy<=q.a.map(d.set_index('a').lastA)
 b=pd.read_parquet(private('known'))
 old=b[b.a.isin(d.a)]
 k=q[q.pre][list(old)].merge(old,on=list(old),how='outer',indicator=True,validate='one_to_one')
 assert k._merge.eq('both').all()
 printlog('old links verified',len(k),'new links',len(q)-len(k))
 q.to_parquet(private('preall'),index=False)
 return q
def setup(a,k,until):
 d=a.d.copy();q=k[k.a.isin(d.a)]
 if until=='departure':q=q[q.pre]
 if until=='three':q=q[q.pre|(q.first_t<=-3)]
 if until=='coauthor':q=q[q.pre|~q.own]
 q=q.copy();row=pd.Series(d.index,index=d.a)
 q['rowid']=q.a.map(row)
 M=a.pre[0].shape
 def rel(x):return csr_matrix((np.ones(len(x),dtype=np.int32),(x.rowid,x.family)),shape=M)
 old=a.affil[a.affil.old]
 formerly=rel(old.assign(rowid=old.a.map(row)))
 local=q[q.rprimary.values==d.p0.values[q.rowid]]
 d['clearalt']=~d.a.isin(local.loc[~np.array(formerly[local.rowid.values,local.family.values]).ravel().astype(bool),'a'])
 d['nolocalpartners']=~d.a.isin(local.loc[~local.own,'a'])
 d['profiled_alts']=d.n_unlinked>1e-6
 d['bothvisible']=d['profiled_alts']&(d.fit>1e-6)
 d['posprof']=d.fit>1e-6
 for i,kind in enumerate(['personal','coauthor']):
  ar=rel(q[q.own==(i==0)])
  if until=='departure':assert (ar!=a.pre[i]).nnz==0
  a.pre[i]=ar
  d[kind]=np.asarray(ar.multiply(a.togroup).sum(1)).ravel()>0
 d['linked']=d.personal|d.coauthor
 d['lt']=d.personal.astype(int)+2*d.coauthor.astype(int)
 assert (d.linked>=a.d.linked).all()
 a.d=d
def run():
 q=make()
 rows=[];hubs=[];qa=[];tests=[]
 for pool in ['main','second']:
  for until in (['departure','coauthor','three','all'] if pool=='main'else['departure','all']):
   a=Study(pool);original=a.d.copy();setup(a,q,until)
   d=a.d
   legal=~d.identifier
   orig=~original.linked
   qa.append(dict(pool=pool,end=until,n=len(d),non_O=legal.sum(),linked_dest_all=int(d.linked.sum()),linked_dest_nonO=int((d.linked&legal).sum()),new_links_A=int((d.linked&orig&d.S.eq(1)).sum()),new_links_D=int((d.linked&orig&d.S.eq(0)).sum()),clear_local=int((d.clearalt&~d.linked).sum())))
   if until=='departure':
    assert d.linked.equals(original.linked)
   sub=[('all','',{})]
   if until in ('departure','all'):
    sub+= [('clear_alt','clearalt',{}),('no_local_partners','nolocalpartners',{}),('positive','posprof',{}),('positive_alternatives','bothvisible',{}),('size_bands','',dict(scheme_id='Fb')),('site','',dict(rule='site'))]
   for name,ss,cfg in sub:
    tag='link_'+until+'_'+name
    if until=='departure'and name=='all':z=optget('joint',pool)
    else:z=a.outcome(tag,sub=ss,**cfg,sweeps=14000)
    r=c1stat(d,z,extrainfo=True)
    rows.append(dict(pool=pool,end=until,selection=name,**r))
    if name=='all':
     if until=='departure':e0=optget('unlinked',pool)
     else:e0=a.outcome(tag+'_none',professional=False,sweeps=12000)
     assert np.array_equal(e0.keep,z.keep)
     tests.append(dict(pool=pool,end=until,test='added_fit',**c1diff(d,z,e0)))
   for rule in (rules if until=='all' and pool=='main'else['identifier']):
    tag='link_h_'+until+'_'+rule
    ref=optget('hub_joint'+(''if rule=='identifier'else '_'+rule),pool)
    if until=='departure':z=ref
    else:z=a.outcome(tag,rule=rule,scheme_id='D',scope='fig4',links='preserve',sweeps=15500)
    g,_,_=hubstat(d,z,plus=True)
    hubs.append(dict(pool=pool,end=until,boundary=rule,**g))
    if until!='departure':tests.append(dict(pool=pool,end=until,test='vs_predeparture_'+rule,**hubdiff(d,z,ref)))
   for tab,name in [(rows,'local'),(hubs,'hub'),(qa,'audit'),(tests,'contrasts')]:csvout(tab,'prior_window_'+name)
if __name__=='__main__':run()
