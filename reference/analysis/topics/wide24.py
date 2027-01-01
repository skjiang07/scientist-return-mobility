"""Identification regions with missing end location for returnees of known start.

One fixed assignment law on the expanded sample: preserve the entire bundle of
mapped destination groups, prior contacts, and topic match, even when L has more
than one plausible region. Vary only which SINGLE geographical label is counted
for each L bundle, consistently for the factual placement and all other people.
Old IDs are fixed as in the main unambiguous sample. Includes a check that
reproduces complete-case results. This does not cover missing origins.
"""
import duckdb
from stats24 import *
from score24 import score
def extended_links(d,e):
 # Archived step 09 constructs the papers part of previous links only for placed cases.
 # Build it for EVERY confirmed returnee with a known start. Compare every main-sample link.
 db=duckdb.connect();db.execute('set threads=4')
 db.register("home",d[['a','L','lastA']])
 db.execute(f"""
 create temp table selected as select h.a,w.wid,max(w.team) team from home h
   join read_parquet('{PEOPLE}/paper_list.pq') w using(a)
   where w.y<=h.lastA and w.y<=h.L-2 group by all having max(w.team)<=50;
 create temp table shared as select * from read_parquet('{PEOPLE}/paper_authors/*.pq') semi join selected using (wid)
 """)
 n=db.sql("select count(*) from selected anti join shared using(wid)").fetchone()[0]
 assert n==0
 b=db.sql(f"""select distinct a,i,own from (
    select s.a,c.i,c.j=s.a as own from selected s join shared c using(wid) where c.i>0
    union all select v.a,v.i,true from read_parquet('{PEOPLE}/institution_years.pq') v join home h using(a)
    where v.y<=h.lastA)""").df()
 db.close()
 prev=b.merge(e[['i','family']],on='i',validate='many_to_one')[['a','family','own']].drop_duplicates()
 old=pd.read_parquet(private('known'))
 good=d[d.p1>0].a
 new=d[d.p1==0].a
 assert not old.loc[~old.own,'a'].isin(new).any()
 test=prev[prev.a.isin(good)].merge(old[old.a.isin(good)],on=['a','family','own'],how='outer',indicator=True,validate='one_to_one')
 assert test._merge.eq('both').all()
 audit=dict(full_link_rows_verified=len(test),new_cases=len(new),added_coauthor_cases=int(prev.loc[~prev.own&prev.a.isin(new),'a'].nunique()),prev_missing_new_coauthor_cases=int(old.loc[~old.own&old.a.isin(new),'a'].nunique()),unmatched_full_rows=0)
 printlog('extended links',audit)
 tojson('wide_coauthor_check',audit)
 prev.to_parquet(private('known_wide'),index=False)
 return prev
def prepare():
 m=read('movers').query('B<=2014 and p0>0')
 d=pub.returns(m).merge(read('person_index',['index0','a']),on='a',validate='one_to_one')
 x=pub.institutions(d);e=read('institutions')
 assert len(d)==13035
 # Domestic regions of all mapped L affiliations. Drop outside-country IDs from fit.
 x=x[x.i.isin(e.i)].copy()
 x=x.merge(e[['i','rprimary','cc']],on='i',how='left')
 used=d.a.isin(x[x.new].a)
 assert (~used).sum()==78 and (d.loc[~used,'p1']==0).all()
 d=d[used].reset_index(drop=True);x=x[x.a.isin(d.a)].copy()
 assert x[x.new].a.nunique()==len(d)==x[x.old].a.nunique()
 assert (x[x.new].cc.values==x[x.new].a.map(d.set_index('a').orig).values).all()
 assert (x.rprimary>0).all()
 for rule in rules:d[rule]=pub.Links(d,x,rule).O
 d['S']=(d.p0==d.p1).astype(int)
 before=extended_links(d,e)
 a=x[x.new][['a','family']].drop_duplicates().merge(before,on=['a','family'])
 for c,g in [('linked',a.a.notna()),('personal',a.own),('coauthor',~a.own)]:
  d[c]=d.a.isin(a[g].a)
 assert (d.group<=d.linked).all()
 d['late']=(d.k>=6).astype(int)
 z=load().set_index('a')
 for f in ['S','linked','personal','coauthor','identifier','group','site','p0','p1','B','k']:
  assert np.array_equal(d.set_index('a').loc[z.index,f],z[f]),f
 v=read('confirmed_years')
 v=d.merge(v,on='a')
 prev=v[(v.y==v.L-1)&(v.c==v.a0)&(v.r>0)]
 assert prev.a.is_unique
 d['prevreg']=d.a.map(prev.set_index('a').r).fillna(0).astype(int)
 d.to_parquet(private('people_wide'),index=False)
 x.to_parquet(private('inst_wide'),index=False)
 # Use the same five year topic profiles as for the complete cases.
 db=duckdb.connect();db.execute('set threads=4')
 db.register('selected',d[['index0','firstH']])
 v=db.sql(f"""select distinct index0, firstH, wid, topic-10000 spec
   from read_parquet('{WORK}/focal/*.pq') join selected using(index0)
   where yr between firstH - 5 and firstH - 1 and topic>0""").df()
 assert not v.duplicated(['index0','wid']).any()
 t=v.groupby(['index0','firstH','spec'],as_index=False).size().rename(columns={'size':'k'})
 t['papers']=t.groupby('index0').k.transform('sum')
 t['w']=t.k/t.papers
 t.to_parquet(private('port_wide'),index=False)
 printlog('wide total',len(d),'profiled',t.index0.nunique(),'has O unplaced',((d.p1==0)&d.identifier).sum())
 score('wide','main')
 a=Study('wide')
 vs=Study('main')
 for f in ['n_local','w_local','papers','fit','lt']:
  assert np.allclose(a.d.set_index('a').loc[z.index,f],vs.d[f]),f
 assert (a.d.papers>0).all()
 printlog('matched known, counts and valid profiles',len(a.d))
if __name__=='__main__' and 'prep' in sys.argv:prepare()

def options(a):
 d=a.d
 if a.pool=='main':
  return [np.array([p]) for p in d.p1.values],np.zeros(len(d),bool)
 x=a.affil
 val=x[x.new].groupby('a').rprimary.unique()
 sets=[np.array(sorted(val[t]))for t in d.a.values]
 full=pub.institutions(d)
 miss=d.a.isin(full.loc[full.new&~full.i.isin(x.i),'a']).values
 assert np.array_equal([p[0] if len(p)==1 else 0 for p in [r if not m else np.array([0]) for r,m in zip(sets,miss)]],d.p1.values)
 return sets,miss
def bounds(a,tag,sw=12000):
 d=a.d;N=len(d)
 tar=tag.startswith('hub')
 label='hub' if tar else 'unlinked'
 arms=['DELTA','A_GAP','H','U']if tar else ['X','A']
 par=set_hub()[tag] if tar else set_c1()[tag]
 pars=dict(rule='identifier',links='bar',professional=True,scheme_id='F');pars.update(par)
 rule=pars['rule'];links=pars['links'];fit=pars['professional']
 pool=~d[rule]
 if links=='bar':pool&=~d.linked
 keys=scheme[pars['scheme_id']]
 sets,miss=options(a)
 out=['even','prefer_Lm1','one_of_min','one_of_max','allow_offmap_min','allow_offmap_max','free_min','free_max','known_only']
 numerator=np.zeros((N,len(arms),len(out)))
 denom=np.zeros(N)
 w=np.ones((N,len(arms)))
 if tar:
  b=balance(d)
  denom[b.index]=b.weight*b.h0
  w[:,:]=0
  w[b.index]=np.array([b.weight*(2*b.h0.astype(float)-1),b.weight*(2*b.h0.astype(float)-1),b.weight*b.h0,b.weight*(1-b.h0)]).T
  take=np.isin(np.arange(N),b.index)
 else:take=np.zeros(N,bool)
 true=d.p1.to_numpy();prev=d.prevreg.values if 'prevreg'in d else true
 nchange=0;nb=0;nc=0
 for block,sub in d[pool].groupby(keys):
  ids=sub.index.to_numpy();n=len(ids)
  if not tar and n<2:continue
  if tar and np.all(w[ids]==0):continue
  if not tar:take[ids]=True;denom[ids]=1.
  pair=a.pair(ids,rule)
  ok=a.allowed(pair,links,fit)
  # Only p0 and the affiliation bundle are used by ok. No dependence on the label of a multi-region destination.
  sol=solve(ok,pair[4],fingerprint(9034,block,rule),sw)
  p=sol['p']
  # Single label g per column for every row. B = I - probability with rows indexed by people.
  op=np.eye(n)-p
  reg,inv=np.unique(sub.p0.values,return_inverse=True)
  oc=(reg[:,None]==sub.p0.values[None,:]).astype(float)
  # Phi[h,g,j] sums the outcome's weights over all people whose origin is region g.
  coeff=np.stack([(oc*w[ids,h][None,:])@(np.eye(n) if h==1 else op) for h in range(len(arms))])
  phi=np.pad(coeff,((0,0),(0,1),(0,0)))
  loc={k:i for i,k in enumerate(reg)}
  for j,idx in enumerate(ids):
   if true[idx]>0:
    numerator[idx]=phi[:,loc.get(true[idx],-1),j,None]
   else:
    options_j=sets[idx];pos=[loc.get(v,-1)for v in options_j]
    mat=phi[:,pos,j]
    even=mat.mean(axis=1)
    prevv=phi[:,loc.get(prev[idx],-1),j]if prev[idx] in options_j else even
    anyv=phi[:,:,j];compatible=anyv if miss[idx]else mat
    numerator[idx]=np.stack([even,prevv,mat.min(axis=1),mat.max(axis=1),compatible.min(axis=1),compatible.max(axis=1),anyv.min(axis=1),anyv.max(axis=1),np.zeros(len(arms))],axis=1)
    nchange+=int(np.ptp(mat[0])>1e-12);nc+=1;nb+=int(prev[idx] in options_j)
  if not tar:
   assert abs(numerator[ids,0,-1].sum() - (np.trace(pair[4])-np.sum(p*pair[4])))<1e-7
  else:
   assert np.max(abs((numerator[ids,0]-numerator[ids,2]+numerator[ids,3])[:,:2]))<1e-7
 result=[]
 for h,goal in enumerate(arms):
  vals=numerator[:,h]
  assert np.all(vals[:,6]<=vals[:,4]+1e-9)and np.all(vals[:,4]<=vals[:,2]+1e-9)and np.all(vals[:,2]<=vals[:,0]+1e-9)
  assert np.all(vals[:,0]<=vals[:,3]+1e-9)and np.all(vals[:,3]<=vals[:,5]+1e-9)and np.all(vals[:,5]<=vals[:,7]+1e-9)
  for r,nm in enumerate(out):
   if a.pool=='main'and r:continue
   assert np.all(np.abs(vals[~take,r])<1e-7)
   z=stat(d.orig[take],vals[take,r],denom[take],100)
   result.append(dict(pool=a.pool,tag=tag,target=goal,scenario=nm,n=take.sum(),cells=d.loc[take,keys].drop_duplicates().shape[0],weight=denom.sum(),unknown=np.sum(take&(true==0)),unknown_free=np.sum(take&(true==0)&pool.values),options_matter_primary=nchange,earlier_end_available=nb,**z))
 if a.pool=='main':
  base=optget(tag)
  ref=(hubstat(d,base)[0] if tar else c1stat(d,base))['value']
  assert abs(ref-result[0]['value'])<.00001,(tag,ref,result[0]['value'])
 printlog(a.pool,tag,take.sum(),nc,nchange,'equal, strict, compatible, free',np.round([r['value']for r in result if r['target']==arms[0]],3))
 return result
def run():
 out=[]
 for pool in ['main','wide']:
  a=Study(pool)
  for tag in ['joint','hub_joint']+(['unlinked','hub_initial','status_joint','hub_joint_group','hub_joint_site'] if pool=='wide'else []):
   out+=bounds(a,tag,45000 if tag in ('joint','hub_joint')else 12000)
   csvout(out,'wide_location')
if __name__=='__main__' and 'bounds' in sys.argv:run()
