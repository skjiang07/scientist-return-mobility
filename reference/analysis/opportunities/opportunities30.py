"""Rebuild pre-move local topic coverage with direct set operations. No new human votes in this branch."""
from supply24 import *
import os,collections
R=Path(os.environ['R']);ET=R/'table'
def tab(rows,name):
 pd.DataFrame(rows).to_csv(ET/(name+'.csv'),index=False,float_format='%.12g')
def altcounts():
 # For each scientist calculate distinct local organisations (never individual jobs).
 freq=pd.read_parquet(private('port_main'))
 f=freq.groupby('index0');weights=f.apply(lambda q:list(zip(q.spec.astype(int),q.w)),include_groups=False).to_dict()
 e=read('institutions',['family','rprimary'])
 assert e.family.min()==0 and e.family.max()+1==e.family.nunique()
 fr=e.groupby('family').rprimary.first().sort_index().to_numpy()
 prev=pd.read_parquet(private('known')).groupby('a').family.agg(set).to_dict()
 dfs={}
 for pool in ['main','second']:
  d=load(pool)
  orig=pd.read_parquet(private('opps_'+pool))
  assert np.array_equal(d.index,orig.rowid)
  d=d.join(orig.drop(columns='rowid'))
  x=pd.read_parquet(private('inst_'+pool))
  own=x[x.old].groupby('a').family.agg(set).to_dict()
  new=x[x.new].groupby('a').family.agg(set).to_dict()
  mat=[];checks=0
  for y,g in d.groupby('firstH'):
   needed={(int(k),int(z.p0)) for z in g.itertuples()for k,w in weights[z.index0]}
   lookup=defaultdict(set)
   with np.load(WORK/'stocks/main'/(str(y)+'.npz'))as info:
    ok=(info['n']>=3)&(info['y']>=2)
    t=info['key'][ok];idx=t&131071;topic=t>>17
    # Keep only the needed local topic entries to minimise memory use.
    base=topic.astype('int64')*2**32+fr[idx].astype('int64')
    choices=np.array([int(k)*2**32+int(a)for k,a in needed],np.int64)
    matches=np.isin(base,choices,kind='sort')
    for spc,un,reg in zip(topic[matches],idx[matches],fr[idx[matches]]):
     lookup[(int(spc),int(reg))].add(int(un))
   for z in g.itertuples():
    known=prev.get(z.a,set());former=own[z.a]
    matches=set();strong=set();distinct=coverage=check=cover2=0.;other_found=set();maxw=0
    for s,w in weights[z.index0]:
     units=lookup[s,z.p0]
     eligible=units-known
     check+=w*len(units-former)
     distinct+=w*len(eligible);coverage+=w*(len(eligible)>0)
     cover2+=w*(len(eligible)>1)
     matches.update(eligible);other_found.update(eligible-new[z.a])
     if len(eligible)>1:strong.update(eligible)
     maxw=max(maxw,w)
    assert abs(check-z.n_local)<1.e-6 and abs(distinct-z.n_unlinked)<1.e-6 and abs(coverage-z.w_unlinked)<1e-6
    checks+=1
    mat.append(dict(ix=z.Index,at_least_one=int(len(matches)>=1),at_least_two=int(len(matches)>=2),same_topic_two=int(len(strong)>1),matched_count=len(matches),coverage=coverage,coverage_two=cover2,noteventual=int(bool(other_found)),oldmissing=int(not former.issubset(known))))
  ext=pd.DataFrame(mat).set_index('ix').sort_index()
  d=d.join(ext)
  assert d.at_least_one.notna().all() and d.oldmissing.sum()==0
  d['routeA']=(d.S==1)&(~d.identifier)
  d['any_linked']=d.linked.astype(int)
  d['n_org']=d.number_group
  one1=np.ones(len(d),bool)
  for side in ['old','new']:one1 &= d.a.map(x[x[side]].groupby('a').i.nunique()).values==1
  d['oneone']=one1
  for k in ['number','size','number_group','size_group','n_unlinked','matched_count']:d['log_'+k]=np.log1p(d[k])
  d['logpapers']=d.index0.map(f.papers.max()).map(np.log1p)
  d['logtopics']=d.index0.map(f.size()).map(np.log1p)
  d['logcareer']=np.log1p(d.age.clip(0,40))
  assert d[['logpapers','logtopics']].notna().all(axis=None)
  d.to_parquet(R/'private'/('exposure_'+pool+'.pq'),index=False)
  printlog(pool,'direct overlap checks',checks,'actual group omitted',int(d.noteventual.sum()),'missing old link',int(d.oldmissing.sum()))
  dfs[pool]=d
 return dfs
from collections import defaultdict
def designs(d):
 # Restrict to comparable strata before balancing. Counts are never functions of realised return.
 x=d[(~d.linked)&(~d.identifier)]
 use=x.groupby(scheme['Fb']).a.transform('size')>=2
 selected=d.index.isin(x[use].index)
 return [('domain',KD,None),('field',K,None),('one_ID',KD,d.oneone),('range_count',KD,ranges(d,['number'])),('range_both',KD,ranges(d,['number','size'])),('bands_both',KD+['number_band','size_band'],None),('field_bands',K+['number_band','size_band'],None),('fig2_pool',KD,selected)]
def summarise(dfs):
 summary=[];results=[];adj=[];by=[]
 for pool,d in dfs.items():
  raw=pd.read_csv(Path(os.environ['F24'])/'table'/(pool+'_opportunity.csv'))
  for typ,keys,subset in designs(d):
   b=balance(d,keys,subset);h=b.h0==1;w=b.weight;c=b.orig
   header=dict(pool=pool,design=typ,n=len(b),in_hub=int(h.sum()),countries=c.nunique(),strata=b.stratum.nunique(),arm_mass=w.sum()/2)
   summary.append(header)
   if not len(b):continue
   printlog('balance',typ,len(b),header['countries'],round(header['arm_mass'],1))
   for item in ['at_least_one','at_least_two','same_topic_two','coverage','coverage_two','matched_count','n_unlinked','noteventual','routeA','number','size']:
    if typ not in ['domain','field','bands_both'] and item not in ['at_least_one','same_topic_two','coverage','routeA']:continue
    scale=1 if item in ['n_unlinked','matched_count','number','size'] else 100
    r=scale*b[item].astype(float)
    ss=stat(c,2*w*r*(2*h.astype(float)-1),w,wild=(c.nunique()>=6 and len(b)>=80))
    H=np.average(r[h],weights=w[h]);U=np.average(r[~h],weights=w[~h]);v=H-U
    assert abs(ss['value']-v)<1.e-8
    if typ=='domain' and item in ['at_least_one','n_unlinked','coverage']:
     meas,how,fac={'at_least_one':('n_unlinked','has',1),'n_unlinked':('n_unlinked','mean',1),'coverage':('w_unlinked','mean',100)}[item]
     old=raw.query("design=='all' & item==@meas & statistic==@how").iloc[0]
     np.testing.assert_allclose([v,H,U],[old.value*fac,old.H*fac,old.U*fac],atol=1.e-6)
    x=pd.DataFrame(dict(orig=c,neg=2*w*(2*h.astype(float)-1)*r,mass=w)).groupby('orig').sum()
    direction=(x.neg/x.mass)
    results.append(dict(**header,item=item,H=H,U=U,scale=scale,pos=int((direction>1.e-8).sum()),neg=int((direction< -1.e-8).sum()),**ss))
    if item in ['at_least_one','same_topic_two']and typ=='domain':
     for col in ['orig','period','dom']:
      for value,y in b.groupby(col):
       if y.h0.nunique()!=2:continue
       q=y.h0==1;p=y.weight
       m=np.average(r.loc[y.index][q],weights=p[q]);n=np.average(r.loc[y.index][~q],weights=p[~q])
       by.append(dict(pool=pool,measure=item,dimension=col,group=value,N=len(y),hub=m,nonhub=n,diff=m-n))
   if typ in ('domain','field','one_ID'):
    for name,cols in [('id',['log_number','log_size']),('group',['log_number_group','log_size_group']),('profile',['log_number_group','log_size_group','logpapers','logtopics','logcareer'])]:
     if typ=='one_ID'and name!='id':continue
     for item in ['at_least_one','same_topic_two','coverage','routeA']:
      y=b[item].astype(float)
      out=model(b,y,cols)
      adj.append(dict(pool=pool,design=typ,outcome=item,adjust=name,**out))
   tab(summary,'coverage');tab(results,'opportunities');tab(adj,'adjusted');tab(by,'exposure_subgroups')
if __name__=='__main__':
 dfs=altcounts()if len(sys.argv)<2 else {p:pd.read_parquet(R/'private'/('exposure_'+p+'.pq'))for p in ['main','second']}
 summarise(dfs)
