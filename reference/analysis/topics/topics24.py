"""Create pre-departure personal portfolios and matched regional-group supply.
Time windows are defined relative to the first host year, not the confirmation year.
"""
from env24 import *
import duckdb
from numba import njit
def people():
 d=pd.concat([load('main'),load('second')])
 idx=d[['index0','firstH','lastA','p0']]
 db=duckdb.connect();db.execute("set threads=4")
 db.register('keepers',idx)
 x=db.sql(f"""select index0,yr,wid,topic,team,r,recovered,firstH,lastA,p0
 from read_parquet('{WORK}/focal/*.pq') join keepers using(index0) where yr between firstH-5 and firstH-1
 order by index0,yr,wid""").df()
 db.close()
 printlog('pre papers, authors, dupes, untagged',len(x),x.index0.nunique(),x.duplicated(['index0','wid']).sum(),(x.topic==0).sum())
 rep=x[x.duplicated(['index0','wid'],keep=False)]
 stats=rep.groupby(['index0','wid'])[['r','topic','team','yr']].nunique()
 assert (stats[['topic','team','yr']]<=1).all().all()
 flip=x.groupby(['index0','wid']).r.transform('nunique').gt(1)
 x.loc[flip,'r']=0
 tojson('duplicate_bylines',dict(unique_pairs=len(x)-x.duplicated(['index0','wid']).sum(),additional_rows=int(x.duplicated(['index0','wid']).sum()),dup_groups=len(stats),mixed_location=int((stats.r>1).sum()),conflicting_topic=int((stats.topic>1).sum())))
 x=x.drop_duplicates(['index0','wid']).copy()
 x['spec']=(x.topic-10000).astype('int16')
 tau=pd.read_csv(top/'taxonomy.csv').set_index('topic').subfield
 y=x[x.topic>0].copy()
 y['sub']=y.topic.map(tau).astype('int16')
 y.to_parquet(private('precise'),index=False)
 x.groupby('index0').size().reset_index(name='allpapers').to_parquet(private('npaper'),index=False)
 for mode in ('main','sub','beforelast','short','home','small','pinned'):
  v=y
  if mode=='pinned':v=y[~y.recovered]
  if mode=='short':v=y[y.yr>=y.firstH-3]
  if mode=='beforelast':v=y[y.yr<y.lastA]
  if mode=='home':v=y[y.p0==y.r]
  if mode=='small':v=y[y.team<=20]
  col='sub' if mode=='sub' else 'spec'
  z=v.groupby(['index0','firstH',col],as_index=False).agg(k=('wid','size')).rename(columns={col:'spec'})
  z['papers']=z.groupby('index0').k.transform('sum')
  z['w']=z.k/z.papers
  assert np.allclose(z.groupby('index0').w.sum(),1)
  if (profile_root/'private'/('topics_'+mode+'.pq')).exists():
   u=pd.read_parquet(profile_root/'private'/('topics_'+mode+'.pq'),columns=['index0','firstH','spec','k','papers'])
   u=u[u.index0.isin(d.index0)];dx=z.merge(u,on=list(u),how='outer',indicator=True)
   if mode=='home':
    nx=dx[dx._merge.ne('both')]
    assert nx.index0.isin(rep.loc[flip[rep.index],'index0']).all()
    printlog('home-only: use unresolved region for mixed bylines on repeated authors, affects',nx.index0.nunique())
   else:assert dx._merge.eq('both').all(),(mode,len(dx[dx._merge.ne('both')]))
  z.to_parquet(private('port_'+mode),index=False)
  printlog(mode,z.index0.nunique(),'portfolios',len(z),'entries')
@njit(cache=True)
def aggregate(rows,window):
 m=1
 for pos in range(1,len(rows)):
  if rows[pos]>>33 != rows[pos-1]>>33:m+=1
 keys=np.zeros(m,np.int32);n=np.zeros((m,23),np.int32);years=np.zeros((m,23),np.int8)
 flags=np.zeros(27,np.int8); inc=np.zeros(24,np.int32)
 j=0;g=-1
 while j<len(rows):
  g+=1;group=rows[j]>>33;keys[g]=group;flags[:]=0;inc[:]=0
  while j<len(rows) and rows[j]>>33==group:
   unit=rows[j]>>5;last=0
   while j<len(rows) and rows[j]>>5==unit:
    yr=rows[j]&31;flags[yr]=1
    lo=max(0,yr-4,last);hi=min(23,yr-4+window)
    if hi>lo:inc[lo]+=1;inc[hi]-=1
    last=hi
    j+=1
  nn=0
  for t in range(23):
   nn+=inc[t];n[g,t]=nn
   for u in range(t+5-window,t+5): years[g,t]+=flags[u]
 return keys,n,years
def stock(mode,scan):
 T=WORK/'stocks'/mode;T.mkdir(exist_ok=True)
 f=read('institutions',['family'])
 fm=f.family.to_numpy('int64') if mode!='unit' else np.arange(len(f))
 assert fm.max()<2**17
 tx=pd.read_csv(top/'taxonomy.csv')
 field=np.zeros(16000,'int64')
 field[tx.topic]=tx.subfield if mode=='sub' else tx.topic-10000
 assert field.max()<8192 and field.min()>=0
 n=int(scan.external.sum()); vals=np.empty(n,'int64');p=0
 for e in scan.itertuples(index=False):
  if not e.external or (mode=='pinned' and e.supplement):continue
  a=pq.ParquetFile(WORK/'external'/('%04d.pq'%e.part)).read(use_threads=False)
  topic=field[a['topic'].to_numpy()]
  fam=fm[a['j'].to_numpy()]
  assert topic.min()>0
  x=(((topic<<17)+fam)<<33)+(a['a'].to_numpy().astype('int64')<<5)+a['y'].to_numpy()
  if mode=='small':x=x[a['small'].to_numpy()]
  vals[p:p+len(x)]=x;p+=len(x)
 vals=vals[:p];vals.sort()
 w=3 if mode=='short' else 5
 printlog('stock sorted',mode,p)
 k,n,y=aggregate(vals,w)
 del vals
 assert np.all(np.diff(k)>0)
 summ=[]
 for j in range(23):
  a=1996+j;ok=n[:,j]>0
  key=k[ok];nb=n[ok,j];ny=y[ok,j]
  assert (ny>0).all()and(ny<=w).all()
  np.savez(T/(str(a)+'.npz'),key=key,n=nb,y=ny)
  before=profile_root/'private/stock'/mode/(str(a)+'.npz')
  matched=None
  if before.is_file():
   with np.load(before)as b:matched=bool(np.array_equal(b['key'],key) and np.array_equal(b['n'],nb)and np.array_equal(b['y'],ny))
   assert matched,(mode,a)
  summ.append(dict(window=a,mode=mode,ncomb=len(nb),qualified=((nb>=3)&(ny>=2)).sum(),same_as_earlier_stock=matched))
 csvout(summ,'stock_'+mode)
 printlog('checked',mode,len(k),'stock keys')
def audit():
 s=inputs('topic_inputs')
 p=profile_root/'qa/scan.csv'
 if p.is_file():
  t=pd.read_csv(p)
  for col in ('part','works','bad_field','supplement','profile'):assert np.array_equal(t[col],s[col]),col
  assert (t.external-s.external).min()>=0 and (t.external-s.external).sum()==7
 return s
if __name__=='__main__':
 s=audit()
 for mode in sys.argv[1:] or ['profiles','main','sub','pinned','small','unit','short']:
  if mode=='profiles':people()
  else:stock(mode,s)
