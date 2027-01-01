"""Later professional portfolios. Focal and stock windows close at L−2
(the year before either of the two consecutive years confirming a return).
These are exploratory because people can anticipate their return.
"""
import duckdb
from stats24 import *
from topics24 import aggregate
from score24 import score
from later_links24 import setup
def latest():
 # Use 2013-2022 from an overlapping stock window, check 2013-2017.
 first=2013
 earlier=inputs('topic_inputs');later=inputs('later_inputs')
 assert (earlier[['part','works','sha256_work','sha256_topic']]==later[['part','works','sha256_work','sha256_topic']]).all().all()
 total=int(earlier.external.sum()+later.external.sum())
 buf=np.empty(total,'int64');fm=read('institutions',['family']).family.to_numpy('int64')
 p=0
 for folder,count in [(WORK,earlier),(WORK/'later',later)]:
  for e in count.itertuples(index=False):
   if e.external<=0:continue
   v=pq.ParquetFile(folder/'external'/('%04d.pq'%e.part)).read(use_threads=False)
   t=v['y'].to_numpy().astype('int64')+1991-first
   ok=t>=0
   if not ok.any():continue
   pkey=(v['topic'].to_numpy().astype('int64')[ok]-10000)
   u=fm[v['j'].to_numpy()[ok]]
   seq=(((pkey<<17)+u)<<33)+(v['a'].to_numpy().astype('int64')[ok]<<5)+t[ok]
   buf[p:p+len(seq)]=seq;p+=len(seq)
 b=buf[:p];b.sort()
 printlog('Later stock',p)
 key,n,ny=aggregate(b,5)
 summ=[]
 for j in range(6):
  year=2018+j
  mask=n[:,j]>0
  path=WORK/'stocks/main'/(str(year)+'.npz')
  comp=dict(key=key[mask],n=n[mask,j],y=ny[mask,j])
  if j==0:
   with np.load(path)as f:
    for c in comp:assert np.array_equal(comp[c],f[c])
  else:np.savez(path,**comp)
  summ.append(dict(end_exclusive=year,n_cells=mask.sum(),active=((n[:,j]>=3)&(ny[:,j]>=2)).sum(),overlap_ok=True if j==0 else None))
 csvout(summ,'later_stock')
def profiles():
 d=pd.concat([load('main'),load('second')],ignore_index=True)
 idx=d[['index0','a0','L','firstH']]
 db=duckdb.connect()
 db.execute('set threads=4')
 db.register('kept',idx)
 z=db.sql(f"""select index0, wid, yr, topic-10000 as spec, L, a0, firstH, min(cid) as nearc, max(cid) as farc from
 read_parquet('{WORK}/focal/*.pq') join kept using(index0) where yr between L-6 and L-2 and topic>0 group by all""").df()
 db.close()
 assert not z.duplicated(['index0','wid']).any()
 old=pd.read_parquet(private('port_main'))
 old['firstH']=old.index0.map(d.set_index('index0').L)-1
 old.to_parquet(private('port_supply_now'),index=False)
 for mode,part in [('both_now',z),('abroad_now',z[(z.nearc>0)&(z.nearc==z.farc)&(z.nearc!=z.a0)&(z.yr>=z.firstH)])]:
  t=part.groupby(['index0','L','spec'],as_index=False).size().rename(columns={'size':'k'})
  t['papers']=t.groupby('index0').k.transform('sum');t['w']=t.k/t.papers
  t['firstH']=t.L-1
  t.drop(columns='L').to_parquet(private('port_'+mode),index=False)
  printlog('profile',mode,t.index0.nunique(),len(t))
def score_all():
 for key in ['supply_now','both_now','abroad_now']:
  for pool in ['main','second']:score(pool,key)
def run():
 links=pd.read_parquet(private('preall'))
 rr=[];hh=[];prof=[];comp=[]
 for pool in ['main','second']:
  for win in ['departure','all']:
   a=Study(pool);setup(a,links,win)
   for mode in ['supply_now','both_now','abroad_now']:
    label='refresh_'+win+'_'+mode
    f=score_file(pool,mode)
    idx=a.idx.diagonal()-1
    t=f['score'][idx]
    # Actual and reference have the same temporal window for each individual.
    for keep in [False,True]:
     tag=label+('_fit'if keep else '_links')
     z=a.outcome(tag,mode=mode,professional=keep,sweeps=14000)
     if not keep:ref=z
     else:
      assert (z.keep==ref.keep).all()
      comp.append(dict(pool=pool,until=win,mode=mode,**c1diff(a.d,z,ref)))
     s=c1stat(a.d,z)
     rr.append(dict(pool=pool,until=win,mode=mode,fit_fixed=keep,**s))
    x=z.keep.to_numpy()
    prof.append(dict(pool=pool,until=win,mode=mode,profiles=int((f['papers']>0).sum()),available=len(t),matched_n=x.sum(),median=float(np.median(f['papers'][x])),fit0=100*(t[x]<=0).mean(),fit1=100*(t[x]>=1).mean(),prior_share=100*a.d.loc[x,'fit'].mean(),updated_share=100*t[x].mean()))
    tag=label+'_hub'
    zz=a.outcome(tag,mode=mode,scope='fig4',links='preserve',scheme_id='D',sweeps=13500)
    ans=hubstat(a.d,zz,plus=True)[0]
    hh.append(dict(pool=pool,until=win,mode=mode,**ans))
    for out,name in [(prof,'coverage'),(rr,'local'),(hh,'hub'),(comp,'paired')]:
     csvout(out,'update_'+name)
if __name__=='__main__':
 for job in sys.argv[1:]:
  {'stock':latest,'profiles':profiles,'scores':score_all,'run':run}[job]()
