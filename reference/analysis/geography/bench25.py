"""Opportunity references with pre-observed activity, not realized return counts.
Field stocks and historical topic weights benchmark conditional destination sorting.
"""
from base25 import *
from scipy.sparse import csr_matrix
def individual(d):
 inst=read('institutions',['i','family','cc','rprimary']);keys=inst.groupby('family').agg(r=('rprimary','first'),n=('rprimary','nunique'))
 assert keys.n.max()==1 and (keys.index==np.arange(len(keys))).all()
 nreg=max(rc())+1
 nr=len(d)
 output={key: np.zeros((nr,nreg),np.float32) for key in ['topic_groups','topic_intensity','no_prior_groups']}
 prev=read('links_before').merge(inst,on='i')[['a','family']].drop_duplicates()
 prev=prev[prev.a.isin(d.a)]
 instold=pub.institutions(d)
 u=instold[instold.old][['a','family']].drop_duplicates()
 co=pd.concat([u,prev]).drop_duplicates()
 assert (co.family>=0).all()
 pno=d.a.isin(instold.loc[instold.new].merge(co,on=['a','family']).a)
 profile=pd.read_parquet(private('port_main'))
 profile=profile[profile.index0.isin(d.index0)]
 assert profile.index0.nunique()==nr
 for year,dy in d.groupby('firstH'):
  q=profile[profile.firstH==year]; pidx=pd.Series(np.arange(len(dy)),index=dy.index0)
  freq=csr_matrix((q.w,(q.index0.map(pidx),q.spec)),shape=(len(dy),8192))
  with np.load(WORK/'stocks'/'main'/f'{year}.npz')as s:
   jj=s['key'];n=s['n'];ok=(n>=3)&(s['y']>=2)
  jj=jj[ok];n=n[ok]; grp=jj&131071; topic=jj>>17
  assert (grp<len(keys)).all()
  ind=(topic,grp)
  opts=csr_matrix((np.ones(len(jj)),ind),shape=(8192,len(keys)))
  fn=csr_matrix((np.ones(len(keys)),(np.arange(len(keys)),keys.r)),shape=(len(keys),nreg))
  y=freq@opts
  choices=y@fn
  output['topic_groups'][dy.index]=choices.toarray()
  ix=co[co.a.isin(dy.a)];pos=pd.Series(np.arange(len(dy)),index=dy.a)
  m=csr_matrix((np.ones(len(ix)),(ix.a.map(pos),ix.family)),shape=y.shape)
  restricted=(y-y.multiply(m))@fn
  output['no_prior_groups'][dy.index]=restricted.toarray()
  volume=csr_matrix((n.astype(float),ind),shape=opts.shape)
  output['topic_intensity'][dy.index]=((freq@volume)@fn).toarray()
  printlog('professional reference',year,len(dy))
 return output,pno
def addstats(y,pool,q,results):
 def cal(tag,g,mask,obs,prob):
  vv=np.isfinite(prob) & mask
  if not np.any(vv):return
  u=np.asarray(obs,float)[vv]
  v=np.asarray(prob,float)[vv]
  results.append(dict(pool=pool,reference=q,scope=tag,eligible=np.sum(mask),n=vv.sum(),actual=100*u.mean(),expected=100*v.mean(),**avg(g[vv],u-v)))
 g=y.orig.values;h=y.h1.to_numpy();active=y.prob.to_numpy()
 allrows=np.ones(len(y),bool)
 for hemi in [0,1]:
  key=['UD','HD'][hemi]
  eligible=y.D.to_numpy()&(y.h0.to_numpy()==hemi)
  cal(key,g,eligible,h,active)
  if q in ('topic_groups','topic_intensity','no_prior_groups','field','external_field'):
   cal(key+'_no_prelink',g,eligible&~y.seen.to_numpy(),h,active)
   cal(key+'_both_sides',g,eligible&(active>1e-8)&(active<1-1e-8),h,active)
   cal(key+'_common',g,eligible&y.joint.to_numpy(),h,active)
 cal('D',g,y.D.values,h,active)
 cal('all',g,allrows,h,y.ref.to_numpy())
 cal('O_fixed',g,allrows,h,np.where(y.O,y.h0,y.ref))
 cal('S_fixed',g,allrows,h,np.where(y.S,y.h0,active))
 ok=y.D.values&np.isfinite(active)
 h0=y.h0.values[ok];delta=(h[ok]-active[ok])
 u=1-h0
 if h0.sum()>2 and u.sum()>2:
  results.append(dict(pool=pool,reference=q,scope='UD_minus_HD',eligible=int(y.D.sum()),n=ok.sum(),actual=100*(np.average(h[ok],weights=u)-np.average(h[ok],weights=h0)),expected=100*(np.average(active[ok],weights=u)-np.average(active[ok],weights=h0)),**sdif(g[ok],u*delta,u,h0*delta,h0)))
def calc(pool,d,topic,seen,globaldata,own,results,dc):
 d=d.copy().reset_index(drop=True)
 d['seen']=seen
 series={}
 for c,g in d.groupby(CP):
  h=globaldata['map'][c];ids=h.r.to_numpy();gp=g.index.to_numpy()
  n=len(g);j=len(ids)
  hh=h.hub.to_numpy();ix=pd.Series(np.arange(j),index=ids)
  oidx=g.p0.map(ix).values;zidx=g.p1.map(ix).values
  o=np.eye(j)[oidx];z=np.eye(j)[zidx]
  temp=own[own.a.isin(g.a)]
  temp=temp[(temp.y<temp.B)&(temp.y>=temp.B-5)&temp.r.isin(ids)]
  pos=pd.Series(np.arange(n),index=g.a)
  frows=g.field.to_numpy()
  seg=g.B.to_numpy()-1993
  def hist(key,f):
   u=globaldata[key]
   return (u[ids[None,:],f[:,None],seg[:,None]]-u[ids[None,:],f[:,None],seg[:,None]-5]).astype(float)
  fld=hist('stock',frows)
  good=temp[(np.right_shift(temp.fields.to_numpy(np.int64),temp.field.to_numpy(np.int64))&1)==1]
  np.add.at(fld,(good.a.map(pos).values,good.r.map(ix).values),-1)
  assert fld.min()>=0
  cand={'period':np.tile(h.n.to_numpy(),(n,1)), 'field':fld,
        'external_field':hist('external',frows),'external_all':hist('external',frows*0)}
  for name,data in topic.items():cand[name]=data[np.ix_(gp,ids)].astype(float)
  for name,mat in cand.items():
   drawn=mat.sum(1)
   probs=mat/np.where(drawn>0,drawn,np.nan)[:,None]
   notsame=mat*(1-o);den=notsame.sum(1)
   q=notsame/np.where(den>0,den,np.nan)[:,None]
   ref=probs@hh;ex=q@hh
   if name=='period':assert np.allclose(ex,g.chance,atol=1.e-8)
   if name not in series:series[name]=np.zeros((len(d),2))
   series[name][gp,:]=np.c_[ref,ex]
   # Equality of expected destination volumes is not imposed. Pair probabilities are expectations under independent draws.
   keep=(g.O.values | np.isfinite(ref))&(g.S.values|np.isfinite(ex))
   if keep.sum()<2:continue
   loc=np.where(g.S.values[:,None],o,q)
   old=np.where(g.O.values[:,None],o,probs)
   all0=np.isfinite(ref)&keep
   v={'origin':o,'O_fixed':old,'S_fixed':loc,'realized':z}
   if (keep==all0).all():v['free']=probs
   for stage,m0 in v.items():
    b=m0[keep];u0=len(b)
    assert np.isfinite(b).all()and np.allclose(b.sum(1),1)
    dc.append(dict(pool=pool,origin=c[0],period=c[1],reference=name,n=u0,stage=stage,hub=(b@hh).mean(),concentration=((b.sum(0)**2).sum()-(b**2).sum())/u0/(u0-1)))
 joint=np.all([np.isfinite(v[:,1]) for k,v in series.items() if k not in ['no_prior_groups']],axis=0)
 d['joint']=joint
 for name,b in series.items():
  y=d.assign(ref=b[:,0],prob=b[:,1])
  addstats(y,pool,name,results)
  d['D_'+name]=b[:,1];d['all_'+name]=b[:,0]
 d.to_parquet(private('cap_'+pool),index=False)
 return d
def main():
 h=ranked(active5())
 u=pd.concat([load('main'),load('second')],ignore_index=True)
 q=load('five_years')
 assert u.a.is_unique and set(q.a).issubset(u.a)
 inp,seen=individual(u)
 # The previous-cycle hub labels stay frozen, but a region that gains activity later
 # can receive probability in a rolling five-year risk set.
 universe=pd.DataFrame([(r,c[:2])for r,c in rc().items() if c[:2] in settings.ORIGINS],columns=['r','orig'])
 maps={}
 for k,v in h.groupby(CP):
  poss=universe[universe.orig==k[0]]
  maps[k]=poss.merge(v[['r','hub','n']],on='r',how='left').fillna(0)
 data={'map':maps}
 with np.load(NEW/'fields.npz')as f:
  for key in ['stock','external']:
   a=f[key];data[key]=np.concatenate([np.zeros_like(a[:,:,:1]),a.cumsum(axis=2,dtype='int32')],axis=2)
 own=pd.read_parquet(private('own_activity')).merge(u[['a','field','B']],on='a',validate='many_to_one')
 results=[];dc=[];qcompare=None
 for pool in ['main','second','five_years']:
  d=load(pool)
  ids=pd.Series(u.index,index=u.a).reindex(d.a).values
  y=calc(pool,d,{k:v[ids]for k,v in inp.items()},np.asarray(seen)[ids],data,own,results,dc)
  if pool=='five_years':
   path=Path(os.environ.get("W",S))/'lab/private/routes.pq'
   if path.is_file():
    zz=y.merge(pd.read_parquet(path,columns=['a','p0','p1','h0','h1','q']),on='a',suffixes=('','_old'),validate='one_to_one')
    assert len(zz)==len(d)
    test={col:int((zz[col]!=zz[col+'_old']).sum())for col in ['h0','h1','p0','p1']}
    qcompare=dict(n=len(d),location_mismatch=test,field_gap_percent=100*(zz.h1-zz.all_field).mean(),old_gap_percent=100*(zz.h1-zz.q).mean(),max_error=abs(zz.all_field-zz.q).max(),not_identical=int((abs(zz.all_field-zz.q)>1.e-9).sum()))
    printlog('old reference comparison',qcompare)
    tojson('archived_check',qcompare)
  printlog('benchmarks',pool)
 a=csvout(results,'benchmarks')
 print(a[(a.pool=='main') & (a.scope.isin(['UD','HD','D','UD_minus_HD']))][['scope','reference','n','actual','expected','value','lo','hi','p']].round(3).to_string(index=False))
 b=pd.DataFrame(dc)
 fr=[]
 for (pool,ref),rows in b.groupby(['pool','reference']):
  df=rows.pivot(index=['origin','period','n'],columns='stage',values=['concentration','hub']).reset_index()
  for metric in ['hub','concentration']:
   pp=df[metric]
   for num,den in [('realized','origin'),('free','origin'),('O_fixed','origin'),('S_fixed','O_fixed'),('realized','S_fixed'),('realized','O_fixed')]:
    if pp[num].isna().any():continue
    n=df.n.to_numpy();g=df.origin
    fr.append(dict(pool=pool,reference=ref,metric=metric,n=n.sum(),num=num,den=den,source=100*np.average(pp[den],weights=n),target=100*np.average(pp[num],weights=n),**avg(g,pp[num]-pp[den],n)))
 csvout(fr,'stages')
if __name__=='__main__':main()
