from exact24 import *
from functools import lru_cache
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist
T0=['orig','period'];K=T0+['field'];KD=T0+['dom']
scheme={'F':K,'D':KD,'Fh':K+['h0'],'Dh':KD+['h0'],'Fb':K+['h0','number_band','size_band'],'Fm':K+['h0','number_half','size_half'],'Ry':KD+['lband'],'Fy':K+['lband'],'Fa':K+['agebin'],'Fyear':K+['firstH'],'Fhost':K+['host']}
def fingerprint(*args):return int(hashlib.sha256(str(args).encode()).hexdigest()[:8],16)
def bfit(s,way='quartile'):
 if way=='exact':return np.round(s*1e6).astype('int32')
 if way=='binary':return (s>0).astype('int16')
 if way=='cos':return np.ceil(s*10-1e-6).astype('int16')
 if way=='none':return np.zeros_like(s,dtype='int16')
 n={'quartile':4,'decile':10,'half':2,'fine':20}[way]
 return np.where(s>=1-1e-7,n+1,np.ceil(n*s-1e-6)).astype('int16')
@lru_cache(maxsize=4)
def score_file(pool,mode):
 file=WORK/'scores'/(pool+'_'+mode+'.npz')
 with np.load(file)as x:return {k:x[k]for k in x.files}
class Study:
 def __init__(self,pool):
  self.pool=pool
  d=load(pool)
  x=pd.read_parquet(private('inst_'+pool));n=len(d)
  self.n=n;self.affil=x;self.rules={k:pub.Links(d,x,k) for k in rules}
  k=pd.read_parquet(private('known_wide' if pool=='wide' else 'known'))
  k=k[k.a.isin(d.a)].copy()
  who=pd.Series(d.index,index=d.a)
  nf=int(read('institutions',['family']).family.max())+1
  def rel(t):
   return csr_matrix((np.ones(len(t),'int32'),(who[t.a].values,t.family.values)),shape=(n,nf))
  self.togroup=rel(x[x.new]); self.pre=[rel(k[k.own]),rel(k[~k.own])]
  self.dest,self.origin=[self.centre(x[x[t]],who)for t in ['new','old']]
  M=score_file(pool,'main')
  self.idx=csr_matrix((np.arange(len(M['ii']),dtype='int32')+1,(M['ii'],M['jj'])),shape=(n,n))
  self.n=n
  dv=pd.read_parquet(private('opps_'+pool));assert np.array_equal(dv.rowid,d.index)
  d=d.join(dv.drop(columns='rowid'))
  d['papers']=M['papers'];d['ntop']=M['num_topics']
  d['allpapers']=d.index0.map(pd.read_parquet(private('npaper')).set_index('index0').allpapers)
  ind=self.idx.diagonal()-1
  d['fit']=M['score'][ind];d['cos']=M['cos'][ind];d['active']=M['active'][ind]
  d['vol']=M['total'][ind];d['bfit']=bfit(d.fit.to_numpy())
  d['score_weak']=M['weak'][ind];d['score_strong']=M['rich'][ind]
  d['lt']=d.personal*1+d.coauthor*2
  self.d=d
 def centre(self,x,who):
  e=read('institutions',['i','lon','lat'])
  v=x[['a','i']].drop_duplicates().merge(e,on='i',how='left').dropna().copy()
  idx=who[v.a].to_numpy()
  pts=pub.points(v.lon,v.lat);ids=pd.DataFrame(pts).groupby(idx).apply(lambda u:u.to_numpy()).to_dict()
  return [ids.get(j,np.empty((0,3)))for j in range(self.n)]
 def near(self,ix,km):
  a=[self.origin[j]for j in ix];b=[self.dest[j]for j in ix]
  assert all(len(i)>0 for i in a+b)
  lens=lambda t:np.cumsum([0]+[len(u) for u in t])[:-1]
  d=cdist(np.concatenate(a),np.concatenate(b))
  mn=np.minimum.reduceat(np.minimum.reduceat(d,lens(a)),lens(b),axis=1)
  return mn<=2*pub.EARTH*np.sin(km*1000/(2*pub.EARTH))
 def pair(self,ix,rule,mode='main',feature='score',metric='quartile',nearest=0):
  r=self.rules[rule];o=r.pairs(ix)
  if nearest:o|=self.near(ix,nearest)
  lt=(self.pre[0][ix]@self.togroup[ix].T).toarray()>0
  lt=lt.astype('int8')+2*((self.pre[1][ix]@self.togroup[ix].T).toarray()>0)
  ids=self.idx[ix][:,ix].toarray()-1
  assert ids.min()>=0
  ar=score_file(self.pool,mode);fit=ar[feature][ids];lev=bfit(fit,metric)
  h=self.d.p0.to_numpy();dest=self.d.p1.to_numpy()
  assert np.array_equal(lt.diagonal(),self.d['lt'].values[ix])
  return o,lt,lev,fit,h[ix,None]==dest[ix][None,:],ids
 def allowed(self,pair,links,professional,second_control='',status=None):
  o,lt,lev,fit,z,ids=pair
  cond=~o
  if links=='bar':cond &= lt==0
  if links=='co':cond &= (lt&2)==0
  if links=='preserve':cond &= lt==lt.diagonal()[:,None]
  if links=='binary':cond &=(lt>0)==(lt.diagonal()>0)[:,None]
  if professional:cond&=lev==lev.diagonal()[:,None]
  if second_control:
   m=score_file(self.pool,'main')
   for sc in second_control.split('+'):
    if sc=='total':lev2=np.floor(m['total'][ids]/np.log(2)).astype(int)
    elif sc=='active':lev2=m['active'][ids]
    elif sc=='cos':lev2=bfit(m['cos'][ids],'cos')
    elif sc=='logvol':lev2=np.floor(m['logvol'][ids]/np.log(2)).astype(int)
    cond&=lev2==lev2.diagonal()[:,None]
  if status is not None:cond&=status[:,None]==status[None,:]
  return cond
 def outcome(self,tag,rule='identifier',scheme_id='F',links='bar',professional=True,mode='main',feature='score',metric='quartile',sub='',nearest=0,scope='c1',sweeps=4500,seed=341,second='',force=False,address=''):
  fields=scheme[scheme_id];d=self.d;n=self.n
  opts=dict(rule=rule,scheme_id=scheme_id,links=links,professional=professional,mode=mode,feature=feature,metric=metric,sub=sub,nearest=nearest,scope=scope,pool=self.pool,sweeps=sweeps,seed=seed,second=second)
  if address:opts.update(address=address)
  cache=WORK/'solutions'/f'{self.pool}_{tag}.pq'
  setting=cache.with_suffix('.json')
  if not force and cache.exists() and setting.exists() and json.loads(setting.read_text())==opts:
   return pd.read_parquet(cache)
  fixed=flag(d,rule).copy()
  if address:
   assert rule=='group'
   a=score_file(self.pool,'address')
   label,strict=address.split('_')
   # Baseline local cases flagged as old/undecidable are held out of both sides of the swap.
   # In strict mode only a positive reading of a different local institution counts.
   assert strict in ('yes','no','ends')
   ban=(a[label]|((~a['read'])&a['local']&(strict!='no')))
   diag=self.idx.diagonal()-1
   fixed |= ban[diag]
  drop=fixed.copy()
  if address and strict=='ends':
   assert scope=='c1'
   drop |= ~(a['r0']&a['r1'])
  if nearest:
   for _,ix in d.groupby(K).indices.items():drop[ix]|=self.near(ix,nearest).diagonal()
  if links in ('bar','base_nolink'):drop |=d.linked.values
  if links=='co':drop |=d.coauthor.values
  prof=score_file(self.pool,mode)['papers']>0
  drop|=~prof
  if sub:
   for cond in sub.split('+'):
    if cond in ('clearalt','hasalt','posprof','profiled_alts','bothvisible','newself','nolocalpartners'):
     drop |=~d[cond].to_numpy(bool)
     continue
    mask={'n3':d.papers>=3,'n5':d.papers>=5,'n10':d.papers>=10,'active':d.active>0,
          'some':d.fit>0,'partial':(d.fit>0)&(d.fit<1),'twice':d.confirmed_twice,
          'age40':d.age<=40,'age30':d.age<=30,'single':np.asarray(self.togroup.astype(bool).sum(1)).ravel()==1,
          'twoorigins':np.ones(n,bool),'prior':d.k>=4,'early':d.late==0,'late':d.late>0,
          'atleast2topics':d.ntop>=2,'outside':d.h0==0,'hub':d.h0==1,'valid':(d.papers>=3)&(d.age<=40)&(d.active>0)}[cond]
    drop |=~np.asarray(mask,dtype=bool)
  if scope=='fig4':assert links not in ('bar','co') and not sub and not nearest
  y=(d.S.astype(bool)&~fixed).to_numpy('float64') if scope=='fig4' else d.S.to_numpy('float64')
  z=pd.DataFrame(dict(keep=np.zeros(n,bool),obs=y,exp=y.copy(),chain=np.zeros(n),switch=False,variable=False,component=False,locked=True,edges=1,free=~drop,cell=-1,fit=np.nan,expfit=np.nan,expcos=np.nan,expco=np.nan,explt=np.nan,diag=1.,minlocal=0,maxlocal=0))
  if scope=='fig4':z['keep']=True
  records=[]
  for j,(name,t) in enumerate(d[~drop].groupby(fields,sort=True)):
   ix=t.index.values
   if len(ix)<2:continue
   if 'twoorigins' in sub and t.p0.nunique()<2:continue
   pair=self.pair(ix,rule,mode,feature,metric,nearest)
   o,lt,lev,fit,local,ids=pair
   assert not np.diag(o).any()
   cond=self.allowed(pair,links,professional,second)
   if address:cond &= ~ban[ids]
   sol=solve(cond,local,fingerprint(seed,name,rule),sweeps)
   p=sol['p'];M=score_file(self.pool,'main')
   m=dict(keep=True,exp=np.sum(p*local,axis=1),chain=np.sum(sol['chain']*local,axis=1),switch=sol['flips'],variable=sol['hi']>sol['lo'],component=sol['vary'],locked=sol['locked'],edges=sol['edges'],cell=j,fit=np.diag(fit),expfit=(p*fit).sum(1),expcos=(p*M['cos'][ids]).sum(1),expco=(p*(lt>=2)).sum(1),explt=(p*(lt>0)).sum(1),diag=p.diagonal())
   for c,v in m.items():z[c].values[ix]=v
   z.at[ix[0],'minlocal']=sol['lo'];z.at[ix[0],'maxlocal']=sol['hi']
   records.append([len(t),sol['mcsize'],sol['mcnum'],sol['reject'],sol['steps']])
  z['diff']=z.obs-z.exp
  assert np.max(np.abs(z.loc[~z.switch,'diff']))<1e-7 and abs(z.loc[~z.variable,'diff'].sum())<1e-7
  kept=z[z.keep]
  if scope=='c1':
   assert np.all((kept.obs==0)|(kept.obs==1))
   assert kept.minlocal.sum()-1e-5<=kept.exp.sum()<=kept.maxlocal.sum()+1e-5
  mc=pd.DataFrame(records,columns=['active','mcsize','mcnum','reject','steps']).sum().to_dict()
  meta={**opts,**mc,'tag':tag,'observations':len(kept),'expected_difference_chains_pp':float(kept.chain.mean()*100),'n_comparison_cells':len(records)}
  z.to_parquet(cache,index=False);setting.write_text(json.dumps(opts));cache.with_suffix('.checks').write_text(json.dumps(meta))
  if scope=='c1':printlog(self.pool,tag,len(kept),kept.switch.sum(),round(kept['diff'].mean()*100,3),round(100*kept.chain.mean(),3))
  else:printlog(self.pool,tag,'free',int(z.free.sum()),'switch',int(z.switch.sum()))
  return z
def get(tag,pool='main'):
 return pd.read_parquet(WORK/'solutions'/f'{pool}_{tag}.pq')
def primary():
 a=Study('main')
 for tag,k in [
 ('replicate',dict(links='',professional=False)),('unlinked_free',dict(professional=False,links='base_nolink',sub='')),('unlinked',dict(professional=False)),('joint',dict()),('joint_exact',dict(metric='exact')),('professional',dict(links='')),('status',dict(links='preserve',professional=False)),('status_joint',dict(links='preserve')),
 ('hub_initial',dict(scheme_id='D',scope='fig4',links='',professional=False)),('hub_professional',dict(scheme_id='D',scope='fig4',links='')),('hub_status',dict(scheme_id='D',scope='fig4',links='preserve',professional=False)),('hub_joint',dict(scheme_id='D',scope='fig4',links='preserve'))]:
  a.outcome(tag,**k)
if __name__=='__main__':primary()
