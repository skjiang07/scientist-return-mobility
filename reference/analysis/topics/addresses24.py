"""Local deterministic name checks for BOTH observed and alternative pairings.
Does not call a language model or open case-level human answers. No raw strings exported.
"""
from exchange24 import *
sys.path.insert(0,str(S/'repo'/'addresses'))
from program import Program
from program_corrected import named_corrected
from functools import lru_cache
def run(pool):
 d=load(pool);x=pd.read_parquet(private('inst_'+pool))
 pg=Program()
 q=pd.read_parquet(P/'printed_addresses'/'key_years.pq',columns=['a','when','raw','inst'])
 q=q[(q.raw.fillna('').str.strip()!='') & q.when.isin(['old','L']) & q.a.isin(d.a)]
 printed={key:tuple(set((s,tuple(sorted(int(i) for i in a))) for s,a in zip(f.raw,f.inst))) for key,f in q.groupby(['a','when'])}
 def sides(t):
  by=x[x[t]].groupby('a').i.agg(lambda u:tuple(sorted(set(u))))
  ids=[tuple(i for i in by[p.a] if t=='old' or pg.region.get(i)==p.p1) or by[p.a] for p in d.itertuples()]
  fam=[tuple(pg.group(iset)) for iset in ids]
  tokens=[printed.get((a,'L' if t=='new'else'old'),()) for a in d.a]
  raw=[tuple(dict.fromkeys(s for s,_ in u)) for u in tokens]
  readable=np.array([pg.any(a,b) for a,b in zip(ids,raw)])
  return ids,fam,raw,tokens,readable
 old,og,s0,t0,r0=sides('old')
 new,ng,s1,t1,r1=sides('new')
 printlog(pool,'printed names available',r0.sum(),r1.sum(),(r0&r1).sum())
 @lru_cache(250000)
 def test(needed,raw,assigned):
  return bool(named_corrected(pg.names,needed,raw,assigned,pg.city))
 @lru_cache(160000)
 def corr(keys,group,own,toks):
  other=tuple(sorted(set(group)-set(own)))
  for line,assigned in toks:
   if test(keys,line,assigned):return True
   if other and test(other,line,tuple(i for i in assigned if i not in group or i in own)):return True
  return False
 @lru_cache(150000)
 def init(tup,raw):
  return pg.any(tup,raw)
 m=score_file(pool,'main');ii=m['ii'];jj=m['jj']
 same=d.p0.values[ii]==d.p1.values[jj]
 possible=np.flatnonzero(same&~flag(d,'identifier')[ii]&~flag(d,'identifier')[jj])
 a=np.zeros(len(same),bool);b=np.zeros_like(a);h=np.zeros_like(a)
 printlog('checking local nonidentifier pairs',len(possible))
 for step,p in enumerate(possible):
  i=ii[p];j=jj[p]
  a[p]=init(og[i],s1[j]) or init(ng[j],s0[i])
  h[p]=not set(og[i]).isdisjoint(new[j])
  b[p]=h[p] or corr(old[i],og[i],new[j],t1[j]) or corr(new[j],ng[j],old[i],t0[i])
  if (step+1)%12000==0:
   printlog(step+1)
   if len(pg.known)>800000:pg.known.clear()
 old_status=(r0[ii]&r1[jj])
 diag=np.flatnonzero(ii==jj)
 diag=diag[np.argsort(ii[diag])];assert np.array_equal(ii[diag],d.index)
 mA=(d.S==1)&~d.identifier
 refdir=P/'printed_addresses'/'readers'
 ref1=pd.read_csv(refdir/'private_reader_outcomes.csv').set_index('a').reader1
 ref2=pd.read_csv(refdir/'private_reader_outcomes_corr.csv').set_index('a').program_groups
 ret=[]
 for k,newbar,oldvals in [('initial',a,ref1),('revised',b,ref2)]:
  pred=np.where(newbar[diag],'same',np.where(old_status[diag],'different','not readable'))
  obs=d.a.map(oldvals);nv=int(mA.sum())
  one=obs.notna()&mA
  exact=np.sum(obs[one].values==pred[one])
  printlog(k,'A',nv,'comparable',one.sum(),'same decision',exact, 'diff',sum(mA&(pred=='different')))
  ret.append(dict(pool=pool,rule=k,alt_pairs=len(possible)-nv,observed_A=nv,verified=int(one.sum()),agreement=int(exact),different=int(sum(mA&(pred=='different'))),not_readable=int(sum(mA&(pred=='not readable'))),both_names=int((r0&r1).sum())))
  if pool=='main':assert exact==one.sum()==1798
 np.savez(WORK/'scores'/(pool+'_address.npz'),initial=a,revised=b,group=h,read=old_status,local=same,r0=r0,r1=r1)
 return ret
if __name__=='__main__':
 res=[]
 for pool in ['main','second']:
  res.extend(run(pool))
  csvout(res,'address_reconstruction')
