#!/usr/bin/env python3
"""Private analysis for two sealed returns. No case-level records written.
Requires Python 3.10+, numpy>=1.24 and pandas>=2.0. Read the scoring protocol before use.
"""
from pathlib import Path
import argparse,json,sys,hashlib
import pandas as pd
import numpy as np
from intake29 import checkbook,summary,filehash,die
HOME=Path(__file__).resolve().parent
LABELS=['balance','count','supply'];P=['score0','score1','score2']
def get(data):
 k=pd.read_csv(data/'mapping.csv',float_precision='round_trip')
 l=pd.read_csv(data/'legacy_mass.csv',float_precision='round_trip')
 a=pd.read_csv(data/'allocation.csv',float_precision='round_trip')
 m=json.loads((data/'moments.json').read_text())
 die(len(k)==k.a.nunique()==k.code1.nunique()==k.code2.nunique()==420 and len(l)==128 and len(m)==24,'Invalid mapping.')
 die(len(a)==28 and (k.groupby('tier').size()==a.set_index('tier').sort_index().n).all(),'Allocation mismatch.')
 die(k.query("route=='O'").shape[0]==300 and k.query("route=='A'").shape[0]==120,'Route counts mismatch.')
 for x in (k,l):die(x.route.isin(['A','O']).all(),'Unknown route.')
 q={u['country']:i for i,u in enumerate(m)}
 for x in (k,l):x['cluster']=x.orig.map(q).astype(int)
 S=np.array([u['cov']for u in m]);Y=np.array([u['candidate']for u in m])
 zero=np.ones((1,len(S)))
 for j in range(3):
  base,cc,old=coefficients(k,l,S,Y,zero,j+1)
  for f,c in [(k,cc),(l,old)]:np.testing.assert_allclose(c[0],f[LABELS[j]],rtol=0,atol=1.e-10)
  np.testing.assert_allclose(base,[12.2230543949,4.222215,3.9859260361][j],atol=2.e-6)
 return k,l,a,S,Y
def coefficients(k,l,S,Y,country,r):
 """A distinct design moment matrix per resampled country vector. Refit each model."""
 X=np.einsum('bc,cij->bij',country,S[:,:r,:r])
 D=np.linalg.inv(X)[:,0,:]
 base=np.sum(D*(country@Y[:,:r]),axis=1)
 def scale(u):return (D@u[P[:r]].to_numpy().T)*country[:,u.cluster.to_numpy()]
 return base,scale(k),scale(l)
def choices(J,K):
 """Rows are hypothetical vote codings, never raw publication outcomes."""
 a,b=np.array(J),np.array(K)
 die(a.shape==b.shape and np.isin(a,[1,2,3,4]).all()and np.isin(b,[1,2,3,4]).all(),'Missing or invalid response.')
 al,bl=(a==3).astype(float),(b==3).astype(float)
 au,bu=al+(a==4),bl+(b==4)
 lower=(al+bl)*.5;upper=(au+bu)*.5
 mid=(lower+upper)*.5
 return {'paired':(lower,upper),'midpoint':(mid,mid),'J_only':(al,au),'K_only':(bl,bu),
 'both':(al*bl,au*bu),'either':(np.maximum(al,bl),np.maximum(au,bu)),
 'unknown_all_zero':(lower,lower),'unknown_all_one':(upper,upper)}
def stratified_se(k,obs):
 """Variance for an HT total, conditional on this population, with the two votes paired."""
 v=np.zeros(obs.shape[1])
 for t in k.groupby('tier').indices.values():
  m=k.iloc[t[0]];n=len(t);N=m.N
  die(m.n==n<=N,'Stratum counts inconsistent.')
  if n==N:continue
  die(n>=2,'A noncensus stratum has no variance estimate.')
  v+=N**2*(1-n/N)/n*obs[t,:].var(axis=0,ddof=1)
 return v**.5
def rw(k,n,rng):
 """n-1 rescaled bootstrap, independent across strata, one weight per case including its two votes."""
 v=np.ones((n,len(k)))
 for t in k.groupby('tier').indices.values():
  N=k.iloc[t[0]].N;m=len(t)
  if m==N:continue
  h=rng.multinomial(m-1,[1/m]*m,size=n)
  v[:,t]+=np.sqrt(1-m/N)*(h*(m/(m-1))-1)
 return v
def compare(k,l,scenarios,base,coef,prev,obsweight):
 y=k.route.eq('A').to_numpy(dtype=float)
 old=l.route.eq('A').to_numpy(dtype=float)
 a=np.stack([v[0]-y for v in scenarios.values()],axis=1)
 b=np.stack([v[1]-y for v in scenarios.values()],axis=1)
 new=coef*obsweight
 lo=np.maximum(new,0)@a+np.minimum(new,0)@b
 hi=np.maximum(new,0)@b+np.minimum(new,0)@a
 adj=prev@(l.vote.to_numpy()-old)
 # Worst-case limits keep old votes outside the new instrument. Reference uses unedited labels.
 oldlo=np.minimum(prev,0).sum(axis=1)-prev@old
 oldhi=np.maximum(prev,0).sum(axis=1)-prev@old
 # batch x old-rule x endpoint x scenario
 w=np.stack([lo,hi],axis=1)
 legacy=np.stack([np.stack([oldlo,oldhi],axis=1),np.stack([adj,adj],axis=1),np.zeros((len(base),2))],axis=1)
 ans=base[:,None,None,None]+legacy[:,:,:,None]+w[:,None,:,:]
 die(np.min(ans[:,:,1,:]-ans[:,:,0,:])>=-1e-9,'Interval order failure.')
 return ans
def run(k,l,q,S,Y,scens,reps,seed):
 """Returns estimates, not posterior probabilities. Bootstrap quantiles describe sensitivity."""
 rng,subject_rng=[np.random.default_rng(t)for t in np.random.SeedSequence(seed).spawn(2)]
 W=k.expansion.to_numpy();scale=k.tier.map(q.set_index('tier').mass).to_numpy()/(k.wt*k.expansion).groupby(k.tier).transform('sum').to_numpy()
 N=len(S)
 O=np.ones((1,N));out=[];known=[];ses=[]
 for j,m in enumerate(LABELS):
  b,c,old=coefficients(k,l,S,Y,O,j+1)
  state=compare(k,l,scens,b,c,old,W[None,:])[0]
  known.append(compare(k,l,scens,b,c,old,(W*scale)[None,:])[0])
  vals=[]
  for low,hi in scens.values():
   first=c[0]*(low-k.route.eq('A').to_numpy(float));last=c[0]*(hi-k.route.eq('A').to_numpy(float))
   vals.extend([np.minimum(first,last),np.maximum(first,last)])
  err=stratified_se(k,np.asarray(vals).T).reshape(len(scens),2).T
  out.append(state);ses.append(err)
 storage=[]
 for offset in range(0,reps,192):
  n=min(192,reps-offset)
  C=rng.multinomial(N,[1/N]*N,n)
  w=rw(k,n,subject_rng)
  trials=[]
  for r in range(1,4):
   base,c,old=coefficients(k,l,S,Y,C,r)
   z=compare(k,l,scens,base,c,old,W[None,:])
   joint=compare(k,l,scens,base,c,old,w*W[None,:])
   trials.append(np.stack([z,joint],axis=1))
  storage.append(np.stack(trials,axis=1))
 Q=np.quantile(np.concatenate(storage,axis=0),[.025,.975],axis=0)
 result=[]
 for j,model in enumerate(LABELS):
  for r,h in enumerate(['legacy_unrestricted','old_vote_bridge','old_labels_kept']):
   for t,rule in enumerate(scens):
    for z,e in enumerate(['lower','upper']):
     result.append(dict(model=model,legacy=h,rule=rule,bound=e,estimate_pp=out[j][r,z,t],fixed_design_se_pp=ses[j][z,t],stratum_ratio_pp=known[j][r,z,t],
      countries_q025=Q[0,j,0,r,z,t],countries_q975=Q[1,j,0,r,z,t],countries_and_design_q025=Q[0,j,1,r,z,t],countries_and_design_q975=Q[1,j,1,r,z,t]))
 return pd.DataFrame(result)
def summaries(k,u,v,scens):
 coding=[];corrections=[];reliability=[]
 for (path,arm),g in k.groupby(['route','arm']):
  ids=g.index.to_numpy()
  j=u[ids];h=v[ids]
  mat=np.bincount(4*(j-1)+h-1,minlength=16).reshape((4,4))
  raw_agree=np.trace(mat)/len(g);e=mat.sum(0)@mat.sum(1)/len(g)**2
  ind=(j!=4)&(h!=4)
  part=k.wt*k.expansion
  w=part.loc[ids].to_numpy()
  values=dict(route=path,arm=arm,n=len(ids),any_unclear=int((~ind).sum()),both_unclear=int(((j==4)&(h==4)).sum()),different_codes=int((j!=h).sum()),split_status_decidable=int((ind&((j==3)!=(h==3))).sum()),agreement_four=raw_agree,kappa_four=(raw_agree-e)/(1-e) if e<1 else np.nan,agreement_binary_known=((j[ind]==3)==(h[ind]==3)).mean()if ind.sum()else np.nan,ht_mass=w.sum(),weighted_disagreement=float(((j!=h)@w)/w.sum()))
  reliability.append(values)
  for a in range(4):
   for b in range(4):coding.append(dict(route=path,arm=arm,J=a+1,K=b+1,n=int(mat[a,b])))
  for lab,(aa,bb)in scens.items():
   for ell,x in enumerate([aa,bb]):
    dt=g[LABELS].to_numpy()*(x[ids]-float(path=='A'))[:,None]
    corrections.append(dict(rule=lab,case_coding=['all_lower','all_upper'][ell],route=path,arm=arm,n=len(g),separate_share_ratio=float((x[ids]@w)/w.sum()),**{m:float(dt[:,j]@g.expansion)for j,m in enumerate(LABELS)}))
 return {'agreement':pd.DataFrame(reliability),'counts':pd.DataFrame(coding),'route_shifts':pd.DataFrame(corrections)}
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('J',type=Path);p.add_argument('K',type=Path);p.add_argument('outdir',type=Path)
 p.add_argument('--provenance-checked',action='store_true',help='Coordinator verified two separate original returns.')
 p.add_argument('--flags-reviewed',action='store_true',help='Any flagged quotes or protocol issues were separately reviewed and logged.')
 args=p.parse_args();die(args.provenance_checked,'Authenticate and freeze both original returns first.')
 die(not args.outdir.exists(),'Use a fresh private result folder.')
 forms=[]
 for label,file in [('J',args.J),('K',args.K)]:
  r=checkbook(file,label);die(len(r['answers'])==420 and not r['errors'],'Incomplete or invalid return. Run intake first.')
  die(not r['warnings']or args.flags_reviewed,'Review disclosure and transcription flags separately before calculation.')
  die(r['disclosures'][:4]==['是 Yes']*3+['否 No'],'Do not score a disclosure that contradicts the primary protocol as a blinded return.')
  forms.append(r)
 die(filehash(args.J)!=filehash(args.K),'Reused file.')
 data=HOME.parent/'01_配对及抽样'
 manifest=json.loads((HOME/'analysis_lock.json').read_text())
 for name,dig in manifest['files'].items():
  die(filehash(HOME.parent/name)==dig,'Analysis inputs or scripts changed. Audit before use.')
 k,l,q,S,Y=get(data)
 labels=[np.asarray([forms[j]['answers'][code]['D']for code in k['code'+str(j+1)]],int)for j in range(2)]
 scens=choices(*labels);tabs=summaries(k,*labels,scens)
 tabs['weighted_bounds']=run(k,l,q,S,Y,scens,20000,2026123029)
 extra=[]
 for j,b in enumerate(forms):
  for path in ['A','O']:
   for arm in ['hub','other']:
    selected=k[k.route.eq(path)&k.arm.eq(arm)]
    group=[b['answers'][x]for x in selected['code'+str(j+1)]]
    for item in 'EHIJ':
     for option,num in pd.Series([t[item]for t in group]).value_counts().items():
      extra.append(dict(form=['J','K'][j],route=path,arm=arm,field=item,choice=option,n=num))
 tabs['process_counts']=pd.DataFrame(extra)
 args.outdir.mkdir(parents=True,mode=0o700)
 for name,d in tabs.items():d.to_csv(args.outdir/(name+'.csv'),index=False,float_format='%.12g')
 meta=dict(directions='positive = hub minus other, in percentage points',reps=20000,seed=2026123029,forms_sha256=[filehash(f)for f in [args.J,args.K]],flags=[{k:len(v)for k,v in f['warnings'].items()}for f in forms],script=filehash(Path(__file__)),pandas=pd.__version__,numpy=np.__version__)
 (args.outdir/'run.json').write_text(json.dumps(meta,indent=2))
 print('Created restricted aggregate summaries. Verify all bounds and uncertainty before sharing.')
if __name__=='__main__':main()
