"""Inference on a paired difference of means, not on the precision of a Monte Carlo average."""
from pathlib import Path
import numpy as np,pandas as pd,os,sys
from scipy import stats
import math
R=Path(os.environ['R'])
sys.path.insert(0,str(Path(os.environ['T'])/'repo/analysis'))
import common as pub
def exact_signs(r):
 c,d=r.scores(0)[0]
 use=np.abs(c)>1.e-11
 cc,dd=c[use],d[use]
 if len(cc)<2:return np.nan,0
 assert abs(cc.sum()-r.theta)<1e-8
 v=0;steps=2**(len(cc)-1);obs=abs(r.theta)/r.se()
 for i in range(0,steps,65536):
  s=np.arange(i,min(i+65536,steps))[:,None]
  pattern=np.ones((len(s),len(cc)))
  pattern[:,1:]-=2*((s>>np.arange(len(cc)-1))&1)
  shift=pattern@cc
  var=cc@cc-2*shift*(pattern@(cc*dd))+shift**2*(d@d)
  assert var.min()>-1.e-10
  v+=(abs(shift)/np.sqrt(np.maximum(var,1.e-32))>=obs*(1-1e-6)).sum()
 return v/steps,steps
def inference(names,e,n,full=True):
 e,n=np.asarray(e,dtype=float),np.asarray(n,dtype=float)
 ok=n>0;v=e[ok];den=n[ok];labs=np.asarray(names)[ok];r=pub.Stat(labs,v,den)
 c,w=r.scores(0)[0]
 a=(c< -1.e-11).sum();b=(c>1.e-11).sum()
 res=dict(delta=r.theta,countries=len(v),active=int(a+b),neg=int(a),pos=int(b),effective=1/sum(w**2))
 assert abs(v.sum()/den.sum()-r.theta)<2.e-9
 if len(v)<3 or r.se()<=1.e-12 or (a+b)<2:return res
 jlo,jhi,jp,mn,mx=r.jackknife()
 leave=(c.sum()-c)/(1-w)
 assert abs(mn-leave.min())<1e-9
 res.update(loo_min=mn,loo_max=mx,loo_min_omit=r.g[leave.argmin()],loo_max_omit=r.g[leave.argmax()],jack_lo=jlo,jack_hi=jhi,jack_p=jp,sign_p=stats.binomtest(int(a),int(a+b),.5).pvalue)
 if full:
  lo,hi=r.ci();ep,pat=exact_signs(r)
  res.update(wild_lo=lo,wild_hi=hi,wild_p=r.p(),webb_p=r.p(0,'webb'),exact_p=ep,sign_patterns=pat)
  w1=abs(c)/abs(c).sum()
  alt=pub.Stat(labs,v/den,np.ones(len(den)))
  res.update(max_abs_share=w1.max(),max_abs_country=r.g[w1.argmax()],eq_delta=alt.theta,eq_p=alt.p(),eq_jp=alt.jackknife()[2])
 else:res.update(wild_p=r.p())
 return res
def analyse(pool,mode,reps):
 name=f'{pool}_{mode}_{reps}'
 m=pd.read_csv(R/'private'/('terms_'+name+'.csv'),keep_default_na=False)
 with np.load(R/'private'/(name+'.npz'))as q:
  C=q['nations'];T=q['totals']
 assert T.shape==(len(C),2,reps,5)
 data=[];country=[]
 for use in ['all','hub','other']:
  selected=m if use=='all'else m[m.hub==int(use=='hub')]
  sim=T.sum(1) if use=='all'else T[:,int(use=='hub'),:,:]
  t=selected.groupby('country').sum(numeric_only=True).reindex(C,fill_value=0)
  n=t.n.sum()
  av=sim.mean(axis=1)
  np.testing.assert_allclose(t.art,av[:,0],atol=1e-9)
  np.testing.assert_allclose(t.art_pure,av[:,4],atol=1e-8)
  e=100*(t.real.values-av[:,0]);sims=100*sim[:,:,0].sum(0)/n
  act=100*t.real.sum()/n;coarse=100*t.coarse.sum()/n;obs=100*t.obs.sum()/n
  bias=e.sum()/n
  assert abs(act-sims.mean()-bias)<1.e-9
  for name1 in t.index:
   if t.loc[name1,'n']==0:continue
   p=t.loc[name1];nn=p.n
   country.append(dict(pool=pool,shuffle=mode,sample=use,country=name1,n=int(nn),eligible=int(p.eligible),actual=100*p.real/nn,artificial=100*p.art/nn,delta=100*(p.real-p.art)/nn,contribution=100*(p.real-p.art)/n,real_pure=int(p.real_pure_n),art_pure=p.art_pure))
  n_le=(sims<=act+1e-8).sum();n_ge=(sims>=act-1e-8).sum()
  rank=(n_le+1)/(reps+1);rt=min(1.,2*min(n_le+1,n_ge+1)/(reps+1))
  entries=inference(C,e,t.n.values,True)
  assert abs(entries['delta']-bias)<1.e-9
  x=dict(pool=pool,shuffle=mode,sample=use,N=n,eligible=t.eligible.sum(),cells=len(selected),groups=t.k.sum(),draws=reps,obs=obs,coarse=coarse,actual=act,art=sims.mean(),expected_coarse=obs-coarse,expected_real=obs-act,expected_art=obs-sims.mean(),n_left=n_le,n_right=n_ge,
  ref_left=rank,ref_two=rt,mean_MCSE=sims.std(ddof=1)/np.sqrt(reps),
  draw_p025=np.quantile(sims,.025),draw_p975=np.quantile(sims,.975),draw_min=sims.min(),draw_max=sims.max(),real_v=t.real_v.sum(),art_v_mean=t.art_v.sum(),coarse_v=t.coarse_v.sum(),loss_total_art=coarse-sims.mean(),loss_fixed_art=100*t.art_loss.sum()/n,loss_retained_art=coarse-sims.mean()-100*t.art_loss.sum()/n,loss_fixed_real=100*t.real_fixed_loss.sum()/n,loss_retained_real=100*t.real_retained_loss.sum()/n,
  real_pure_n=t.real_pure_n.sum(),art_pure_n=t.art_pure.sum(),full_pure_n=t.full_pure.sum(),within_cell_same_origin_real_pct=100*t.same_pairs.sum()/t.total_sub_pairs.sum(),within_cell_same_origin_art_pct=100*t.art_pairs.sum()/t.total_sub_pairs.sum(),full_same_origin_pct=100*t.pairs.sum()/t.total_ref_pairs.sum(),unconstrained_coarse=100*t.unconstrained_coarse.sum()/n,unconstrained_random=100*t.unconstrained_random.sum()/n,unconstrained_real=100*t.unconstrained_real.sum()/n,
  **entries)
  if use=='all':
   print(pool,mode,{k:round(float(x.get(k,np.nan)),6)for k in ['N','eligible','actual','art','n_left','delta','wild_lo','wild_hi','wild_p','exact_p','jack_p','eq_p','loo_min','loo_max','neg','pos','max_abs_share']})
   np.savetxt(R/'table'/('draws_'+name+'.csv'),sims,delimiter=',',header='artificial_excess_pp',comments='',fmt='%.12g')
  data.append(x)
 pd.DataFrame(data).to_csv(R/'table'/('estimates_'+name+'.csv'),index=False,float_format='%.12g')
 pd.DataFrame(country).to_csv(R/'table'/('countries_'+name+'.csv'),index=False,float_format='%.12g')
if __name__=='__main__':
 for lab in sys.argv[1].split(','):
  for mode in sys.argv[2].split(','):analyse(lab,mode,int(sys.argv[3]))
