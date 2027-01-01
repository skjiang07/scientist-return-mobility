"""Independent weighting, direct survey and institutional supply sensitivities.
Evaluate the A indicator and functions of the two ORIGINAL automated procedures.
All person data stay in memory. Only aggregate statistics leave this script.
"""
import sys
from review27 import *
built=Path(os.environ.get('REFRESH27',R/'rebuilt'))
os.environ.update(RETURN_PEOPLE=str(built/'private/people'),RETURN_WORK=str(built/'private'),RETURN_RESULTS=str(built/'repeat'),NUMBA_CACHE_DIR=str(built/'numba'))
sys.path.insert(0,str(built/'repo/prepare'))
sys.path.insert(0,str(built/'repo/analysis'))
import common as c
from number_of_institutions import Table,Regression
from scipy.stats import t as student
def make():
 d,st=original()
 roster=c.sample(c.returns(c.movers()),'main')
 x=c.institutions(roster);assert len(roster)==10595
 both=x.loc[x.old,['a','i']].drop_duplicates().merge(x.loc[x.new,['a','i']].drop_duplicates())
 reg=roster.p0==roster.p1
 org=roster.a.isin(both.a)
 assert np.array_equal(org,c.Links(roster,x,"identifier").O)
 assert not (org&~reg).any()
 roster['route']=np.where(org,'O',np.where(reg,'A','D'));print(roster.route.value_counts())
 assert tuple(roster.route.value_counts()[['O','A','D']])==(4060,1798,4737)
 roster['arm']=np.where(roster.h0.eq(1),'hub','other')
 orig=roster.set_index('a').loc[d.a];assert (orig.route.values==d.route.values).all() and (orig.arm.values==d.old_region.values).all()
 # The archive's sampling algorithm uses random_state=20261228 by group.
 picked=[]
 for rr,arm,n in [('A','hub',60),('A','other',60),('O','any',10),('D','any',10)]:
  z=roster[roster.route.eq(rr)&(roster.arm.eq(arm)|(arm=='any'))]
  picked.extend(z.a.sample(n,random_state=20261228).tolist())
 p0=pd.Series(picked,index=np.random.default_rng(77).permutation(np.arange(101,241)))
 print('20261228 draw replicated',int((p0.loc[d.index]==d.a).sum()))
 assert (p0.loc[d.index]==d.a).all()
 n,s=Table().others(roster,x)
 roster['ln']=np.log1p(n['identifier']);roster['ls']=np.log1p(s['identifier'])
 assert np.isclose(np.median(n['identifier'][roster.h0==1]),147.)and np.isclose(np.median(n['identifier'][roster.h0==0]),34.)
 for tag in ('old','new'):roster['n'+tag]=roster.a.map(x[x[tag]].groupby('a').i.nunique())
 roster['printed']=roster.a.map(pd.read_parquet(CA/'reading_quality.pq',columns=['a','oldname_L']).set_index('a').oldname_L).eq(True)
 a=pd.read_csv(CA/'private_reader_outcomes.csv').set_index('a')
 assert set(a.index)==set(roster.loc[roster.route.eq('A'),'a'])
 for rd in readers:roster[rd]=roster.a.map(a[rd])
 roster['vote']=roster.a.map(d.set_index('a').split)
 cc=['orig','period','dom']
 size=roster.groupby(cc+['arm']).a.transform('size')
 opp=roster.groupby(cc).a.transform('size')-size
 roster['w']=np.minimum(size,opp)/size
 roster['stratum']=roster.groupby(cc).ngroup()
 b=roster[roster.w.gt(0)].copy()
 assert len(b)==10258 and b.stratum.nunique()==215 and b.orig.nunique()==24
 weights=[]
 for (cc0,arm),g in b.groupby(['orig','arm']):
  assert abs(b.loc[b.orig.eq(cc0)&b.arm.ne(arm),'w'].sum()-g.w.sum())<1.e-9
  for rd in readers:
   assert np.isclose(st.loc[(rd,cc0),'mass'],g.w.sum())
   for lab in labs:
    num=g.loc[g[rd].eq(lab),'w'].sum()
    weights.append(num-st.loc[(rd,cc0),arm+'_'+lab.replace(' ','_')])
 print(len(weights),'country, origin and classification checks. Largest error',np.max(np.abs(weights)))
 assert np.max(np.abs(weights))<1.e-10
 return roster,d,st
def checks(r,d,st):
 out=[];armsum=[];templates=readbook(B/'Blind_check_coder_A_human.xlsx')[0]
 for arm in arms:
  u=r.loc[(r.arm==arm)&r.w.gt(0)]
  x=u[u.route.eq('O')]
  y=x.loc[x.vote.notna()]
  q=r.loc[(r.arm==arm)&r.route.eq('O')&r.vote.notna()]
  kk=d.index[(d.route=='O')&(d.old_region==arm)]
  shared=[len(set(templates[j][0][0].splitlines())&set(templates[j][0][3].splitlines()))>0 for j in kk]
  assert all(shared)
  for t,set_ in [('all_O',x),('multiple_before_or_return',x[(x.nold>1)|(x.nnew>1)]),('two_before_one_return',x[(x.nold==2)&(x.nnew==1)]),('multiple_before_one_return',x[(x.nold>1)&(x.nnew==1)]),('program_did_not_find_old_name',x[~x.printed]),('multiple_before_or_return_and_no_match',x[((x.nold>1)|(x.nnew>1))&~x.printed])]:
   out.append(dict(origin=arm,scenario=t,n=len(set_),total_O=len(x),O_weight=100*set_.w.sum()/x.w.sum(),pp=100*set_.w.sum()/u.w.sum()))
  armsum.append(dict(origin=arm,review_n=len(q),within_comparison_n=len(y),both_sep=int(q.vote.eq(1).sum()),one_sep=int(q.vote.eq(.5).sum()),both_same=int(q.vote.eq(0).sum()),one_shared_label=sum(shared)))
  print('controls',arm,len(q),len(y),'both-separate also multiple before, one return',((q.vote==1)&(q.nold==2)&(q.nnew==1)).sum())
 ck=write(pd.DataFrame(out),'reverse_limits')
 write(pd.DataFrame(armsum),'O_controls')
 print(ck.round(4).to_string(index=False))
 lv=ck.loc[ck.scenario=='all_O'].set_index('origin').pp
 detail=[]
 for a in pd.read_csv(T/'planned.csv').itertuples():
  for h0 in [0,.05,1/12,.10,.20,.30,.50]:
   detail.append(dict(procedure=a.procedure,hub_rate_pct=100*h0,nonhub_zero_pct=100*(a.estimate+lv.hub*h0)/lv.other,both_same_rate_gap=a.estimate+h0*(lv.hub-lv.other),scenario_50_nonhub=a.estimate+h0*lv.hub-.5*lv.other))
 print(write(pd.DataFrame(detail),'sensitivity_O').round(3).to_string(index=False))
def cent(z,b,w):
 den=np.bincount(b,weights=w)
 vals=np.array([np.bincount(b,weights=w*x)for x in z.T]).T
 return z-vals[b]/den[b,None]
def regression(r,d,st):
 b=r[r.w>0].copy()
 q=r.loc[r.route.eq('A')&r.vote.notna()]
 selfields=q.groupby('arm').size();assert list(selfields)==[60,60]
 N=r.loc[r.route.eq('A')].groupby('arm').size()
 arid=pd.factorize(b.orig,sort=True)[0]
 wt=b.w.to_numpy()
 k=pd.factorize(b.stratum,sort=True)[0]
 X=cent(b[['h0','ln','ls']].to_numpy(float),k,wt)
 A=b.route.eq('A').values;armsv=b.arm.to_numpy()
 codes={rd:np.array([(b.arm.eq(g)&b[rd].eq(v)).to_numpy(float)for g,v in cats]).T for rd in readers}
 w0=np.ones(6);w1=np.array([0,1,0,0,1,0])
 assert np.array_equal(A,codes[readers[0]].sum(axis=1))
 # Residualized weights for each specification, checked against original model.
 sc=P/'NHB_科研回流/22_NHB引言重构与统计标注/06_图表与统计/data/address_C3_scenarios.csv'
 base=pd.read_csv(sc).set_index(['route','controls'])
 dep=[];est=[];proj=[];moments=[]
 reps=100000;rng=np.random.default_rng(938772)
 country=rng.multinomial(24,np.ones(24)/24,size=reps)
 abc={}
 for rd in readers:
  n,t=params(d,rd)
  abc[rd]=(t/np.maximum(n,1),rng.beta(.5+t,.5+n-t,size=(reps,6)))
 for j,controls in enumerate(['none','ln','ln+ls']):
  xx=X[:,:1+j]
  pieces=np.array([xx[mask].T@(wt[mask,None]*xx[mask])for mask in [arid==i for i in range(24)]])
  yy=country@pieces.reshape(24,-1)
  pmat=np.linalg.inv(yy.reshape(reps,j+1,j+1))[:,0,:]
  signed=100*wt*(xx@np.linalg.inv(pieces.sum(0))[:,0])
  assert abs(signed[armsv=='hub'].sum()-100)<1e-8 and abs(signed[armsv=='other'].sum()+100)<1e-8
  coef=pd.Series(signed,index=b.a)
  direct=coef.reindex(q.a).fillna(0).to_numpy()
  raw=signed@A
  np.testing.assert_allclose(raw,base.loc[('OpenAlex_ID',controls),'adjusted'],atol=1e-8)
  # Design-based estimator with the recorded A count as a known total.
  point=raw;ss=[];mask_gap=0
  for group in arms:
   mask=q.arm.eq(group).to_numpy();alpha=direct[mask];n=mask.sum();big=N[group]
   miss=alpha*(1-q.vote.to_numpy()[mask])
   point-=big*miss.mean()
   ss.append(big**2*(1-n/big)*np.var(miss,ddof=1)/n)
   mask_gap+=alpha@q.vote.to_numpy()[mask]/alpha.sum()*signed[A&(armsv==group)].sum()
  var=sum(ss);df=var*var/sum(v*v/59 for v in ss)
  ci=student.ppf(.975,df)*np.sqrt(var)
  dep.append(dict(controls=controls,uncorrected=raw,correction=raw-point,design=point,lo=point-ci,hi=point+ci,df=df,ratio=mask_gap))
  for rd,name in zip(readers,['program','model']):
   mat=codes[rd]
   assert np.max(np.abs(mat.sum(1)-A))==0
   calc=mat.T@signed
   p,beta=abc[rd]
   np.testing.assert_allclose(calc@w1,base.loc[(name,controls),'adjusted'],atol=1e-8)
   m=Regression(100*mat@p,b.h0,[b[q0]for q0 in ['ln','ls'][:j]],b.w,b.stratum,b.orig)
   assert abs(m.theta-calc@p)<1e-9
   parts=np.array([xx[mask].T@(wt[mask,None]*mat[mask])for mask in [arid==i for i in range(24)]])
   yy=country@parts.reshape(24,-1)
   mix=100*np.einsum('ij,ijk->ik',pmat,yy.reshape(reps,j+1,6))
   for label,prob in [('country_plus_review',beta),('country_only',p)]:
    vals=(mix*prob).sum(1)
    lo,hi=np.quantile(vals,[.025,.975])
    est.append(dict(procedure=rd,controls=controls,uncertainty=label,automated=calc@w1,calibrated=calc@p,lo=lo,hi=hi,draws=reps))
   # Alternative calibration targets using the population comparison weights on the sampled records.
   for lab in ('actual_mass','in_comparison','projection','split','first_person','second_person','both','either'):
    aa=[]
    for i,(g0,lab0) in enumerate(cats):
     idx=q.arm.eq(g0)&q[rd].eq(lab0)
     if lab=='projection':
      ww=direct[idx]
     elif lab=='actual_mass':
      ww=q.w[idx].values
     elif lab=='in_comparison':ww=q.w[idx].gt(0).to_numpy(float)
     else:ww=np.ones(idx.sum())
     vv=d.loc[d.a.isin(q.a[idx])].set_index('a').loc[q.a[idx]]
     val=vv[{'first_person':'one','second_person':'two','both':'both','either':'either'}.get(lab,'split')].values
     aa.append(ww@val/ww.sum() if len(ww)and abs(ww.sum())>1e-9 else 0)
    if lab=='split':assert abs(calc@aa-calc@p)<1e-10
    if lab=='projection' and j:continue
    proj.append(dict(controls=controls,procedure=rd,variant=lab,estimate=calc@aa))
   for ci0 in range(len(parts)):
    mom=dict(controls=controls,procedure=rd,origin=sorted(b.orig.unique())[ci0])
    for u in range(j+1):
     for v in range(j+1):mom[f'm{u}{v}']=pieces[ci0,u,v]
     for v in range(6):mom[f'y{u}{v}']=parts[ci0,u,v]
    moments.append(mom)
 print(write(pd.DataFrame(dep),'design').round(4).to_string(index=False))
 print(write(pd.DataFrame(est),'supply').round(4).to_string(index=False))
 print(write(pd.DataFrame(proj),'weighted').pivot(index=['controls','procedure'],columns='variant',values='estimate').round(4).to_string())
 write(pd.DataFrame(moments),'crossproducts')
if __name__=='__main__':
 r,d,st=make()
 checks(r,d,st)
 regression(r,d,st)
