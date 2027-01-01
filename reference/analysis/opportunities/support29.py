"""Exploratory arithmetic decomposition on a fixed population, not a behavioural effect.
Uses detailed conditional matching machinery of stage 24 and fixed V28 samples. Writes aggregate values only."""
from stats24 import *
from scipy.optimize import linear_sum_assignment
import os,hashlib
ROOT=Path(os.environ['R']);ag=ROOT/'table'
def can_change(A,L):
 # Force a given person to receive the opposite local status. Test for a full assignment by a min-cost matching.
 # This is independent of the reachability / component criterion in the marginal solver.
 scores=np.ones(A.shape,np.int8)-A.astype(np.int8)
 assert A.diagonal().all()
 changed=[]
 for i in range(len(A)):
  other=A[i]&(L[i]!=L[i,i])
  if not other.any():
   changed.append(False);continue
  loss=scores.copy();loss[i]=1-other.astype(np.int8)
  rr,cc=linear_sum_assignment(loss)
  changed.append(loss[rr,cc].sum()==0)
 return np.array(changed)
def wild(g,z):
 t=pub.Stat(np.asarray(g),100*np.asarray(z,dtype=float),np.ones(len(z)));lo,hi=t.ci()
 return dict(value=t.theta,lo=lo,hi=hi,p=t.p(),G=t.G)
def validate_countries(g,x):
 # Country signs at a null of zero for the linear difference. Pairs are kept together.
 t=pub.Stat(np.asarray(g),100*np.asarray(x,dtype=float),np.ones(len(x)))
 c,d=t.scores(0)[0]
 leave=(c.sum()-c)/(1-d)
 assert abs(c.sum()-t.theta)<1.e-10
 active=np.abs(c)>1.e-12
 full=c.copy()
 c=c[active];w=d[active]
 assert len(c)>=2 and abs(full.sum()-c.sum())<1e-10
 n=2**(len(c)-1)
 cnt=0
 t0=abs(t.theta)/t.se()
 # Fix the first sign (two-sided symmetry).
 for start in range(0,n,32768):
  r=np.arange(start,min(start+32768,n),dtype=np.int64)
  weights=np.ones((len(r),len(c)))
  weights[:,1:]=1.-2*((r[:,None]>>np.arange(len(c)-1))&1)
  v=weights@c
  var=c@c-2*v*(weights@(c*w))+v**2*(d@d)
  assert var.min()>-1e-12
  cnt+=np.sum(np.abs(v)/np.maximum(var,1.e-30)**.5>=t0*(1.-1e-6))
 return dict(all_origins=len(full),active_origins=len(c),negative=int((c<0).sum()),positive=int((c>0).sum()),complete_sign_patterns=2*n,enumerated_zero_p=cnt/n,leave_one_min=leave.min(),leave_one_max=leave.max(),largest_abs_share=np.max(np.abs(c))/np.abs(c).sum())
def save(rows,name):
 pd.DataFrame(rows).to_csv(ag/(name+'.csv'),index=False,float_format='%.13g')
def audit():
 ref=pd.read_csv(ROOT/'v28/same_pool.csv');pbase=pd.read_csv(ROOT/'v28/same_pool_paired.csv')
 allrows=[];components=[];validation=[];pilot=[];sensitivity=[]
 for lab in ['main','one-one','second']:
  st=Study('second' if lab=='second' else 'main');d=st.d;x=st.affil
  take=(~d.linked)&(~d.identifier)&(d.papers>0)
  if lab=='one-one':
   for k in ['old','new']:take&=d.a.map(x[x[k]].groupby('a').i.nunique()).eq(1)
  z=d[take];z=z.loc[z.groupby(scheme['Fb']).a.transform('size')>=2]
  assert z.a.nunique()==len(z)=={'main':3532,'one-one':2272,'second':826}[lab]
  out={};sup={}
  for mode in ['F','Fh','Fb']:
   q=pd.DataFrame(index=z.index,columns=['value','second','change','expected','indiv','edges'],dtype=float)
   edges=set();blocks=0;mcnum=mcsize=0
   for key,g in z.groupby(scheme[mode],sort=True):
    ix=g.index.to_numpy();p=st.pair(ix,'identifier');L=p[4];A=st.allowed(p,'bar',True)
    assert np.all(A.diagonal())and np.array_equal(g.S.to_numpy(),L.diagonal())
    # The stored 'old' indicator is redundant after barring every previous affiliation.
    assert not (p[0] & (p[1]==0)).any()
    sol=solve(A,L,fingerprint(9034,key,'identifier'),45000)
    check=can_change(A,L);assert np.array_equal(check,sol['flips'])
    ex=(sol['p']*L).sum(1)
    rep=sol
    if sol['mcnum']:rep=solve(A,L,fingerprint(294803,key,'identifier'),45000)
    e2=(rep['p']*L).sum(1)
    assert np.allclose(ex[~check],L.diagonal()[~check])
    q.loc[ix,:]=np.column_stack([L.diagonal()-ex,L.diagonal()-e2,check,ex,L.diagonal(),sol['edges']])
    ii,jj=sol['feasible'].nonzero();edges.update(zip(ix[ii],ix[jj]))
    mcnum+=sol['mcnum'];mcsize+=sol['mcsize'];blocks+=1
   assert not q.isna().any(axis=None)
   out[mode]=q;sup[mode]=edges
   xref=ref[(ref.pool==lab)&(ref.method==mode)].iloc[0]
   actual=100*q.value.mean()
   np.testing.assert_allclose(actual,xref.value,atol=2e-8)
   assert q.change.sum()==xref.variable_people and xref.cells==blocks
   validation.append(dict(pool=lab,group=mode,n=len(q),cells=blocks,forced_case_checks=len(q),can_change=int(q.change.sum()),feasible_edges=len(edges),estimated_components=mcnum,people_mc=mcsize,excess=actual,alternative_seed=100*q.second.mean(),seed_shift=100*(q.second-q.value).mean(),different_from_v28=actual-xref.value))
  assert sup['Fb']<=sup['Fh']<=sup['F']
  for j,k in [('F','Fh'),('Fh','Fb'),('F','Fb')]:
   a,b=out[j],out[k]
   eq=(a.indiv==b.indiv);assert eq.all()
   c0=a.change.astype(bool);c1=b.change.astype(bool)
   assert (c0|~c1).all()
   stay=c1;loss=c0&~c1;never=~c0
   diff=b.value-a.value
   assert np.max(np.abs(diff[never]))<1e-10
   np.testing.assert_allclose(diff[loss],-a.value[loss],atol=1e-12)
   add1=diff*loss;add2=diff*stay
   assert np.allclose(add1+add2,diff,atol=1e-12)
   baseline=pbase[(pbase.pool==lab)&(pbase.change==j+' to '+k)].iloc[0]
   np.testing.assert_allclose(100*diff.mean(),baseline.value,atol=1e-7)
   for group,flag in [('newly_fixed',loss),('still_variable',stay),('fixed_already',never),('all',np.ones(len(z),bool))]:
    v=diff*flag;summary=wild(z.orig,v)if group!='fixed_already'else dict(value=0.,lo=np.nan,hi=np.nan,p=np.nan,G=z.orig.nunique())
    if group=='all':
     for u in ['value','lo','hi','p']:np.testing.assert_allclose(summary[u],baseline[u],atol=5e-7)
    record=dict(pool=lab,coarse=j,fine=k,subgroup=group,n_all=len(z),n=int(sum(flag)),n_orig=int(z.orig[flag].nunique()),observed_sub_pct=100*a.indiv[flag].mean(),expected_coarse_sub_pct=100*a.expected[flag].mean(),expected_fine_sub_pct=100*b.expected[flag].mean(),coarse_sub_pp=100*a.value[flag].mean(),fine_sub_pp=100*b.value[flag].mean(),coarse_on_total_pp=100*(a.value*flag).mean(),fine_on_total_pp=100*(b.value*flag).mean(),**summary,second_change=100*((b.second-a.second)*flag).mean())
    components.append(record)
    if j=='Fh' and group!='fixed_already':
     sensitivity.append(dict(pool=lab,component=group,theta=record['value'],original_p=record['p'],**validate_countries(z.orig,v)))
    if j=='Fh' and group=='all':
     aux=pd.DataFrame({'country':z.orig,'domain':z.dom,'period':z.period,'base':(a.value*100),'narrow':(b.value*100),'lost':loss.astype(int),'joint':stay.astype(int),'term1':add1*100,'term2':add2*100})
     for gname in ['domain','period']:
      for key,xg in aux.groupby(gname):
       assert np.isclose(xg.narrow.mean()-xg.base.mean(),xg.term1.mean()+xg.term2.mean())
       pilot.append(dict(pool=lab,by=gname,level=int(key),n=len(xg),countries=xg.country.nunique(),became_fixed=xg.lost.sum(),retained=xg.joint.sum(),coarse_pp=xg.base.mean(),fine_pp=xg.narrow.mean(),fixed_pp=xg.term1.mean(),remaining_pp=xg.term2.mean()))

   # There is no contribution from a fixed person. Additive terms are on denominator n_all.
   assert np.isclose(components[-1]['value'],components[-4]['value']+components[-3]['value'])
   allrows.append(dict(pool=lab,coarse=j,fine=k,n=len(z),variable_before=sum(c0),variable_after=sum(c1),newly_fixed=sum(loss),unchanged_fixed=sum(never),excess_before=100*a.value.mean(),excess_after=100*b.value.mean(),change=100*diff.mean(),fixed_term=100*add1.mean(),variable_term=100*add2.mean(),coarse_share_lost=100*add1.sum()/diff.sum(),net_fewer_edges=len(sup[j]-sup[k])))
   if j=='Fh':printlog(lab,'before after diff fixed variable',*[round(allrows[-1][t],4)for t in ['excess_before','excess_after','change','fixed_term','variable_term']])
  save(allrows,'support_summary');save(components,'support_effects');save(validation,'support_checks')
 save(sensitivity,'support_countries');save(pilot,'support_subgroups')
 printlog('All reference values, nested feasible edge sets and forced-outcome checks passed.')
if __name__=='__main__':audit()
