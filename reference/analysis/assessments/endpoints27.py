"""Exploratory checks on the ten O comparisons, and one-institution endpoints."""
from project27 import *
from scipy.stats import bootstrap
def go():
 r,d,st=make()
 t=r.loc[r.vote.notna()].copy()
 t['single']=t.nold.eq(1)&t.nnew.eq(1)
 t['agree']=~t.vote.eq(.5)
 t['agreement_one']=t.a.map(d.set_index('a').one)
 t['agreement_two']=t.a.map(d.set_index('a').two)
 rows=[]
 for (route,single,arm),g in t.groupby(['route','single','arm']):
  rows.append(dict(route=route,single=single,origin=arm,n=len(g),both_sep=g.vote.eq(1).sum(),one_sep=g.vote.eq(.5).sum(),both_same=g.vote.eq(0).sum(),agree=g.agree.sum(),sep=g.vote.sum(),sep_pct=100*g.vote.mean(),old_name_found=g.printed.sum()if route=='O'else None))
 print(write(pd.DataFrame(rows),'endpoint_diagnostics').round(2).to_string(index=False))
 # Stress with every origin in the frame, not only the review sites.
 out=[]
 for m,tag in [(r.nold.gt(0),'main'),(r.nold.eq(1)&r.nnew.eq(1),'single'),(~((r.nold>1)&(r.nnew==1)),'omit_multiple_to_one'),(~((r.nold==2)&(r.nnew==1)),'omit_two_to_one')]:
  k=r.loc[m].drop(columns=["w"]);b,_,_=c.hub_cells(k,k.route.eq('A'))
  one=b.route.eq('A').to_numpy(float)
  w=100*b.wt.values*(2*b.h0.to_numpy(float)-1)/b[b.h0.eq(1)].wt.sum()
  result=dict(subset=tag,n_pool=len(k),n=len(b),clusters=b.orig.nunique(),original=one@w)
  for rd in readers:
   a,beta=params(d,rd)
   h0=beta/np.maximum(a,1)
   code=np.column_stack([(b.arm.eq(z)&b[rd].eq(q)).to_numpy(float)for z,q in cats])
   assert np.array_equal(one,code.sum(1))
   result[rd+'_full_rates']=w@code@h0
  out.append(result)
 print(write(pd.DataFrame(out),'exclude_multi').round(3).to_string(index=False))
 # New diagnostic. Where the protocol asks raters to choose the closest link in a set of names,
 # report whether a name label occurs on both sides for the O controls.
 y=t.loc[t.route.eq('O')]
 print('O with printed-name signal',y.groupby(['arm','vote']).agg(n=('printed','size'),printed=('printed','sum')).to_string())
 # Independent recalculation of weighted, crude contrasts using counts from the two types of region.
 q=r[r.route.eq('A')&r.vote.notna()]
 val=0; expansion=[]
 for arm,e in q.groupby('arm'):
  all_=r[r.arm.eq(arm)]
  mean=(all_.w*all_.route.eq('A')).sum()/all_.w.sum()
  sign=1 if arm=='hub'else -1
  val+=sign*mean*e.vote.mean()*100
  total=int(all_.route.eq('A').sum())
  mass=all_.w.sum()
  miss=(e.w*(1-e.vote)).sum()
  correction=100*miss*total/(len(e)*mass)
  expansion.append(dict(origin=arm,frame=total,draw=len(e),positive_weights=e.w.gt(0).sum(),total_weight=mass,weighted_A_pct=mean*100,weighted_loss=miss,loss_pp=correction,adjusted_pct=100*mean-correction))
 tab=write(pd.DataFrame(expansion),'survey')
 eq=tab.adjusted_pct.iloc[0]-tab.adjusted_pct.iloc[1]
 np.testing.assert_allclose(eq,pd.read_csv(T/'design.csv').set_index('controls').loc['none','design'],atol=1e-10)
 print(tab.round(5).to_string(index=False))
 print('expansion from raw votes',val)
 print('N controls',len(y),'positive names counts',y.printed.sum())
if __name__=='__main__':go()
