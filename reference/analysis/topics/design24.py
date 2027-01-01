"""Audit the legacy 140-case sampling design only, without using ratings.
Short plan and unsigned weights are not the results of independent reviewers.
"""
from stats24 import *
def run():
 kdir=P/'initial_key'
 raw=P/'printed_addresses'/'readers'
 f=kdir/'KEY.csv'
 assert f.read_bytes()==(kdir/'KEY_do_not_open_before_coding_is_finished.csv').read_bytes()
 k=pd.read_csv(f);assert len(k)==140 and k.a.nunique()==k['case'].nunique()==140
 d=load()
 assert set(k.a)<=set(d.a)
 assert dict(k.route.value_counts())=={'A':120,'O':10,'D':10}
 assert (k.set_index('a').route==pd.Series(np.where(d.identifier,'O',np.where(d.S,'A','D')),index=d.a).loc[k.a].values).all()
 b=balance(d)
 q=d[~d.identifier&(d.S==1)].copy()
 q['weight']=q.a.map(b.set_index('a').weight).fillna(0)
 q['arm']=np.where(q.h0==1,'hub','other')
 sub=k.query("route=='A'")
 assert (q.set_index('a').loc[sub.a,'arm'].values==sub.old_region.values).all()
 q['draw']=q.a.isin(k.a)
 q['inside']=q.weight>0
 d1=pd.read_csv(raw/'private_reader_outcomes.csv').set_index('a')
 st=pd.read_csv(raw/'address_strata.csv')
 out=[];base=[]
 for arm,r in q.groupby('arm'):
  w=r.loc[r['draw']&r.inside,'weight'];w=w/w.sum()
  base.append(dict(arm=arm,raw=len(r),drawn=r['draw'].sum(),comp=r.inside.sum(),inside_draw=len(w),effective=1/(w@w),compare_systems=r.loc[r.inside,'orig'].nunique(),systems_in_draw=r.loc[r.inside&r['draw'],'orig'].nunique(),max_weight=w.max()))
  for cl in ['reader1','reader2']:
   w0=st[st.reader==cl]
   for lab in ['same','different','not readable']:
    t=r[r.a.map(d1[cl])==lab]
    mass=w0[arm+'_'+lab.replace(' ','_')].sum()
    assert abs(t.weight.sum()-mass)<1e-5,(mass,t.weight.sum())
    max_pp=100*t.weight.sum()/w0.mass.sum()
    rr=t[t['draw']]
    wn=rr.loc[rr.inside,'weight']
    out.append(dict(arm=arm,automatic_method=cl,automatic_label=lab,total=len(t),eligible=t.inside.sum(),n_draw=len(rr),n_eligible=rr.inside.sum(),effective=0 if wn.sum()==0 else wn.sum()**2/(wn@wn),population_weight=mass,max_percentage_points=max_pp,empty_weighted_cell=(len(rr)==0 and mass>0),sample_systems=rr.orig.nunique()))
 x=csvout(base,'blind_sample_design')
 y=csvout(out,'blind_strata_design')
 assert sorted(x.inside_draw)==[58,60]
 print(x.round(2).to_string(index=False))
 print(y[['arm','automatic_method','automatic_label','n_draw','n_eligible','max_percentage_points','empty_weighted_cell']].round(3).to_string(index=False))
if __name__=='__main__':run()
