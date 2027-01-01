"""Internal pre-response diagnostics. Uses sampling weights only, never any new outcome."""
from draw29 import *
from review27 import original,readbook,B
from src29 import token
from scipy.stats import norm
def put(x,n):
 v=pd.DataFrame(x)
 assert set(v.columns).isdisjoint('a wid case paper author id iid year year_id country inst institution raw rawtext rank'.split())
 v.to_csv(T/(n+'.csv'),index=False,float_format='%.12g')
 return v
controls=['balance','count','supply']
def frame():
 b,_=init();b=arm_frame(b)
 for k,j in zip(controls,[1,2,3]):
  m=Regression(100*b.route.eq('A'),b.h0,[b[v]for v in ['ln','ls'][:j-1]],b.wt.to_numpy(),b.cell,b.orig)
  b[k]=100*b.wt*m.x/m.Sxx
 f=b[b.route.isin(['O','A'])].copy()
 v=pd.read_csv(V/'allocation.csv')
 key=pd.read_csv(V/'mapping.csv',float_precision='round_trip')
 for k in controls:
  np.testing.assert_allclose(f.set_index('a').loc[key.a,k],key[k],atol=1e-12)
 assert b[b.route.eq('A')].balance.sum()>12.22
 fr=f[~f.evaluated].merge(v[['tier','N','n','mass','expansion']],on='tier',validate='m:1')
 fr['selected']=fr.a.isin(key.a)
 assert fr.groupby('tier').apply(lambda u:len(u)==u.N.iloc[0] and u.selected.sum()==u.n.iloc[0],include_groups=False).all()
 return b,f,fr,key,v
def planning():
 b,f,fr,q,v=frame();samp=fr[fr.selected].copy()
 sides=[]
 for (route,arm),j in fr.groupby(['route','arm']):
  a=j[j.selected];old=f[f.route.eq(route)&f.arm.eq(arm)&f.evaluated]
  s=a.wt*a.expansion
  ks=s**2
  sides.append(dict(route=route,arm=arm,frame_n=len(j),frame_weight=j.wt.sum(),old_n=len(old),old_weight=old.wt.sum(),new_n=len(a),strata=a.tier.nunique(),fraction=len(a)/len(j),census_strata=a[a.N==a.n].tier.nunique(),weighted_n_Kish=s.sum()**2/ks.sum(),expansion_min=a.expansion.min(),expansion_max=a.expansion.max(),ht_weight=s.sum(),ratio_to_known=s.sum()/j.wt.sum(),max_shift_pp=(a.balance*a.expansion).abs().max(),max_supply_pp=(a.supply*a.expansion).abs().max(),sum_abs_supply_pct=(a.supply*a.expansion).abs().sum()))
 o=put(sides,'design_summary');print(o[['route','arm','weighted_n_Kish','ratio_to_known','max_shift_pp','max_supply_pp']].round(3).to_string(index=False))
 rows=[];oldrows=[];zcrit=norm.ppf(.975)
 stage=[]
 for control in controls:
  start=f.loc[f.route=='A',control].sum()
  l=f[f.evaluated];oldbase=l.route.eq('A').astype(float)
  d=l[control]
  oldrows.append(dict(control=control,original=start,legacy_bridge_shift=(d*(l.vote-oldbase)).sum(),legacy_min_shift=(np.minimum(d,0)-d*oldbase).sum(),legacy_max_shift=(np.maximum(d,0)-d*oldbase).sum(),O_only=((l.vote*d)[l.route=='O']).sum(),A_only=(((l.vote-1)*d)[l.route=='A']).sum()))
  for k,j in fr.groupby('tier'):
   N=len(j);h=j.iloc[0];n=h.n;cs=j[control].values;g=j[j.selected]
   stage.append(dict(control=control,route=h.route,arm=h.arm,tier=k,N=N,n=n,mean_square=np.mean(cs**2),variance=np.var(cs,ddof=1)if N>1 else 0,unit_weight=(1-n/N)*N**2/n,actual_ss=np.sum(g[control]**2)*h.expansion**2*(1-n/N)))
 o=pd.DataFrame(stage);old=put(oldrows,'legacy_envelope')
 print(old.round(4).to_string(index=False))
 for control,select in o.groupby('control',sort=False):
  for p,q0 in [(0.05,0.10),(0.10,0.10),(0.10,0.20),(0.20,0.20),(0.5,0.5)]:
   rate=np.where(select.route=='O',p,q0)
   v=select.unit_weight*(rate*(1-rate)*select.mean_square+rate**2*select.variance)
   v0=select.actual_ss*rate*(1-rate)
   e=old.loc[old.control==control].iloc[0]
   rows.append(dict(control=control,O_separate=p,A_not_separate=q0,hw_O=zcrit*v[select.route=='O'].sum()**.5,hw_A=zcrit*v[select.route=='A'].sum()**.5,hw_combined=zcrit*v.sum()**.5,hw_approx_selected=zcrit*v0.sum()**.5,fresh_ht_variance=v.sum()))
 t=put(rows,'joint_precision');print(t[(t.O_separate==.10)&(t.A_not_separate==.20)].round(3).to_string(index=False))
 oldo=pd.read_csv(R.parent/'review28/table/O_precision.csv')
 for r in t.query('control!="count"').itertuples():
  k='unadjusted'if r.control=='balance'else'supply'
  a=oldo[oldo.budget.eq(300)&oldo.controls.eq(k)&oldo.discordance.eq(r.O_separate)]
  assert abs(a.iloc[0].additional_95_halfwidth_pp-r.hw_O)<1e-7
 # No ratings. Verify how far weighting a constant within stratum can depart from its known total.
 bnd=[]
 for key,j in fr.groupby(['route','arm']):
  for ct in controls:
   val=j[ct].sum();h=j.loc[j.selected];ht=(h[ct]*h.expansion).sum()
   bnd.append(dict(route=key[0],arm=key[1],model=ct,frame_total=val,constant_ht_total=ht,difference=ht-val))
 put(bnd,'known_total_diagnostic')
def prior():
 # No country, institution or author leaves this routine.
 from collections import Counter
 base,sub=original();b,f,fr,key,v=frame()
 raw=pd.read_parquet(CA.parent/'key_years.pq');rd=readbook(B/'Blind_check_coder_A_human.xlsx')[0];ok,orig=[],{}
 for ref,row in base[base.route.eq('O')].iterrows():
  text=rd[ref][0];prev,later=[set(token(x)for x in text[pos].splitlines()if token(x))for pos in [0,3]]
  e1,e2=[[' '+token(x)+' 'for x in str(text[pos]).splitlines()if token(x)]for pos in [1,4]]
  common=prev&later
  printboth=any(any(' '+x+' ' in v for v in e1) and any(' '+x+' ' in v for v in e2)for x in common if len(x)>=8)
  r=raw[raw.a.eq(row.a)];q={k:r[r.when.eq(k)]for k in ['old','L','L1']}
  inst={k:set(i for line in y.inst for i in line) for k,y in q.items()};share=inst['L']&inst['old']
  year=q['old'];by=year.groupby('wid').inst.apply(lambda y:set(j for i in y for j in i))
  both_years={i for i in share if year[year.inst.map(lambda x:i in x)].y.nunique()==2}
  hits={k:sum(bool(x&share)for x in q[k].groupby('wid').inst.apply(lambda y:set(j for i in y for j in i)))for k in q}
  unique_major=lambda y:max(Counter(j for i in y for j in i).values(),default=0)
  slots=Counter(j for i in by for j in i)
  leaders=[i for i,c in slots.items()if c==unique_major(by)]
  group='both separate'if row.both else 'split'if row.either else 'neither separate'
  w=b[b.a.eq(row.a)].iloc[0]
  rec=dict(origin=row.old_region,judgement=group,cases=1,shared_label=int(bool(common)),literal_full_name_in_both_address_fields=int(printboth),one_literal_line_shared=int(any(t==u and len(t.strip())>=15 for t in e1 for u in e2)),two_one=int(len(prev)==2 and len(later)==1),other_multi=int(len(prev)+len(later)>2 and not(len(prev)==2 and len(later)==1)),former_identifier_on_every_earlier_paper=int(hits['old']==len(by)),adjacent_year_identifier=int(bool(share&inst['L1'])),identifier_in_both_prior_years=int(bool(both_years)),one_confirmation_paper=int(q['L'].wid.nunique()==1),early_multiple_on_same_publication=int(any(len(t)>1 for t in by)),shared_unique_most_frequent_before=int(len(leaders)==1 and bool(set(leaders)&share)),shift_balance_pp=w.balance*row.split,shift_supply_pp=w.supply*row.split)
  ok.append(rec)
 s=pd.DataFrame(ok);agg=s.groupby(['origin','judgement']).sum(numeric_only=True).reset_index()
 table=put(agg,'pilot_process_review');print(table[['origin','judgement','cases','literal_full_name_in_both_address_fields','one_literal_line_shared','early_multiple_on_same_publication','shared_unique_most_frequent_before','shift_balance_pp','shift_supply_pp']].round(4).to_string(index=False))
 prev=pd.read_csv(R.parent/'review28/table/O_diagnostics.csv')
 assert table.cases.sum()==10 and table.shared_label.sum()==10 and prev.shared_label.sum()==10
 assert s[s.judgement.eq('both separate')].shift_balance_pp.sum()<0
 counts=[]
 for lab,sel in [('A from a hub',base.route.eq('A')&base.old_region.eq('hub')),('A from elsewhere',base.route.eq('A')&base.old_region.eq('other')),('O from a hub',base.route.eq('O')&base.old_region.eq('hub')),('O from elsewhere',base.route.eq('O')&base.old_region.eq('other')),('D control',base.route.eq('D'))]:
  z=base[sel];counts.append(dict(group=lab,n=len(z),both_separate=z.both.sum(),split=(z.one!=z.two).sum(),neither=z.either.eq(0).sum(),two_to_one=int(s[s.origin.eq('hub' if lab.endswith('a hub')else 'other')].two_one.sum())if lab.startswith('O')else None))
 put(counts,'review_s6a')
if __name__=='__main__':planning();prior()
