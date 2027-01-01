"""Read-only check of discordance. Do not export any case or location identifiers."""
import os,sys,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import fisher_exact,binomtest
from review27 import original,readbook,CA,B
R=Path(os.environ['R'])
def save(x,name):
 d=pd.DataFrame(x)
 assert set(d.columns).isdisjoint('a wid case id email raw inst route_key subject paper_id name key score_id'.split())
 d.to_csv(R/'table'/(name+'.csv'),index=False,float_format='%.12g')
 return d
def run():
 d,_=original()
 forms,_=readbook(B/'Blind_check_coder_A_human.xlsx')
 z=d.loc[(d.route=='O')]; q=pd.read_parquet(CA.parent/'key_years.pq')
 q=q[q.a.isin(z.a)].copy()
 diag=pd.read_parquet(CA/'reading_quality.pq').set_index('a')
 stats=[]
 for i,t in z.iterrows():
  part=q[q.a==t.a]
  p=forms[i][0]
  labels=[p[k].splitlines()for k in [0,3]]
  common=set(labels[0])&set(labels[1])
  raw={w:part[part.when.eq(w)] for w in ['old','L','L1']}
  ids={k:set(j for line in v.inst for j in line) for k,v in raw.items()}
  shared=ids['old']&ids['L']
  overlap=lambda k:raw[k][raw[k].inst.apply(lambda line:bool(shared.intersection(line)))]
  complete_before=overlap('old').wid.nunique()==raw['old'].wid.nunique()
  r=diag.loc[t.a]
  stats.append(dict(origin=t.old_region,call='both' if t.both else 'split' if t.either else 'neither',
    n=1,shared_label=int(len(common)>0),shared_id=int(bool(shared)),
    two_to_one=int(len(labels[0])==2 and len(labels[1])==1),
    any_multiple=int(len(labels[0])>1 or len(labels[1])>1),
    covered_both_departure_years=int(overlap('old').y.nunique()==2),all_pre_works=int(complete_before),
    same_in_confirmation_pair=int(bool(shared&ids['L1'])),
    old_label_match_by_program=int(r.oldname_L),one_work_confirm=int(raw['L'].wid.nunique()==1)))
 zq=pd.DataFrame(stats)
 summ=save(zq.groupby(['origin','call'],as_index=False).sum(numeric_only=True),'O_diagnostics')
 print(summ.to_string(index=False))
 assert zq.shared_label.sum()==zq.shared_id.sum()==10
 discord=zq[zq.call=='both']
 assert len(discord)==discord.covered_both_departure_years.sum()==discord.all_pre_works.sum()==2
 # CI for a descriptive *binary call*, not the error in the weighted regression.
 tests=[]
 for lab,xx in [('both','both'),('either','either')]:
  t=z.groupby('old_region')[xx].agg(['sum','size']);counts=np.array([t['sum'],t['size']-t['sum']]).T
  ft=fisher_exact(counts,alternative='two-sided')
  for arm,row in t.iterrows():
   x=int(row['sum']);n=int(row['size']);cl,cu=binomtest(x,n).proportion_ci(method='exact')
   tests.append(dict(rule=lab,origin=arm,yes=x,n=n,share=x/n,exact_lower=cl,exact_upper=cu,Fisher_two_sided=ft.pvalue))
 print(save(tests,'O_binary').to_string(index=False))
 h=z[z.old_region.eq('hub')].split.to_numpy();n=z[z.old_region.eq('other')].split.to_numpy()
 votes=np.r_[n,h];delta=n.mean()-h.mean()
 from itertools import combinations
 arr=[]
 for s in combinations(range(10),4):
  mask=np.isin(np.arange(10),s)
  arr.append(votes[mask].mean()-votes[~mask].mean())
 p=(np.abs(arr)>=abs(delta)-1e-12).mean()
 print('fractional difference, label permutation p',delta,p)
 (R/'audit/controls.json').write_text(json.dumps(dict(match_rate_140=float(d.same3.mean()),unanimous_A=d[d.route.eq('A')].groupby('old_region').both.sum().to_dict(),unanimous_O=z.groupby('old_region').both.sum().to_dict(),half_vote_rate=z.groupby('old_region').split.mean().to_dict(),permutation_two_sided=p,allocations=len(arr)),indent=2)+'\n')
if __name__=='__main__':run()
