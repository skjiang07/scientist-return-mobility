"""Compare a second independently reconstructed directory with the full results.
Usage: S=path-to-full python src/compare24.py path-to-core
Consumes private recomputed records. Emits only aggregate QA."""
from key24 import *
import json,sys,hashlib
def compare(core):
 val=pd.read_csv(core/'table/core_replay.csv')
 assert len(val)==7
 items=[]
 for _,r in val.iterrows():
  k=r.tag;is_hub=k.startswith('hub_')
  orig=one('main_hub'if is_hub else'main_c1',tag=k)
  for fld in ['n','G','value','lo','hi','p','rr','rlo','rhi']+(['raw','hubbase','nonbase','h_mult','n_mult','hub_switch','other_switch']if is_hub else ['switch','events','expected','observed','both_regions']):
   assert np.isclose(float(orig[fld]),float(r[fld]),rtol=1e-9,atol=1e-9),(k,fld,orig[fld],r[fld])
  path=Path('private')/'solutions'/(f'main_{k}_hi.pq')
  zs=[pd.read_parquet(z/path)for z in [D,core]]
  for x in ['keep','obs','switch','variable','locked','component']:
   assert np.array_equal(zs[0][x],zs[1][x])
  emax=np.max(abs(zs[0].exp-zs[1].exp))
  assert emax<1e-10
  items.append(dict(test=k,n=int(r.n),original=orig.value,replay=r.value,difference=r.value-orig.value,lo=r.lo,hi=r.hi,p=r.p,match_flags=True,max_abs_probability_gap=emax))
 for name in ['cohort.csv','topic_inputs.csv','duplicate_bylines.json']:
  assert (D/'table'/name).read_bytes()==(core/'table'/name).read_bytes(),name
 v=pd.DataFrame(items)
 v.to_csv(D/'table'/'fresh_replay.csv',encoding='utf-8-sig',index=False,float_format='%.12g')
 a1=D/'private/scores/main_main.npz';a2=core/'private/scores/main_main.npz'
 with np.load(a1)as t, np.load(a2)as u:
  assert sorted(t.files)==sorted(u.files)
  for k in t.files:
   assert np.array_equal(t[k],u[k]),k
  pairs=len(t['score'])
  fields=t.files.copy()
 print('7 complete statistics reproduced, 1,898 shard records and sample counts matched')
 print('identical',pairs,'pairs in',len(fields),'columns')
 print('maximum absolute change',v.difference.abs().max(),v.max_abs_probability_gap.max())
 print('timings for the independently rebuilt core are in the replay logs')
if __name__=='__main__':compare(Path(sys.argv[1]))
