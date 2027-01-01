"""Local privacy screen. Never export person names or the temporary lookup."""
from pathlib import Path
import pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc
import os,sys,json,pandas as pd,time
R=Path(os.environ['R']);V=R/'private';P=Path(os.environ['P']);SN=P/'data/openalex_snapshot_2026-10-14/parquet'
def go():
 new=set(pd.read_parquet(V/'independent.pq',columns=['a']).a)
 old=set(pd.read_csv(Path(os.environ['K'])/'KEY.csv',usecols=['a']).a)
 auto=set(pd.read_csv(Path(os.environ['CA'])/'readers/reader2_key.csv',usecols=['a']).a)
 ids=new|old|auto
 assert len(old)==140 and len(autos:=auto)==2572 and len(new)==420
 wanted=pa.array(['https://openalex.org/A%d'%int(a) for a in ids])
 chunks=json.loads((SN/'authors/manifest.json').read_text())['files'];found={}
 for j,item in enumerate(chunks):
  path=SN/item['url'].split('/parquet/')[1]
  f=pq.ParquetFile(path);k=f.read(columns=['id'],use_threads=False)['id']
  keep=pc.is_in(k,value_set=wanted)
  if pc.any(keep).as_py():
   n=f.read(columns=['display_name'],use_threads=False)['display_name']
   for a,t in zip(k.filter(keep).to_pylist(),n.filter(keep).to_pylist()):
    i=int(a.split('/A')[-1]);assert i not in found;found[i]=t or ''
  if j%75==0:print(time.strftime('%T'),j,len(chunks),len(found),flush=True)
 print('overall matches',len(found),len(ids),'new matches',len(set(found)&new),flush=True)
 assert len(set(found)&new)==420
 (V/'focal.json').write_text(json.dumps(found,ensure_ascii=False))
if __name__=='__main__':go()
