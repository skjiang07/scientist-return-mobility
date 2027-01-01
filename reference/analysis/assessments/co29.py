"""Transient expanded name screen restricted to people in local paper-author rows of the sampled papers."""
from src29 import *
import pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc,duckdb,time
def run():
 n=people()
 u,g,_,_=get(False)
 p=R/'rebuilt/private/people/paper_authors'
 assert (p.parent/'paper_list.pq').is_file()
 m=g[['a','wid']].drop_duplicates()
 con=duckdb.connect(config={'threads':3,'memory_limit':'1200MB'})
 c=con.execute(f"SELECT DISTINCT a, j FROM m JOIN read_parquet('{p}/[0-9]*.pq') p USING(wid) WHERE j>0 AND a<>j").fetchdf()
 print('coauthor links',len(c),'unique',c.j.nunique(),flush=True)
 ids=set(c.j);missing=ids-set(n)
 S=Path(os.environ['P'])/'data/openalex_snapshot_2026-10-14/parquet'
 wanted=pa.array(['https://openalex.org/A%d'%int(j)for j in missing])
 for j,item in enumerate(json.loads((S/'authors/manifest.json').read_text())['files']):
  f=pq.ParquetFile(S/item['url'].split('/parquet/')[1]);k=f.read(columns=['id'],use_threads=False)['id']
  keep=pc.is_in(k,value_set=wanted)
  if pc.any(keep).as_py():
   v=f.read(columns=['display_name'],use_threads=False)['display_name']
   for i,t in zip(k.filter(keep).to_pylist(),v.filter(keep).to_pylist()):
    n[int(i.split('/A')[-1])]=t or ''
  if j%100==0:print(time.strftime('%T'),j,len(set(n)&ids),flush=True)
 found={int(a):[n[i] for i in sorted(set(v.j))if n.get(i)]for a,v in c.groupby('a')}
 (V/'transient.json').write_text(json.dumps(found,ensure_ascii=False))
 print('in snapshot',len(set(n)&ids),'links with name',sum(map(len,found.values())),flush=True)
if __name__=='__main__':run()
