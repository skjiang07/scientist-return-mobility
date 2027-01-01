"""Rebuild the pre-move arrays from the locked works projection and the aligned topic column.
All shards checked by digest before parsing. No raw addresses or ORCIDs read.
"""
from env24 import *
import pyarrow as pa, pyarrow.compute as pc
import importlib,io
from concurrent.futures import ProcessPoolExecutor
pr=importlib.import_module('05_papers')
src=Path(os.environ['RETURN_WORKS'])
late='late' in sys.argv[1:]
written=WORK/('later' if late else '.')
for k in ('external','focal','trace'):
 (written/k).mkdir(parents=True,exist_ok=True)
def setup():
 global focus,units,tm
 pr.prepare()
 u=read('person_index');e=read('institutions',['i'])
 focus=pr.table(u.a.to_numpy('int64'),u.index0.to_numpy('int64')+1)
 units=pr.table(e.i.to_numpy('int64'),np.arange(len(e),dtype=np.int64)+1)
 tm=np.zeros(16000,'int16');tax=pd.read_csv(top/'taxonomy.csv')
 tm[tax.topic]=tax.field
def scan(k):
 tag=f'{k:04d}';p=written/'trace'/(tag+'.json')
 if p.exists():return json.loads(p.read_text())
 m=json.loads((top/'records'/(tag+'.json')).read_text())
 raw=(src/(tag+'.parquet')).read_bytes()
 q=(top/'topics'/(tag+'.parquet')).read_bytes()
 assert hashlib.sha256(raw).hexdigest()==m['projection_sha256'],tag
 assert hashlib.sha256(q).hexdigest()==m['sha256'],tag
 t=pq.ParquetFile(pa.BufferReader(raw)).read(columns=['id','publication_year','type','primary_topic','authorships.list.element.author.id','authorships.list.element.institutions.list.element.id']).combine_chunks()
 tp=pq.ParquetFile(pa.BufferReader(q)).read()['topic'].to_numpy().astype(np.int16)
 assert len(t)==len(tp)==m['rows']
 y=pc.fill_null(t['publication_year'].chunk(0),0).to_numpy() if len(t)else np.empty(0)
 ty=pc.is_in(t['type'].chunk(0),value_set=pa.array(list(pr.TYPES))).to_numpy(zero_copy_only=False)
 sel=ty&(y>=2018)&(y<=2022) if late else ty&(y>=1989)&(y<=2024)
 fields=pr.number(t['primary_topic'].chunk(0).flatten()[0].flatten()[0],len('https://openalex.org/fields/')).to_numpy()
 bad=(tm[tp]!=fields);tp[bad]=0
 info=dict(part=k,works=len(t),sha256_work=m['projection_sha256'],sha256_topic=m['sha256'],supplement=int(m.get('slots')is None),bad_field=int(bad.sum()),profile=0,external=0,blocked=0)
 if sel.any():
  tp=tp[sel];t=t.filter(pa.array(sel)).combine_chunks()
  au=t['authorships'].chunk(0);by=pc.list_flatten(au)
  auids=pr.number(by.field('author').field('id')).to_numpy()
  ao=pr.look_up(auids,*focus)-1
  row=pc.list_parent_indices(au).to_numpy()
  yr=y[sel][row].astype(np.int16)
  focal=ao>=0;other=~focal
  teams=np.diff(au.offsets.to_numpy())
  hits=np.zeros(len(t),bool);hits[row[focal]]=1
  info['blocked']=int(hits.sum())
  inst=by.field('institutions');iid=pr.number(pc.list_flatten(inst).field('id')).to_numpy()
  c,r=pr.place(inst.offsets.to_numpy(),pr.look_up(iid,*pr.TABLE))
  # A second independent read for year-specific geography, including 2019 to 2024.
  # Compact each record to one unique author, year, region, field on each shard.
  # The independently confirmed single-location profile filter is applied later.
  tfield=fields[sel]
  ok=pr.HOME[r] & (yr>=1993) & (auids>0)
  if ok.any():
   import duckdb
   place=pa.table(dict(a=auids[ok],y=yr[ok],r=r[ok],f=tfield[row[ok]].astype(np.int8)))
   dest=WORK/'az'/ (tag+'.pq')
   duckdb.sql('select distinct a,y,r,f from place').write_parquet(str(dest),compression='zstd')
   info['activity']=int(ok.sum())
  if focal.any() and not late:
   ix=row[focal];ids=pr.number(t['id'].chunk(0)).to_numpy()
   table=pa.table(dict(index0=ao[focal].astype('int32'),yr=yr[focal],wid=ids[ix],topic=tp[ix],team=teams[ix].astype('int32'),r=r[focal],cid=c[focal],recovered=np.full(focal.sum(),bool(info['supplement']))))
   pq.write_table(table,WORK/'focal'/(tag+'.pq'),compression='zstd');info['profile']=len(table)
  key=pr.look_up(iid,*units)-1
  person=pc.list_parent_indices(inst).to_numpy()
  ext=(other&(auids>0)&(auids!=9999999999)&(yr>=1991)&(yr<= (2022 if late else 2017))&(r>0)&~hits[row]&(tp[row]>0))[person]&(key>=0)
  if ext.any():
   i=person[ext]; jj=key[ext];b=auids[i]-5000000000
   assert (b>=0).all()and(b<2**28).all() and not focal[i].any() and not hits[row[i]].any()
   table=pa.table(dict(a=b.astype('int32'),y=(yr[i]-1991).astype('int8'),j=jj.astype('int32'),topic=tp[row[i]],small=teams[row[i]]<=20))
   pq.write_table(table,written/'external'/(tag+'.pq'),compression='zstd');info['external']=len(table)
 p.write_text(json.dumps(info))
 return info
if __name__=='__main__':
 (WORK/'az').mkdir(parents=True,exist_ok=True)
 st=time.monotonic()
 with ProcessPoolExecutor(4,initializer=setup) as pool:
  out=[]
  for j,r in enumerate(pool.map(scan,range(1898))):
   out.append(r)
   if (j+1)%125==0:printlog('verified and read',j+1,'elapsed',round(time.monotonic()-st))
 u=csvout(out,'later_inputs' if late else 'topic_inputs')
 assert len(u)==1898 and u.part.nunique()==len(u)
 print(u.drop(columns=['part','sha256_work','sha256_topic']).sum())
