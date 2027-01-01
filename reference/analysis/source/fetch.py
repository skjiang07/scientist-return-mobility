"""Same OpenAlex snapshot as the seven-leaf projection. No search by individual.
Fetch only topic and reported byline identifiers. ID field is private and not distributed.
"""
import os,sys,json,hashlib,io,threading,struct,time,random,concurrent.futures as cf
from pathlib import Path
import pyarrow as pa,pyarrow.compute as pc,pyarrow.parquet as pq
import requests
os.umask(0o077)
root=Path("m12"); d=root/'downloads';p=root/'private'
for f in [d/'topics',d/'records',p/'pid',p/'sparse']:f.mkdir(exist_ok=True,parents=True)
cols=['primary_topic.id','authorships.list.element.raw_orcid']
tls=threading.local()
pa.set_cpu_count(2);pa.set_io_thread_count(2)
def data(m,a,b):
 if not hasattr(tls,'s'):tls.s=requests.Session()
 url='https://openalex.s3.amazonaws.com/'+m['key']; v=m['vid']
 for k in range(8):
  try:
   with tls.s.get(url,params={'versionId':v},headers={'Range':f'bytes={a}-{b-1}','Accept-Encoding':'identity'},timeout=(12,66),stream=True)as r:
    if r.status_code!=206 or r.headers.get('Content-Range')!=f"bytes {a}-{b-1}/{m['size']}" or r.headers.get('x-amz-version-id')!=v:raise ValueError((r.status_code,r.headers.get('Content-Range')))
    content=r.content
    if len(content)!=b-a:raise ValueError('incomplete')
    return content
  except Exception:
   if k==7:raise
   time.sleep(random.uniform(.35,1)*min(2**k,20))
def run(k,pool):
 stem=f'{k:04d}'; m=json.loads((Path('cache/pins')/(stem+'.json')).read_text()); n=m['size']
 part=d/'topics'/(stem+'.parquet');rec=d/'records'/(stem+'.json');ids=p/'pid'/(stem+'.pq')
 if rec.is_file() and ids.is_file() and part.is_file():
  v=json.loads(rec.read_text())
  assert v['vid']==m['vid'] and v['output']==part.stat().st_size and v['private_size']==ids.stat().st_size
  return v
 cap=min(n,64000+int(.00043*n));tail=data(m,n-cap,n);assert tail[-4:]==b'PAR1'
 need=struct.unpack('<I',tail[-8:-4])[0]+8
 if need>cap:tail=data(m,n-need,n-cap)+tail;cap=need
 meta=pq.read_metadata(io.BytesIO(tail))
 assert meta.num_rows==m['rows']
 tasks=[]
 for j in range(meta.num_row_groups):
  g=meta.row_group(j);seen=set()
  for i in range(g.num_columns):
   c=g.column(i)
   if c.path_in_schema not in cols:continue
   seen.add(c.path_in_schema);a=c.dictionary_page_offset if c.has_dictionary_page else c.data_page_offset;b=min(a+c.total_compressed_size,n-cap)
   if b>a:tasks.append((a,b,pool.submit(data,m,a,b)))
  assert seen==set(cols)
 f=p/'sparse'/(stem+'.pq');dig=hashlib.sha256()
 try:
  with f.open('wb')as out:
   out.write(b'PAR1');out.seek(n-cap);out.write(tail)
   for a,b,r in tasks:
    raw=r.result();out.seek(a);out.write(raw);dig.update(raw)
   dig.update(tail)
  t=pq.ParquetFile(f).read(columns=cols).replace_schema_metadata(None).combine_chunks();t.validate(full=True);assert len(t)==m['rows'] and t.num_columns==2
  topic=t['primary_topic'].chunk(0).flatten()[0]
  ids0=pc.fill_null(pc.cast(pc.utf8_slice_codeunits(topic,start=22),pa.int32()),0)
  assert (pc.sum(pc.starts_with(topic,pattern='https://openalex.org/T')).as_py() or 0)==len(t)-topic.null_count
  write=pa.table({'topic':ids0})
  temp=part.with_suffix('.tmp');pq.write_table(write,temp,compression='zstd',row_group_size=80000);temp.replace(part)
  auth=t['authorships'].chunk(0);auth=pc.list_flatten(auth).field('raw_orcid')
  j=pc.indices_nonzero(pc.is_valid(auth));raw=pc.take(auth,j)
  q=pa.table({'slot':pc.cast(j,pa.int32()),'raw':raw})
  temp=ids.with_suffix('.tmp');pq.write_table(q,temp,compression='zstd');temp.replace(ids)
  r=dict(part=k,key=m['key'],vid=m['vid'],size=n,rows=m['rows'],projection_sha256=m['sha256'],cols=cols,reads=len(tasks)+1,bytes=cap+sum(b-a for a,b,_ in tasks),output=part.stat().st_size,sha256=hashlib.sha256(part.read_bytes()).hexdigest(),private_size=ids.stat().st_size,range_digest=dig.hexdigest(),topics_nonnull=len(t)-topic.null_count,slots=len(auth),raw_present=len(j))
  temp=rec.with_suffix('.tmp');temp.write_text(json.dumps(r));temp.replace(rec)
  return r
 finally:f.unlink(missing_ok=True)
def main():
 ks=list(map(int,sys.argv[1:])) if sys.argv[1:]else list(range(1898))
 st=time.time();nr=0;count=0;nb=0;nraw=0;err=[]
 with cf.ThreadPoolExecutor(13)as pool,cf.ThreadPoolExecutor(5) as tasks:
  fs={tasks.submit(run,k,pool):k for k in ks}
  for res in cf.as_completed(fs):
   try:v=res.result()
   except Exception as e:
    print('ERROR',fs[res],repr(e));err.append(fs[res])
    if len(err)>7:
     for z in fs:z.cancel()
     raise
    continue
   count+=1;nr+=v['rows'];nb+=v['bytes'];nraw+=v['raw_present']
   if count<6 or count%25==0 or count==len(ks):print(count,'parts',round(time.time()-st,2),'s',nr,'works',round(nb/1e6,1),'MB',nraw,'byline keys')
 if err:raise ValueError(err)
 if len(ks)==1898:assert nr==464765485
if __name__=='__main__':main()
