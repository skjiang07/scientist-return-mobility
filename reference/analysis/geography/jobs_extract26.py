"""Replicate frozen ORCID parse. Also retain a numeric ADM1 code from the public job's own city and region.
No person name, persistent iD, free-text field or employer name is written. Only local intermediate data."""
from pathlib import Path
import os,sys,importlib,io,time,json
import pandas as pd
from gaz26 import jobcode
R=Path(os.environ['R26']);s=Path(os.environ['S']);sys.path.insert(0,str(s/'repo'/'prepare'))
o=importlib.import_module('10_orcid_histories')
def fields(xml,kind):
 a=xml.find(b"<activities:"+kind+b"s")
 b=xml.find(b"</activities:"+kind+b"s>",a)
 if a<0 or b<0:return
 opening,closing=b"<"+kind+b":"+kind+b"-summary",b"</"+kind+b":"+kind+b"-summary>"
 a=xml.find(opening,a,b)
 while a>=0:
  e=xml.find(closing,a,b)
  if e<0:raise ValueError("Missing closing tag")
  yield xml[a:e]
  a=xml.find(opening,e,b)
def run():
 tick=time.time()
 org,link=o.Organisations(),o.linked_ids()
 print('matches',len(link),len(org.number),len(org.name),flush=True)
 assert len(link)>=103982
 kept=left=total=0
 folder=R/'private'/'jobs';folder.mkdir(exist_ok=True)
 rows=[]
 def write():
  if not rows:return
  df=pd.DataFrame.from_records(rows,columns=o.COLUMNS+['textregion'])
  df=df.astype(dict(person='int32',j='int32',b='int16',u='int8',e='int16',v='int8',client=bool,textregion='int16'))
  df.to_parquet(folder/('%07d.pq'%kept),compression='zstd',index=False)
  rows.clear()
 with o.gzip.open(o.ORCID/'ORCID_2026_10_summaries.tar.gz','rb')as archive:
  for name,xml in o.files(io.BufferedReader(archive,1<<20)):
   if not name.endswith('.xml'):continue
   total+=1
   if total%1000000==0:print('read',total,'kept',kept,'elapsed',round(time.time()-tick),flush=True)
   if name[-23:-4]in link:
    left+=1
    continue
   if xml.count(b'<employment:employment-summary')<2:continue
   work=o.entries(xml,b'employment',org,o.role)
   if len({x[2]for x in work if x[2]and 1900<=x[3]<=2026})<2 or not any(x[0]>=0 for x in work):continue
   study=o.entries(xml,b'education',org,o.degree)
   raw=list(fields(xml,b'employment'))
   assert len(raw)==len(work)
   for tup,r in zip(work,raw):
    assert tup[2]==o.text(r,b'country')
    t=jobcode(tup[2],o.text(r,b'region'),o.text(r,b'city'))
    rows.append((kept,*tup,t))
   for tup in study:rows.append((kept,*tup,0))
   kept+=1
   if kept%25000==0:write()
 write()
 d=pd.concat((pd.read_parquet(p)for p in sorted(folder.glob('*.pq'))),ignore_index=True)
 print('parsed',total,left,kept,len(d),flush=True)
 assert (total,left,kept,len(d))==(31152265,103982,377177,2394630)
 assert d.person.is_monotonic_increasing and d.person.nunique()==kept
 d[o.COLUMNS].to_parquet(o.people('job_histories'),compression='zstd',index=False)
 (R/'table'/'orcid_read.json').write_text(json.dumps(dict(records=total,candidate_links=len(link),linked_excluded=left,retained=kept,entries=len(d)),indent=2))
if __name__=='__main__':run()
