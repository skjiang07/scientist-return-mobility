"""Fixed gazetteer, no organization labels or locations. Names must match whole fields."""
from pathlib import Path
import re,unicodedata,os,collections,csv,zipfile,io,json,functools
work=Path(os.environ['RETURN_WORK'])
geog=Path(os.environ['RETURN_GEOGRAPHY'])
ccs=set('AT AU BR CA CH CN DE ES FI FR GR IL IN IR IT JP KR MY NL NZ PL PT RU SE US'.split())
def norm(x):
 x=unicodedata.normalize('NFKD',x.casefold()).replace('ł','l').replace('ø','o')
 return ' '.join(re.sub(r'[\W_]+','', ''.join(z for z in part if not unicodedata.combining(z)))for part in x.split()).replace(' ','')
def gaz():
 codes=json.loads((work/'codes.json').read_text())['region']
 units,places={},{}
 def insert(tab,cc,name,rid):
  key=norm(name)
  if len(key)<3 and not re.search(r'[\u3040-\u9fff\uac00-\ud7af]',key):return
  if not key or key.isnumeric():return
  h=(cc,key)
  tab[h]=rid if tab.get(h,rid)==rid else -1
 with open(geog/'admin1CodesASCII.txt') as f:
  for code,u,v,id0 in csv.reader(f,delimiter='\t',quoting=csv.QUOTE_NONE):
   if code[:2] not in ccs:continue
   for name in (u,v):insert(units,code[:2],name,codes[code])
 with zipfile.ZipFile(geog/'cities500.zip')as z,z.open(next(k for k in z.namelist()if k.endswith('.txt')))as f:
  for row in csv.reader(io.TextIOWrapper(f,encoding='utf-8'),delimiter='\t',quoting=csv.QUOTE_NONE):
   cc=row[8];code=cc+'.'+row[10]
   if cc not in ccs or code not in codes:continue
   for name in set(row[1:3]):insert(places,cc,name,codes[code])
 return codes,units,places
codes,units,places=gaz()
# The same letters have different meanings in different countries.
abbrev={cc:{}for cc in ccs}
for cc in ('US','CA','AU','BR'):
 for code,num in codes.items():
  if code[:2]==cc and code[3:].isalpha():abbrev[cc][code[3:].casefold()]=num
for country,seq in [('CA','AB:01 BC:02 MB:03 NB:04 NL:05 NS:07 NT:13 NU:14 ON:08 PE:09 QC:10 SK:11 YT:12'),('AU','ACT:01 NSW:02 NT:03 QLD:04 SA:05 TAS:06 VIC:07 WA:08')]:
 for entry in seq.split():
  k,v=entry.split(':')
  if country+'.'+v in codes:abbrev[country][k.lower()]=codes[country+'.'+v]
def unique(s):
 k=set(v for v in s if v and v>0)
 return next(iter(k)) if len(k)==1 else -1 if k else 0
@functools.lru_cache(maxsize=65000)
def jobcode(cc,region,city):
 if cc not in ccs:return 0
 u=norm(region);v=norm(city)
 adm=units.get((cc,u),abbrev[cc].get(u,0))
 loc=places.get((cc,v),0)
 return unique([adm,loc])
