"""Geographic coding from place fields of own author addresses, without reading assigned institution identifiers."""
from gaz26 import *
import pycountry
from core26 import *
from functools import lru_cache
import re
cname={norm(c.name):c.alpha_2 for c in pycountry.countries}
cname.update({norm(k):v for k,v in {'USA':'US','U.S.A.':'US','United States of America':'US','US':'US','UK':'GB','England':'GB','Scotland':'GB','Wales':'GB','Northern Ireland':'GB','Korea':'KR','Korea South':'KR','Republic of Korea':'KR','South Korea':'KR','Russia':'RU','Iran':'IR','Hong Kong':'HK','Taiwan':'TW','Peoples Republic of China':'CN','P R China':'CN','PRC':'CN','The Netherlands':'NL'}.items()})
def item(cc,x):
 # Identify US, Canadian and other postcodes in otherwise self-contained fields. No substring city matches.
 y=re.sub(r'(?i)\b[A-Z]\d[A-Z]\s*\d[A-Z]\d\b',' ',x)
 v=re.fullmatch(r'\s*(.+?)\s+([A-Z]{2,3})[ -]+\d{3,8}(?:[- ]\d{2,5})?\s*\.?',y)
 if v and v[2].casefold() in abbrev[cc]:return [v[1],v[2]]
 y=re.sub(r'(?i)\b(?:[a-z]{1,3}[- ])?\d{3,8}(?:[- ]\d{2,5})?\b',' ',y).strip(' .-')
 # Preserve a two-letter state abbreviation if it was absorbed as a postal prefix.
 v=re.fullmatch(r'\s*([A-Z]{2,3})[ -]+\d{3,8}(?:[- ]\d{2,5})?\s*\.?',x.strip())
 if v and v[1].casefold() in abbrev[cc]:y=v[1]
 # With a zip in the US or a Canadian postal code, the field may have both city and state.
 z=re.fullmatch(r'(.+)\s+([A-Z]{2,3})',y.strip())
 if z and z[2].casefold() in abbrev[cc]:
  return [z[1],z[2]]
 return [y]
def tag(cc,raw):
 if raw is None or not isinstance(raw,str):return 0,0
 text=raw.split('@')[0]
 chunks=[s.strip()for s in re.split('[,;，；|\n]',text)if s.strip()]
 if len(chunks)<2:return 0,0
 placeset=set();cityset=set()
 for part in chunks[-5:][1 if len(chunks)<=5 else 0:]:
  key=norm(part)
  if key in cname:
   if cname[key]!=cc:return 0,0
   continue
  if len(part)>65:continue
  for tok in item(cc,part):
   k=norm(tok)
   if not k:continue
   m=places.get((cc,k),0)
   if m>0:cityset.add(m);placeset.add(m)
   p=units.get((cc,k),0)
   if p>0:placeset.add(p)
   if tok.isupper() and k in abbrev[cc]:placeset.add(abbrev[cc][k])
 return unique(placeset),unique(cityset)
def decode():
 d=pd.concat([load(x)[['a','orig']]for x in ['main','second']])
 assert d.a.is_unique
 raw=pd.read_parquet(os.environ['CA']+'/key_years.pq',columns=['a','wid','y','when','raw'])
 assert len(raw)==250848 and set(raw.a)==set(d.a)
 x=raw.merge(d,on='a',validate='m:1')
 v=x[['orig','raw']].drop_duplicates()
 ids=np.asarray([tag(*r)for r in v.itertuples(index=False,name=None)])
 v=v.assign(place=ids[:,0],city=ids[:,1])
 x=x.merge(v,on=['orig','raw'],how='left',validate='m:1')
 x['available']=x.raw.str.len().fillna(0)>0
 printlog('Decode completed',len(x),len(v),x['when'].value_counts().to_dict())
 x.drop(columns=['raw']).to_parquet(R/'private/decoded.pq',index=False)
if __name__=='__main__':decode()
