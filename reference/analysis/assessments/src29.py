from pathlib import Path
import numpy as np,pandas as pd,os,re,sys,json,unicodedata,importlib
from collections import Counter
R=Path(os.getenv("R",Path(__file__).resolve().parents[1]));V=R/'private';AU=R/'audit';D=R/'docs';TA=R/'table'
repo=R/'rebuilt/repo';sys.path.insert(0,str(repo/'addresses'))
src=importlib.import_module("03_cases_for_model")
plain=src.plain
def token(x):
 return ' '.join(re.findall(r'[^\W_]+', plain(str(x).casefold())))
def people():
 f=V/'focal.json'
 assert f.is_file(),'Run names29 before the restricted name screen.'
 return {int(a):v for a,v in json.load(f.open()).items()}
def get(strict=True):
 u=pd.read_parquet(V/'independent.pq');q=pd.read_parquet(Path(os.environ['CA'])/'key_years.pq')
 q=q[q.a.isin(u.a)&q.when.isin(['old','L'])].merge(u[['a','prevA','lastA','L','orig']],on='a',validate='m:1')
 assert len(q)==5152
 assert ((q.when=='old')&((q.y==q.prevA)|(q.y==q.lastA))|(q.when=='L')&(q.y==q.L)).all()
 path=R/'rebuilt/private/people/institutions.pq'
 if not strict and not path.exists():path=Path(os.environ['W'])/'lab/private/entities.pq'
 country=pd.read_parquet(path,columns=['i','cc']).set_index('i').cc.to_dict()
 def kind(t):
  if not isinstance(t.raw,str) or not t.raw.strip():return 'empty'
  if len(t.inst):
   return 'home' if any(country.get(i)==t.orig for i in t.inst) else 'abroad'
  pr=src.countries(t.raw)
  return 'plausible' if not pr or t.orig in pr else 'other'
 q['kind']=[kind(t)for t in q.itertuples()]
 g=q[q.kind.isin(['home','plausible'])].copy()
 return u,g,q,country
def namebits(name):
 w=token(name).split()
 if len(w)<2:return {}
 d={'exact':w,'reversed':w[::-1],'firstlast':[w[0],w[-1]],'lastfirst':[w[-1],w[0]],'shift':[w[-1]]+w[:-1],'shift2':w[1:]+[w[0]]}
 for p,q in [(w[0],w[-1]),(w[-1],w[0])]:
  if len(p)>=3:
   d['ini'+p]=[q[:1],p];d['fin'+p]=[p,q[:1]]
 return {k:' '.join(v) for k,v in d.items() if len(''.join(v))>=4}
def matches(a,s,names):
 t=' '+token(s)+' '
 return sorted(set(b for b,p in namebits(names[a]).items() if ' '+p+' 'in t))
if __name__=='__main__':
 n=people();u,g,q,c=get(False);print('counts',q.kind.value_counts().to_dict(),'sides',g.groupby(['a','when']).ngroups)
 print('loc',len(c),q.inst.explode().map(c).isna().sum(),len(q))
 print('markers',[(p,g.raw.str.contains(p,case=False).sum().item())for p in [r'@',r'http|www\.|orcid',r'\[.*\]',r'\b(?:are|is|were|was|with)\b',r'\b(?:author|correspond|contact|e-?mail|prof\.|ph\.?d|M\.?D\.?\b)',r'\b[A-Z]\.[A-Z]\.',r'\b\d{4,}',r'\d',r'\(.*\)',r'#',r'<|>|\\|\{|\}',r'^\W']])
 print(Counter(w for t in g.itertuples() for w in matches(t.a,t.raw,n) if not w.startswith(('ini','fin'))))
 print('notes lengths',g.drop_duplicates(['a','raw','when']).groupby(['a','when']).size().describe().round(1).to_dict())
