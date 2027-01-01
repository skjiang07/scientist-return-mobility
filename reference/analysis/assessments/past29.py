"""Private diagnostic, aggregate results only. No network, no outside calls."""
from clean29 import *
from review27 import K,readbook,B
def run():
 m=R/'rebuilt/private/addresses'
 orig=Path(os.environ['CA'])/'readers/reader2_key.csv'
 key=pd.read_csv(m/'cases_key.csv');k2=pd.read_csv(orig)
 assert key.equals(k2) or key.sort_values('case').reset_index(drop=True).equals(k2.sort_values('case').reset_index(drop=True))
 assert len(key)==2782 and key.a.nunique()==2572 and key.repeat.sum()==210
 auto={}
 for p in (m/'cases').glob('batch_*.txt'):
  for code,txt in re.findall(r'CASE (\d+)\n(.+?)(?=\nCASE |\Z)',p.read_text(),re.S):
   assert int(code)not in auto
   auto[int(code)]=txt.strip()
 assert set(auto)==set(key.case)
 older,other=[readbook(B/f'Blind_check_coder_{c}_human.xlsx')[0] for c in 'AB']
 assert {v:t[0]for v,t in older.items()}=={v:t[0]for v,t in other.items()}
 ky=pd.read_csv(K/'KEY.csv').set_index('case');p=people()
 assert len(older)==len(ky)==140
 def screen(label,x):
  counts=Counter()
  for a,s in x:
   nm=token(p[a]).strip();checkable=len(nm.split())>=2 and len(nm.replace(' ',''))>=6
   full=' '+nm+' ' in ' '+token(s)+' '
   full_rev=' '+' '.join(nm.split()[::-1])+' 'in' '+token(s)+' '
   marker=bool(re.search(r'(?i)corresponding author|contact:\s+|author for correspondence',s))
   counts.update(dict(n=1,screenable=int(checkable),full=int(full and checkable),reverse_only=int(checkable and not full and full_rev),matched_long=int(full and checkable and len(nm.replace(' ',''))>=10),marker=int(marker),email=int(bool(re.search(r'\b[\w.+-]+@[\w.-]+\.\w+\b',s))),url=int(bool(re.search(r'(?i)https?://|www\.',s))),orcid=int(bool(re.search(r'\b\d{4}-\d{4}-\d{4}-\d{3}[\dX]\b',s)))))
  return dict(material=label,**dict(counts))
 table=[screen('Historical reconstruction, unique',[(r.a,auto[r.case])for r in key.itertuples()if r.repeat==0]),screen('Historical human forms, all displayed fields',[(ky.loc[k,'a'],'\n'.join(v[0]))for k,v in older.items()]),screen('Historical human forms, address fields',[(ky.loc[k,'a'],v[0][1]+'\n'+v[0][4])for k,v in older.items()])]
 u,g,q,d,counts=pools()
 table.append(screen('New evidence, unique',[(i,'\n'.join(d[i,'old']+d[i,'L']))for i in u.a]))
 table=pd.DataFrame(table);table.to_csv(TA/'screen29.csv',index=False)
 print(table.to_string(index=False),flush=True)
 print('Original key matches all regenerated case metadata. This does not establish what was transmitted.',flush=True)
if __name__=='__main__':run()
