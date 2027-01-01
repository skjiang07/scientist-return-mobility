"""Independent diagnostic of lexical overlap. No names, addresses or keys are exported."""
import os,sys,re,unicodedata
from pathlib import Path
import numpy as np
import pandas as pd
from review27 import original,readbook,CA,B
from controls28 import save
R=Path(os.environ['R'])
def clean(s):
 z=unicodedata.normalize('NFKD',s.casefold())
 z=''.join('' if unicodedata.category(c)=='Mn'else c for c in z)
 return ' '.join(re.findall(r'[^\W_]+',z,flags=re.U))
def words(t):
 return [clean(e)for e in t.splitlines() if clean(e)]
def strict(f,g):
 return int(any(e==k and len(e)>=15 for e in f for k in g))
def includes(f,labels):
 return int(any(' '+n+' ' in ' '+e+' 'and len(n)>=8 for n in labels for e in f))
def analyse():
 d,_=original()
 forms,manual=readbook(B/'Blind_check_coder_A_human.xlsx')
 assert any('closest link' in line['A']for line in manual)
 rows=[]
 for j,t in d.iterrows():
  p=forms[j][0];b=words(p[1]);a=words(p[4])
  shared=set(words(p[0]))&set(words(p[3]))
  id_text=int(bool(shared));contains_both=includes(a,shared)*includes(b,shared)
  rows.append(dict(group=t.route,call='both' if t.both else 'split' if t.either else 'neither',n=1,
   shared=id_text,displayed_label_printed_both_sides=contains_both,
   exact_matching_line=strict(a,b),missing_print=int(not a or not b)))
 z=pd.DataFrame(rows)
 print(save(z.groupby(['group','call'],as_index=False).sum(numeric_only=True),'lexical').to_string(index=False))
if __name__=='__main__':analyse()
