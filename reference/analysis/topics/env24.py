from pathlib import Path
import os,sys,math,json,hashlib,time,collections
import numpy as np,pandas as pd
from scipy import sparse as sp,stats
import pyarrow.parquet as pq
S=Path(os.environ.get('S',Path(__file__).resolve().parents[1])).resolve()
P=Path(os.environ['P'])
WORK=S/'private'; PEOPLE=WORK/'people'; RES=S/'table'; NEW=WORK/'ext'
for f in [NEW,RES,WORK/'solutions',WORK/'scores',WORK/'stocks',S/'logs']:f.mkdir(exist_ok=True,parents=True)
os.environ.update(RETURN_WORK=str(WORK),RETURN_PEOPLE=str(PEOPLE),RETURN_RESULTS=str(S/'repeat'),PYTHONDONTWRITEBYTECODE='1')
sys.path.insert(0,str(S/'repo'/'analysis'))
sys.path.insert(0,str(S/'repo'/'prepare'))
import common as pub
profile_root=Path(os.environ.get('Y',S/'m12'));top=profile_root/'downloads'
def read(n,columns=None):return pd.read_parquet(PEOPLE/(n+'.pq'),columns=columns)
def private(n):return NEW/(n+'.pq')
def csvout(frame,name):
 df=pd.DataFrame(frame)
 assert not (set(df.columns)&set('a i author author_id author_name case case_id person j wid index0 pid'.split()))
 df.to_csv(RES/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.12g')
 return df
def inputs(name):return pd.read_csv(RES/(name+'.csv'),keep_default_na=False)
def tojson(n,r): (RES/(n+'.json')).write_text(json.dumps(r,indent=2,ensure_ascii=False,default=lambda t:t.item() if isinstance(t,np.generic) else str(t))+'\n')
def version():return '24'
def load(pool='main'):
 return pd.read_parquet(private('people_'+pool))
def flag(d,rule):
 return d[rule].to_numpy(bool)
def printlog(*args):print(time.strftime('%H:%M:%S',time.gmtime()),*args,flush=True)
rules=['identifier','group','site']
