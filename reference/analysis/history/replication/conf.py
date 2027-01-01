from pathlib import Path
import zipfile,os,sys,hashlib,json,csv,collections,re,shutil,io,math
from itertools import *
from collections import Counter,defaultdict
from functools import lru_cache
import numpy as np,pandas as pd
from scipy import stats
import duckdb, pyarrow.parquet as pq
P,W,M,F,T,B,K,OUT=[Path(os.environ[n]) for n in "P W M F T B K OUT".split()]
D=M/'supporting/data'
DL=Path(os.environ.get('HISTORICAL_INPUTS', T/'archive'))
Z=T/'evidence'
L=T/'live'
H=T/'repo'
for p in (Z,L,T/'logs',T/'previews',T/'drafts',T/'private'):p.mkdir(exist_ok=True)
def sha(f):return hashlib.sha256(f if type(f)==bytes else f.read_bytes()).hexdigest()
def rd(tab,base=D,**kwargs):return pd.read_csv(base/(tab+('.csv' if not tab.endswith('csv') else '')),keep_default_na=False,na_values=[''],**kwargs)
def shortf(f):return f.relative_to(T) if f.is_relative_to(T) else f.name
def js(p,data):p.write_text(json.dumps(data,indent=2,ensure_ascii=False,default=str)+'\n')
