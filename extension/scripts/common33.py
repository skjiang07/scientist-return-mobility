"""I/O and fixed definitions for the internal profile tests. Python 3.12."""
import os, sys, time, math, json
from pathlib import Path
os.umask(0o077)
if not __debug__:
    raise SystemExit("Leave assertions enabled.")
for k in ["OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"]:
    os.environ[k]="1"
import numpy as np
import pandas as pd

def directory(env, default):
    return Path(os.environ.get(env,default)).expanduser().resolve()
ROOT=directory("P02_ROOT",os.environ.get("R",Path(__file__).resolve().parents[1]))
REPO=directory("P02_REPO",os.environ.get("RR",ROOT/"scientist-return-migration"))
RUN=directory("P02_REPLAY",ROOT/"rebuild")
RAW=RUN/"private"
PEO=RAW/"people"
EXT=RAW/"ext"
PRIV=ROOT/"private"
TAB=ROOT/"tables"
FIG=ROOT/"figures"
LOG=ROOT/"logs"
for p in (PRIV,TAB,FIG,LOG,ROOT/"numba",ROOT/"mpl"):p.mkdir(exist_ok=True,parents=True)
os.environ.update(NUMBA_CACHE_DIR=str(ROOT/"numba"),MPLCONFIGDIR=str(ROOT/"mpl"))
PLAN="feed6a17e51b1cc7698f271359248834c3113a29cbbf015d402a58d6a43de2e1"
CONTROL=["logpapers","logtopics","logcareer","self_prior","co_prior","log_number","log_size","year"]
KEY=["orig","p0","period","field"]
GROUPS=["orig","dom","period","h0"]
LABELS={0:"Unknown",1:"Life sciences",2:"Social sciences",3:"Physical sciences",4:"Health sciences"}
LABELTIME={0:"1998-2004",1:"2005-2011",2:"2012-2014"}
def pop(name):
    return pd.read_parquet(PRIV/(name+".pq"))
def store(name,d):
    assert name.isidentifier()
    d.to_parquet(PRIV/(name+".pq"),index=False)
def log(*args):
    print(time.strftime("%H:%M:%S",time.gmtime()),*args,flush=True)
def agg(name,rows):
    assert name.isidentifier()
    t=pd.DataFrame(rows)
    forbidden=set("index0 a j wid id identifier_id author coauthor_id lat lon email city p0 p1 person name inst family profile_id raw paper author_id person_id case subject_id seed_id key_id".split())
    assert set(t).isdisjoint(forbidden),set(t)&forbidden
    assert len(t)>0,name
    t.to_csv(TAB/(name+".csv"),index=False,float_format="%.12g",encoding="utf-8-sig")
    return t
def readtable(name):
    return pd.read_csv(TAB/(name+".csv"),keep_default_na=False,na_values=[""])
def align(x,y,tol=1e-7):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol,equal_nan=True)
def historical():
    os.environ.update(T=str(RUN),S=str(RUN),RETURN_PEOPLE=str(PEO),RETURN_WORK=str(RAW),
                      RETURN_RESULTS=str(RUN/"repeat"),Y=str(RUN/"m12"))
    os.environ.setdefault("P",str(RUN))
    sys.path[:0]=[str(REPO/"analysis/topics"),str(RUN/"repo/analysis"),str(RUN/"repo/prepare")]
def first(f):
    return next(iter(f))
def categories(vals):
    return pd.factorize(vals,sort=True)
def remap(d,k):
    if k=="dom":return d.dom.map(LABELS)
    if k=="period":return d.period.map(LABELTIME)
    if k=="h0":return d.h0.map({0:"other",1:"hub"})
    return d[k].astype(str)

def frame(which="main",stage="all"):
    """Returnees located at both ends. Later covers five years. Never drop O and D in Au."""
    d=pop("analysis")
    m=d.placed.eq(1)
    if which=="main":m &= d.B.le(2014)
    elif which=="later":m &= d.B.gt(2014)
    elif which=="five":m &= d.B.le(2014)&d.k.le(5)
    elif which=="early_train":m &= d.B.le(2009)&d.k.le(5)
    elif which=="first_through_2014":m &= d.B.le(2014)&d.k.le(5)&d.L.le(2014)
    else:raise KeyError(which)
    if stage=="yes":m &= d.papers.gt(0)
    return d.loc[m].copy().reset_index(drop=True)

def balanced(d,var="T",keys=KEY,restriction=None):
    q=d.copy() if restriction is None else d.loc[restriction].copy()
    assert q[var].isin((0,1)).all(),var
    q["cell"]=pd.MultiIndex.from_frame(q[keys]).factorize(sort=False)[0]
    sides=q.groupby(["cell",var],observed=True).a.transform("size")
    overlap=q.groupby("cell")[var].transform("nunique").eq(2)
    q["arm_size"]=sides
    q["mass"]=q.groupby("cell").arm_size.transform("min")
    q=q[overlap].copy()
    q["w"]=q.mass/q.arm_size
    assert np.isclose(q.w[q[var]==0].sum(),q.w[q[var]==1].sum())
    return q.reset_index(drop=True)
def unit(d):
    x=d.copy()
    x["w"]=1.
    return x.reset_index(drop=True)
def selected(d,mask):
    return d.loc[mask].copy().reset_index(drop=True)
def standard_stats(d):
    c=d.groupby("orig").w.sum()
    return dict(n=len(d),countries=d.orig.nunique(),regions=d.p0.nunique(),
                cells=d.cell.nunique() if "cell" in d else np.nan,
                eff_countries=c.sum()**2/(c*c).sum(),eff_people=d.w.sum()**2/(d.w*d.w).sum(),
                weight=d.w.sum(),events=int(d.Au.sum()),p_event=100*np.average(d.Au,weights=d.w))
