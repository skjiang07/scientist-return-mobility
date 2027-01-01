"""Build region- and field-specific activity stocks. One person-year per field and region,
and independently one person-year overall. All subject flags come from eligible bylines."""
from base25 import *
from numba import njit
@njit(cache=True)
def count(flags,r,y,omit,out,clean):
 for j in range(len(y)):
  z=y[j]-1993
  if z<0 or z>=32:continue
  b=flags[j]
  out[r[j],0,z]+=1
  if not omit[j]:clean[r[j],0,z]+=1
  for f in range(10,37):
   if (b>>f)&1:
    out[r[j],f,z]+=1
    if not omit[j]:clean[r[j],f,z]+=1
def build():
 size=(max(rc())+1,37,32)
 out,clean=np.zeros(size,'int32'),np.zeros(size,'int32')
 pers=read('movers',['a']);lists=[]
 for j in range(64):
  t=pd.read_parquet(WORK/'ay'/f'{j:02d}.pq')
  assert t.fields.max()<2**37 and (t.fields.min()>0)
  used=t.a.isin(pers.a)
  count(t.fields.values,t.r.values,t.y.values,used.values,out,clean)
  lists.append(t.loc[used])
  if j%16==15:printlog('bucket',j+1)
 assert out[:,0].sum()==pd.read_parquet(private('annual')).n.sum()
 v=pd.concat(lists,ignore_index=True)
 assert not v.duplicated(['a','y']).any()
 v.to_parquet(private('own_activity'),index=False)
 np.savez(NEW/'fields.npz',stock=out,external=clean)
 printlog('activities',out[:,0].sum(),clean[:,0].sum())
if __name__=='__main__':build()
