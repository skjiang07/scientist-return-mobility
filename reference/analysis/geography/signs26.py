"""Enumerate all Rademacher signs for departure comparisons.
Avoid reliance on Monte Carlo for stars close to a threshold. The same sign vector
and its negative have identical statistics, so one country is fixed positive.
No add-one when enumerating (the observed configuration is included).
"""
from core26 import *
from flows25 import tracking
import numba as nb
@nb.njit(cache=True)
def qualify(a,b,sq,vv,cut):
 hits=0
 for i in range(len(a)):
  for j in range(len(b)):
   z=a[i,0]+b[j,0];zp=a[i,1]+b[j,1]
   if z*z>=(sq-2*z*zp+z*z*vv)*cut*(1-1.e-11):hits+=1
 return hits
@lru_cache(None)
def signs(g):
 i=np.arange(2**g)[:,None]
 return (((i>>np.arange(g))%2)*2.-1.)
def enum(num,den):
 a=num/den.sum();f=den/den.sum();theta=a.sum()
 se2=np.sum((a-theta*f)**2);vv=np.sum(f*f);m=(len(f)-1)//2
 cuts=np.c_[a,f,a*f,f*f]
 left=(signs(m)@cuts[:m])+cuts[-1]
 right=signs(len(f)-m-1)@cuts[m:-1]
 total=len(left)*len(right)
 assert total==2**(len(f)-1)
 def calc(null):
  x=left[:,::2]-null*left[:,1::2];y=right[:,::2]-null*right[:,1::2]
  n=qualify(x,y,np.sum((a-null*f)**2),vv,(theta-null)**2/se2)
  return n/total
 assert calc(theta)==1.
 def side(s):
  l=0.;h=np.sqrt(se2)*4
  while calc(theta+s*h)>.05:
   h=h*1.5
   assert h<200
  for i in range(24):
   m=(h+l)/2
   if calc(theta+s*m)>.05:l=m
   else:h=m
  return theta+s*(l+h)/2
 return dict(value=theta,p=calc(0.),vectors=total,lo=side(-1),hi=side(1))
def run():
 z=tracking(load(),'main')
 n=z.groupby(CEL+['h0']).size().unstack().dropna().min(axis=1)
 a=z.merge(n.rename('cap').reset_index(),on=CEL)
 assert len(a)==62667
 v22=pd.read_csv(Path(os.environ['G'])/'data/hub_departures.csv').set_index('outcome')
 v25=pd.read_csv(RES/'balanced.csv').query('pool=="main" and denominator=="departures" and grouping=="orig.period.dom"').set_index('measure')
 rows=[]
 for k,v in [('national','returned'),('S','observed_S'),('O','observed_O'),('A','observed_A'),('D','observed_D'),('D_to_H',None),('D_to_U',None),('missing','missing')]:
  percent=a.groupby(CEL+['h0'])[k].mean().unstack()*100.
  scores=(percent[1]-percent[0])*n
  num=scores.groupby(level=0).sum();den=n.groupby(level=0).sum()
  assert (num.index==den.index).all()
  stats=enum(num.to_numpy(),den.to_numpy())
  assert np.isclose(v25.loc[k,'value'],stats['value'])
  H=np.average(percent[1],weights=n);U=np.average(percent[0],weights=n)
  assert np.isclose(H-U,stats['value'])
  rows.append(dict(measure=k,n=len(a),cells=len(n),clusters=len(num),U=U,H=H,**stats,previous_p=v22.loc[v,'p'] if v else None,repeat_p=v25.loc[k,'p']))
  printlog(k,stats)
 t=save26(rows,'departure_exact')
 assert np.max(abs(t.p-t.repeat_p))<.006
 print(t.round(7).to_string(index=False))
if __name__=='__main__':run()
