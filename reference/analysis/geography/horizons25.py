"""Align observable follow-up to five years and compare cohorts on shared country-domain cells.
The older ten-year cohort's short follow-up is a subset, not a new replication."""
from base25 import *
from spread25 import agg,cells
from flows25 import counts
def evaluate(dx,keys,label):
 d=dx[dx.D].reset_index(drop=True)
 n=d.groupby(keys+['sample','h0']).size().unstack(['sample','h0']).dropna()
 assert len(n.columns)==2*d['sample'].nunique()
 df=d.merge(n.min(axis=1).rename('cap').reset_index(),on=keys)
 w=df.cap/df.groupby(keys+['sample','h0']).a.transform('size')
 # For each group, weight every observed stratum by the smallest group size in that stratum.
 # The contribution to a difference-in-differences algebraic contrast is paired by country.
 out=[]
 samples=sorted(df['sample'].unique())
 for x in samples+(['new_minus_old']if len(samples)>1 else []):
  use=(df['sample']==x)if x in samples else np.ones(len(df),dtype=bool)
  y=df[use];weight=w[use];den=weight*(y['sample']==y['sample'].min())*(y.h0==0)
  turn=np.where(y['sample']=='old',-1,1)if x not in samples else np.ones(len(y))
  for name,v in [('actual',y.h1),('expected',y.D_field),('gap',y.h1-y.D_field)]:
   s=pub.Stat(y.orig,100*v*weight*(1-2*y.h0)*turn,den)
   out.append(dict(design=label,metric=name,sample=x,eligible=len(d)if x not in samples else (d['sample']==x).sum(),retained=len(y),cells=len(n),**summaries(s)))
 return out
def main():
 a=pd.read_parquet(private('cap_main'))
 b=pd.read_parquet(private('cap_second'))
 h=ranked(active5())
 q=[]
 d=a[a.k<=5].assign(sample='old');f=b.assign(sample='new')
 assert not set(d.a)&set(f.a)
 for name,t in [('old',d),('new',f)]:
  z=counts(t)
  c=cells(t,h,False)
  v=agg(c)
  q.append(dict(pool=name,**z,**{'C_'+k:w for k,w in v.items()}))
 csvout(q,'short_cohorts')
 w=[]
 for tag,df in [('old',d),('new',f)]:w.extend(evaluate(df,CEL,'within'))
 full=pd.concat([d,f],ignore_index=True)
 for keys in [['orig'],['orig','dom'],['orig','field']]:
  w.extend(evaluate(full,keys,'across_'+'.'.join(keys)))
 z=csvout(w,'horizons')
 print(z[z.metric.eq('gap')][['design','sample','retained','value','lo','hi','p']].round(3).to_string(index=False))
if __name__=='__main__':main()
