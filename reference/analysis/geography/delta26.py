"""Pair the two topic benchmarks on identical people and destination totals.
Aggregate support and cross-country differences in matching probabilities."""
from stats24 import *
R=Path(os.environ['R26'])
def run():
 d=Study('main').d
 src=R/'topics/table/core_replay.csv'
 t=pd.read_csv(src).set_index('tag')
 rows=[]
 for tag,a,b in [('unlinked','unlinked','joint'),('supply','noties_supply_bands','joint_supply_band'),('hub','hub_initial','hub_joint')]:
  x=optget(a);y=optget(b)
  assert np.array_equal(x.keep,y.keep) and np.array_equal(x.obs,y.obs)
  if tag!='hub':
   assert x.keep.sum()==t.loc[a,'n'] and np.array_equal(x.cell,y.cell)
   sel=x.keep
   wt=np.ones(sel.sum())
   v=stat(d.orig[sel],100*(x.exp[sel]-y.exp[sel]),wt)
  else:
   u,g=aggregates(d,x);w,g2=aggregates(d,y)
   assert u.index.equals(w.index) and np.allclose(u.mass,w.mass)
   v=stat(u.index,100*(u.he-u['ne']-w.he+w['ne']),u.mass)
  assert abs(t.loc[b,'value']-t.loc[a,'value']-v['value'])<1.e-7
  rows.append(dict(subset=tag,n=t.loc[b,'n'],before=t.loc[a,'value'],after=t.loc[b,'value'],**v))
 table=pd.DataFrame(rows)
 print(table.round(5).to_string(index=False))
 table.to_csv(R/'table/topic_paired.csv',encoding='utf-8-sig',float_format='%.12g',index=False)
 t.reset_index().to_csv(R/'table/topic_replay.csv',encoding='utf-8-sig',float_format='%.12g',index=False)
if __name__=='__main__':run()
