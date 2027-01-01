"""Where the difference comes from with all known-origin departures in the denominator.
Reconstruct the two ranges in Table S16. Vary the operational organisation rule.
A person with unknown return region is scored zero on measured O/A/D in these numerators.
The 'record-compatible' range follows S16, conditional on fixed origin, group membership
and the observed set of institutional IDs; it is a scenario, not a confidence interval.
"""
from bridge20 import *
def run():
 m=readp('movers').query('B <= 2014 & p0 > 0').copy()
 d=pd.read_pickle(R/'geo_all.pkl').query('p0>0').copy()
 e=readp('institutions'); pts=loc(e[e.i.isin(set(chain.from_iterable(list(d.f)+list(d.t))))])
 d['P']=d.G|np.array([not set(pts[i]for i in x if i in pts).isdisjoint({pts[i]for i in y if i in pts}) for x,y in zip(d.f,d.t)])
 reg=e.set_index('i').rprimary.to_dict()
 d['permits']=[any(reg.get(i,0) in (0,p)for i in v)for v,p in zip(d.t,d.p0)]
 h=[]
 for pool in ('leavers','returnees'):
  q=m.merge(d[['a','O','G','P','S','p1','permits']],how='left'if pool=='leavers'else'inner',on='a',validate='1:1')
  q=balance(q)
  rows=q.groupby(KD).weight.first(); weights=rows.values
  flagged=q.p1.eq(0)
  def get(mask):
   return (100.*(mask*1.).groupby([q[k] for k in KD+['h0']]).mean().unstack().reindex(rows.index))
  for rule in 'OGP':
   hit=q[rule].eq(True)
   ao=q.S.eq(True)&~hit
   oo=q.S.eq(True)&hit
   a=get(ao);o=get(oo);s=get(q.S.eq(True))
   assert np.allclose(s,a+o)
   for miss,keep in (('anywhere',flagged & ~hit),('record_compatible',flagged & ~hit & q.permits.eq(True))):
    u=get(keep)
    for target,t in [('A',a),('O',o),('S',s),('A_minus_O',a-o)]:
     obs=t[1]-t[0]
     rec=dict(pool=pool,n=len(q),systems=q.orig.nunique(),rule=rule,route=target,missing=miss,possible_A=int(keep.sum()),hub=np.average(t[1],weights=weights),nonhub=np.average(t[0],weights=weights),**wild(obs,weights,t.index.get_level_values('orig')))
     if target=='A':
      rec.update(range_min=np.average(obs-u[0],weights=weights),range_max=np.average(obs+u[1],weights=weights))
      if rule=='O':
       vv=rd('unknown_regions',H/'results');v=vv[(vv.n==len(q))&(vv.rule=={'anywhere':'miss','record_compatible':'possible'}[miss])].iloc[0]
       assert np.allclose([v.known_only,v.unknown,v.lower,v.upper],[rec['mid'],rec['possible_A'],rec['range_min'],rec['range_max']])
     if target=='A'or miss=='anywhere':h.append(rec)
 x=pd.DataFrame(h);table(x,'additional_departures')
 print(x[x.pool=='leavers'][['rule','route','missing','mid','lower','upper','possible_A','range_min','range_max']].round(3).to_string(index=False))
if __name__=='__main__':run()
