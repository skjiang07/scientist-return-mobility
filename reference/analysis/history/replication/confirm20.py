from bridge20 import *
sys.path.insert(0,str(H/'analysis'))
import common as pub
def confirmation():
 t=pub.sample(pub.returns(pub.movers()),'main')
 x=pub.institutions(t)
 T0=t.copy()
 rows=[];summ=[]
 for rule,r in zip(pub.THREE,'OGP'):
  S=(t.p0==t.p1).values
  f=pub.Links(t,x,rule);o=f.O&S
  assert np.all(f.O==o)
  for nm,ky,bal in [('official',KD,KD),('narrow_field',K0,K0),('own_hub_status',KD+['h0'],KD),('field_hub_status',K0+['h0'],K0),('return_year_bin',KD+['lband'],KD+['lband'])]:
   t['lband']=np.maximum(0,(t.L-2000)//5)
   e=pub.expected_region(t,~o,ky,f.pairs,seed=11)
   z=t.assign(A=1.*(S&~o),new_exp=np.where(o,0,np.where(np.isnan(e),S,e)))
   a=h_stats(z,bal,nm,r,'new_exp');rows+=a
   if nm=='official':
    d=balance(z,bal)
    v=d.assign(a1=d.w*d.A,e1=d.w*d.new_exp).groupby(['orig','h0']).agg(an=('a1','sum'),en=('e1','sum'),w=('w','sum'),cases=('a','size')).unstack()
    obs=v.an/v.w;exp=v.en/v.w;diff=obs-exp;oe=obs/exp
    pc=[]
    for ix in v.index:
     pc.append(dict(rule=r,orig=ix,mass=v.w.loc[ix,1],n0=v.cases.loc[ix,0],n1=v.cases.loc[ix,1],a0=obs.loc[ix,0],a1=obs.loc[ix,1],e0=exp.loc[ix,0],e1=exp.loc[ix,1],r0=oe.loc[ix,0],r1=oe.loc[ix,1],d=(diff.loc[ix,1]-diff.loc[ix,0]),obs_diff=(obs.loc[ix,1]-obs.loc[ix,0])))
    xg=pd.DataFrame(pc)
    for min_event in [0,1,3,5]:
     g=xg[(xg.e0*xg.mass>min_event)&(xg.e1*xg.mass>min_event)]
     summ.append(dict(rule=r,min_expected_balanced=min_event,n=len(g),hub_raw_above=(g.obs_diff>0).sum(),hub_excess_above=(g.d>0).sum(),hub_ratio_below=(g.r1<g.r0).sum(),both=((g.r1<g.r0)&(g.d>0)).sum()))
    print(rule,'official',np.round([u['value']for u in a],4),flush=True)
  table(pd.DataFrame(rows),'hub_scales_official')
  table(pd.DataFrame(summ),'hub_signs')
if __name__=='__main__':confirmation()
