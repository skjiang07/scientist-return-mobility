"""Monotone sensitivity of the decomposition. Paper's denominator stays fixed.
If a stricter definition only splits a recorded ID, it cannot add counterfactual
O matches. Therefore the benchmark is unchanged or falls. This is a mathematical
stress bound on the point estimate, not a confidence bound on actual employment.
"""
from pathlib import Path
import os
import pandas as pd,numpy as np
def run():
 T=Path(os.environ['R'])/'table'
 z=pd.read_csv(T/'pathways.csv').query("definition=='full' and contrast=='institution_share' and rule=='identifier'").iloc[0]
 b=pd.read_csv(T/'O_design_frame.csv')
 N=z['n'];O=z.O;S=O+z.A;den=N*z.region_x/100;num=N*z.org_x/100
 assert abs(100*num/den-z.value)<1e-7 and b.full_frame.sum()==O
 cl={'none':0,'two_actual':2,'nonhub_two_one':b.loc[(b.arm=='other')&(b['shape']=='two-one'),'full_frame'].sum(),
 'all_two_one':b.loc[b['shape']=='two-one','full_frame'].sum(),
 'all_nonhub_multiple':b.loc[(b.arm=='other')&(b['shape']!='one-one'),'full_frame'].sum(),
 'all_nonhub':b.loc[b.arm=='other','full_frame'].sum(),
 'all_multiple':b.loc[b['shape']!='one-one','full_frame'].sum()}
 out=[]
 for k,m in cl.items():
  out.append(dict(scenario=k,removed=int(m),fraction_O_pct=100*m/O,
       excess_region_people=den,excess_org_people=num,minimum_share_pct=100*(num-m)/den,
       maximum_drop_pp=100*m/den,observed_O_share_local_pct=100*(O-m)/S))
 t=pd.DataFrame(out)
 print(t.iloc[:,[0,1,2,5,6,7]].round(4).to_string(index=False))
 t.to_csv(T/'decomposition_bounds.csv',index=False,float_format='%.12g')
 a=[]
 for level in [.85,.80,.75,2/3,.50]:
  m=int(np.ceil(num-den*level))
  a.append(dict(level=level,at_least_removed=m,at_least_pct_O=100*m/O,continuous_pct=100*(num-level*den)/O))
  assert (num-m)/den<=level<(num-m+1)/den
 u=pd.DataFrame(a);print(u.round(4).to_string(index=False))
 u.to_csv(T/'decomposition_threshold.csv',index=False,float_format='%.12g')
if __name__=='__main__':run()
