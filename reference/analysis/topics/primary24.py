"""Minimal replay using a newly reconstructed set of people and profiles."""
from stats24 import *
def main():
 a=Study('main')
 q=set_c1()|set_hub()
 out=[]
 for k in ['unlinked','joint','status_joint','hub_initial','hub_joint','noties_supply_bands','joint_supply_band']:
  par=q[k]
  z=a.outcome(k+'_hi',sweeps=45000,seed=9034,**par)
  t=hubstat(a.d,z,plus=True)[0] if k.startswith('hub_') else c1stat(a.d,z,extrainfo=True)
  out.append(dict(tag=k,**t))
  printlog(k,t['n'],t['value'],t.get('p'))
 csvout(out,'core_replay')
if __name__=='__main__':main()
