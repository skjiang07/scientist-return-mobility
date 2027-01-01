from stats24 import *
def evaluate(pool):
 a=Study(pool);d=a.d
 res=[];tests=[];com=[]
 for typ in ['initial','revised']:
  for var in ['yes','no','ends']:
   if pool!='main' and var!='yes':continue
   name=typ+'_'+var
   settings=dict(address=name,rule='group',sweeps=16000)
   for joint in [False,True]:
    tag='local_'+name+('_joint' if joint else '_link')
    z=a.outcome(tag,professional=joint,**settings)
    if not joint:other=z
    else:
     assert np.all(other.keep==z.keep)
     tests.append(dict(pool=pool,contrast=tag,**c1diff(d,z,other)))
    res.append(dict(pool=pool,name=name,joint=int(joint),tag=tag,**c1stat(d,z,extrainfo=True,verbose=True)))
   if var=='ends':continue
   for joint in [False,True]:
    tag='hub_'+name+('_joint' if joint else '_initial')
    z=a.outcome(tag,scope='fig4',scheme_id='D',links='preserve' if joint else '',professional=joint,**settings)
    assert np.all(z.obs.values <= get('hub_initial',pool).obs.values)
    c,_,_=hubstat(d,z,plus=True)
    com.append(dict(pool=pool,name=name,joint=int(joint),tag=tag,**c))
    if not joint:other=z
    else:tests.append(dict(pool=pool,contrast=tag,**hubdiff(d,z,other)))
   csvout(res,pool+'_address_local');csvout(com,pool+'_address_hub');csvout(tests,pool+'_address_paired')
 csvout(res,pool+'_address_local');csvout(com,pool+'_address_hub');csvout(tests,pool+'_address_paired')
if __name__=='__main__':
 for pool in ['main','second']:evaluate(pool)
