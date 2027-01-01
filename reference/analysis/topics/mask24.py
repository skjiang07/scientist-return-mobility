"""Exploratory design diagnostic. Randomly replace eligibility restrictions
with the same number of choices per row from a baseline feasible mask.
Every observed allocation remains allowed. Does not reproduce column support,
diagonal mass, cycle structure or real choice sets. No P value is calculated.
"""
from stats24 import *
from exact24 import exact,walk,connected_components
def sample_graph(a,z,gen,sweeps):
 n=len(a);ng,comp=connected_components(sp.csr_matrix(a),connection='strong')
 feasible=a&(comp[:,None]==comp[None,:])
 switch=(feasible&z).any(1)&(feasible&~z).any(1)
 ex=np.diag(z).copy().astype(float);marg=np.ones(n)
 for j in range(ng):
  t=np.flatnonzero(comp==j);size=len(t)
  if size<=1:continue
  g=np.ix_(t,t);A=feasible[g];loc=z[g]
  if A.all():p=np.full((size,size),1/size)
  elif size<=13:p=exact(A)
  else:
   p=walk(A,np.arange(size,dtype='int64'),int(gen.integers(1,2147000000)),sweeps,500)[0]
   assert np.allclose(p.sum(0),1)
  ex[t]=(p*loc).sum(1);marg[t]=np.diag(p)
 return ex,switch,marg
def generate(pool='main',draws=120,sweeps=2600,figure2b_only=False):
 a=Study(pool);d=a.d;out=[];total=[]
 for j,(old,new) in enumerate([('unlinked','joint'),('hub_initial','hub_joint'),('hub_status','hub_joint'),('status','status_joint')]):
  if figure2b_only and j:break
  hub=new.startswith('hub')
  oldz=optget(old);newz=optget(new)
  assert np.array_equal(oldz.keep,newz.keep)
  assert np.array_equal(oldz.free,newz.free)
  gen=np.random.default_rng(381100+j)
  par=(set_hub()|set_c1())
  def allowed(pair,tag):
   p=dict(links='bar',professional=True)
   p.update(par[tag])
   return a.allowed(pair,p['links'],p['professional'])
  cases=[]
  if hub:
   b=balance(d);h=np.where(d.h0==1,1.,0.);w=np.zeros(len(d));w[b.index]=b.weight*100/np.sum(b.weight*b.h0)
   H=w*h;U=w*(1-h);obs=newz.obs.values
  else:
   H=newz.keep.to_numpy(float)*(100./newz.keep.sum());U=np.zeros_like(H);obs=newz.obs.values
  def result(kind,e,s,m,rep=-1):
   r=obs-e
   return dict(before=old,after=new,source=kind,rep=rep,x=H@r-U@r,h_x=H@r,u_x=U@r,h_switch=H@s,u_switch=U@s,h_self=H@m,u_self=U@m)
  base=result('ref',oldz.exp.values,oldz.switch.values,oldz.diag.values)
  actual=result('actual',newz.exp.values,newz.switch.values,newz.diag.values)
  out.extend([base,actual])
  for key,v in d[newz.keep&newz.free].groupby(KD if hub else K):
   id=v.index.to_numpy()
   if len(id)<2 or np.all(H[id]+U[id]==0):continue
   pair=a.pair(id,'identifier');src=allowed(pair,old);goal=allowed(pair,new)
   assert (src>=goal).all()
   deg=goal.sum(1)
   shift=(deg>1)&(deg<src.sum(1))
   if not shift.any():continue
   small=np.flatnonzero(shift);idx=np.eye(len(id),dtype=bool)
   drop=(~src|idx)[small];k=deg[small]-1
   cases.append((id,src,drop,goal,small,k,pair[4]))
  for it in range(draws):
   ex=newz.exp.to_numpy().copy();sw=newz.switch.to_numpy().copy();mr=newz.diag.to_numpy().copy()
   for id,src,drop,goal,sm,k,loc in cases:
    a0=goal.copy()
    m=gen.random(drop.shape);m[drop]=2.
    a0[sm]=np.argsort(np.argsort(m,axis=1),axis=1)<k[:,None];a0[sm,sm]=True
    assert (a0<=src).all() and (a0.sum(1)==goal.sum(1)).all() and a0.diagonal().all()
    ex[id],sw[id],mr[id]=sample_graph(a0,loc,gen,sweeps)
   out.append(result('random',ex,sw,mr,it))
   if it%20==0:printlog('mask',old,it,round(out[-1]['x'],3))
  ran=pd.DataFrame(out[-draws:])
  for k in ['x','h_x','u_x','h_switch','u_switch','h_self','u_self']:
   r=ran[k]
   total.append(dict(before=old,after=new,quantity=k,draws=draws,before_val=base[k],after_val=actual[k],random_mean=r.mean(),random_sd=r.std(),q025=r.quantile(.025),q975=r.quantile(.975),actual_minus_random=actual[k]-r.mean()))
  csvout(out,'mask_draws');csvout(total,'mask_summary')
  printlog('done',old,base['x'],actual['x'],ran.x.mean(),ran.x.std())
if __name__=='__main__':generate()
