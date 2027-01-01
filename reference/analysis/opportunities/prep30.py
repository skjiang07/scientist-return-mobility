from split28 import *
import pickle
R=Path(os.environ['R']);prev=Path(os.environ['R29'])/'table'
def unres(L):return float(np.trace(L)-L.sum()/len(L))
def prep(lab):
 st=Study('second' if lab=='second' else 'main');d=st.d;x=st.affil
 u=(~d.linked)&(~d.identifier)&(d.papers>0)
 if lab=='one-one':
  for c in ['old','new']:u &= d.a.map(x[x[c]].groupby('a').i.nunique()).eq(1)
 z=d[u];z=z.loc[z.groupby(scheme['Fb']).a.transform('size')>=2]
 assert len(z)=={'main':3532,'one-one':2272,'second':826}[lab]
 out=[];met=[]
 for num,(key,g)in enumerate(z.groupby(scheme['Fh'],sort=True)):
  pair=st.pair(g.index.values,'identifier');L=np.ascontiguousarray(pair[4]);A=np.ascontiguousarray(st.allowed(pair,'bar',True))
  assert np.all(A.diagonal()) and np.array_equal(g.S.to_numpy(),L.diagonal())
  src=pd.factorize(g.p0)[0].astype('int64')
  ng=len(np.unique(src));n=len(g);obs=int(np.trace(L))
  sub=g.groupby(['number_band','size_band'],sort=True).indices
  sets=list(sub.values());K=len(sub);ms=[len(y)for y in sets]
  assert min(ms)>=2 and sum(ms)==n
  ans=solve(A,L,fingerprint(9034,key,'identifier'),45000)
  e0=obs-(ans['p']*L).sum();e1=f1=q1=ss=cs=nu0=pure0=0.
  base_effect=L.diagonal()-(ans['p']*L).sum(1)
  scores={};cnts=np.bincount(src);srcpairs=sum(cnts*(cnts-1))
  for ix in sets:
   m=np.ix_(ix,ix);subkey=tuple(g.iloc[ix[0]][scheme['Fb']])
   ai=solve(A[m],L[m],fingerprint(9034,subkey,'identifier'),45000)
   delta=np.trace(L[m])-(ai['p']*L[m]).sum()
   scores[tuple(np.sort(ix))]=float(delta)
   e1+=delta;f1+=int(ai['flips'].sum());q1+=unres(L[m])
   ct=np.bincount(src[ix]);cs+=sum(ct*(ct-1))
   if (ct>0).sum()==1:
    ss+=len(ix);pure0+=base_effect[ix].sum()
    assert abs(delta)<1e-6
   if ai['hi']!=ai['lo']:nu0+=len(ix)
  if K==1:assert abs(e1-e0)<1e-10
  ne=min(ms);T=sum(r*(r-1)for r in ms)
  q0=unres(L);qR=q0*(n-K)/(n-1)
  group=dict(pool=lab,cell=num,country=key[0],period=int(key[1]),hub=int(key[3]),n=n,obs=obs,k=K,origins=ng,pairs=srcpairs,total_ref_pairs=n*(n-1),total_sub_pairs=T,real_pure_n=int(ss),same_pairs=int(cs),art_same_pairs=T*srcpairs/(n*(n-1)),full_pure=int(ng==1)*n,coarse=e0,real=e1,coarse_v=int(ans['flips'].sum()),real_v=int(f1),agg_change_n=int(nu0),real_pure_loss=pure0,unconstrained_coarse=q0,unconstrained_real=q1,unconstrained_random=qR)
  met.append(group);out.append((A,L,src,sets,dict(group,subscores=scores),base_effect,ans["flips"]))
 t=pd.DataFrame(met);ref=pd.read_csv(prev/'same_pool.csv');ref=ref[ref.pool==lab].set_index('method')
 assert np.isclose(100*t.real.sum()/len(z),ref.loc['Fb','value'],atol=1e-8)
 assert np.isclose(100*t.coarse.sum()/len(z),ref.loc['Fh','value'],atol=1e-8)
 assert t.real_v.sum()==ref.loc['Fb','variable_people']and t.coarse_v.sum()==ref.loc['Fh','variable_people']
 assert t.agg_change_n.sum()==ref.loc['Fb','variable_cells_n']
 t.to_csv(R/'private'/('cells_'+lab+'.csv'),index=False)
 with (R/'private'/(lab+'.pickle')).open('wb')as f:pickle.dump(out,f,protocol=5)
 printlog(lab,'n,cells,split,real pure,real total variable',len(z),len(t),int((t.k>1).sum()),int(t.real_pure_n.sum()),int(t.agg_change_n.sum()),'coarse real',100*t.coarse.sum()/len(z),100*t.real.sum()/len(z))
if __name__=='__main__':
 for lab in ['main','one-one','second']:prep(lab)
