"""Sensitivity of the natural references to integration seed and accuracy, and matrix invariants."""
from prep30 import *
import scipy.stats as sc
from stats30 import inference
def main():
 rows=[];allcheck=[]
 assert pub.DRAWS==99999
 for lab in ['main','one-one','second']:
  data=pickle.loads((R/'private'/(lab+'.pickle')).read_bytes())
  LHS=sum(g[4]['n']for g in data)
  for cond in ['coarse','real']:
   v=[];mc=0;den=0;old=0.;lo=hi=0;eta=0;npure=0;active_count=0;n0orig=0
   for j,(A,L,src,sets,group,baseline,fl) in enumerate(data):
    kk=[np.arange(len(A))]if cond=='coarse'else sets
    # Every candidate record must be used once. Source and destination regions alone determine L.
    for s,ix in enumerate(kk):
     m=np.ix_(ix,ix);obs=int(np.trace(L[m]));a=solve(A[m],L[m],fingerprint(lab,j,s,cond,785533),180000)
     expect=(a['p']*L[m]).sum();ch=(a['chain']*L[m]).sum()
     if np.all(src[ix]==src[ix[0]]):
      assert np.isclose(obs,expect)and a['lo']==a['hi'];npure+=len(ix)
     if a['hi']>a['lo']:active_count+=len(ix)
     n0orig+=obs
     lo+=a['lo'];hi+=a['hi']
     mc+=a['mcnum'];eta+=a['mcsize'];den+=len(ix)
     v.append(dict(country=group['country'],n=len(ix),e=obs-expect,chain_gap=ch,obs=obs))
    old+=group[cond]
   assert den==LHS
   t=pd.DataFrame(v).groupby('country').sum()
   stat=pub.Stat(t.index,t.e*100,t.n)
   v=100*t.e.sum()/den
   assert np.isclose(v,stat.theta)
   old=100*old/den
   ci=stat.ci()
   rows.append(dict(pool=lab,scheme=cond,N=den,cells=sum(len(d[3])if cond=='real'else 1 for d in data),obs=n0orig,pure_source_persons=npure,persons_in_variable_cells=active_count,mc_blocks=mc,persons_in_mc=eta,mean_prev=old,new=v,shift=v-old,chain_1_minus_chain_2_pp=-100*t.chain_gap.sum()/den,min_possible=lo,max_possible=hi,lo=ci[0],hi=ci[1],p=stat.p()))
   printlog(lab,cond,n0orig,'old vs current',old,v,'approx blocks',mc)
   if cond=='real':
    for mo in ['original','geometry','within']:
     a=pd.read_csv(R/'table'/f'countries_{lab}_{mo}_1000.csv',keep_default_na=False).query("sample=='all'").set_index('country').reindex(t.index)
     assert (a.n==t.n).all()
     q=inference(t.index,t.e*100-t.n*a.artificial,t.n)
     allcheck.append(dict(pool=lab,shuffle=mo,**q))
 pd.DataFrame(rows).to_csv(R/'table/reintegration.csv',index=False,float_format='%.12g')
 pd.DataFrame(allcheck).to_csv(R/'table/contrast_reintegration.csv',index=False,float_format='%.12g')
if __name__=='__main__':main()
