from timing20 import *
def eval_scale(z,lab):
 f=lambda da,wt:np.average(da,axis=0,weights=wt)
 v=z[['OE0','OE1','ex0','ex1','Ob0','Ob1','Og0','Og1','RO0','RO1','RG0','RG1']].to_numpy()
 def fun(m):
  oi,oj,ri,rj,ai,aj,bi,bj,ci,cj,di,dj=m
  return np.array([oj/oi,rj/ri,rj/ri-oj/oi,(rj*oi-oj*ri),rj-ri*oj/oi,(rj/ri)/(oj/oi),np.log((rj/ri)/(oj/oi)),ai/bi,aj/bj,ci/di,cj/dj,np.log(cj/dj)-np.log(ci/di)-np.log(aj/bj)+np.log(ai/bi)])
 mu=f(v,z.w);g=z.orig.unique();val=fun(mu)
 loo=np.stack([fun(f(v[z.orig!=h],z.loc[z.orig!=h,'w'])) for h in g])
 se=np.sqrt((len(g)-1)*loo.var(0))
 rad=stats.t.ppf(.975,len(g)-1)*se
 out=[]
 for j,y in enumerate(['ratio_O','ratio_R','rel_diff','cross_product','scaled_gap','ratio_ratios','log_ratio_ratios','fold_o_early','fold_o_late','fold_r_early','fold_r_late','logfold_gap']):
  out.append(dict(rule=lab,metric=y,countries=len(g),est=val[j],jack_low=val[j]-rad[j],jack_high=val[j]+rad[j],min1=loo[:,j].min(),max1=loo[:,j].max()))
 # resampling whole countries with all paired components jointly, exploratory percentile intervals
 ctr=np.stack([np.sum(v[z.orig==h]*z.loc[z.orig==h,'w'].to_numpy()[:,None],axis=0)for h in sorted(g)])
 wg=np.array([z.loc[z.orig==h,'w'].sum()for h in sorted(g)])
 counts=np.random.default_rng(74265).multinomial(len(g),np.full(len(g),1/len(g)),size=99999)
 b=(counts@ctr)/(counts@wg)[:,None]
 with np.errstate(invalid='ignore',divide='ignore'):u=fun(b.T).T
 for j,bins in enumerate(u.T):
  v=bins[np.isfinite(bins)]
  out[j].update(dict(n_finite=len(v),bootlo=np.quantile(v,.025),boothi=np.quantile(v,.975),fraction_nonpos_first=(b[:,2]<=0).mean()))
 return out
def pooled(q,r,seed=970):
 rows=[]
 for j,(k,x) in enumerate(q.groupby(K0)):
  z=x[~x[r]]
  if (z.late==0).sum()<2 or (z.late==1).sum()<2:continue
  o=codeset(x,x,r)
  e=x[r].values-o.mean(1)
  b=codeset(z,z,r)
  s=np.equal.outer(z.p0.values,z.p1.values)
  p,_=prob(b,seed+j,nmc=17000)
  c=z.S.values-(p*s).sum(1)
  rec=[*k,min(z.late.sum(),len(z)-z.late.sum()),len(x),len(z)]
  for arr,t in [(e,x),(c,z)]:
   rec+=[100*arr[t.late==a].mean()for a in (0,1)]
  rows.append(rec)
 y=pd.DataFrame(rows,columns=K0+['w','N','n','OE0','OE1','ex0','ex1'])
 y['dOE']=y.OE1-y.OE0;y['dex']=y.ex1-y.ex0;y['gap']=y.dex-y.dOE
 return y
if __name__=='__main__':
 rows=[];bench=[]
 for r in 'OGP':
  b=rd('C2_'+r,R)
  rows.extend(eval_scale(b,r))
  z=pooled(frame(),r)
  for k in ['OE0','OE1','ex0','ex1','dOE','dex','gap']:
   bench.append(dict(rule=r,test=k,cells=len(z),N=int(z.N.sum()),n=int(z.n.sum()),**wild(z[k],z.w,z.orig)))
 s=pd.DataFrame(rows);table(s,'C2_relative')
 print(s[s.metric.isin(['ratio_O','ratio_R','scaled_gap','rel_diff','logfold_gap'])].round(3).to_string(index=False))
 v=pd.DataFrame(bench);table(v,'C2_common_pool')
 print(v[v.test.isin(['dOE','dex','gap'])].round(3).to_string(index=False))
