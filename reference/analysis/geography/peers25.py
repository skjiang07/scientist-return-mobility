from base25 import *
def peerTests():
 cases=pd.read_parquet(private('peer_cases')).set_index('rid0',drop=False)
 cases=cases[cases.precond].copy()
 u=pd.read_parquet(private('own_activity'))
 p=u.set_index(['a','y']).r
 rr=p.reindex(pd.MultiIndex.from_arrays([cases.a,cases.L-1])).to_numpy()
 assert np.all(np.isfinite(rr))
 cases['stable']=cases.p1.eq(rr)
 pairs=dbnew().sql(f"select * from read_parquet('{WORK}/peers/*.pq')").df()
 assert not pairs.duplicated(['a','rid0']).any()
 h=ranked(active5())
 way=set(zip(h.r[h.hub==1],h.period[h.hub==1]))
 pairs['H']=pd.MultiIndex.from_arrays([pairs.r,pairs.rid0.map(cases.period)]).isin(way)
 assert (pairs.r.map(rc()).str[:2]==pairs.rid0.map(cases.orig)).all()
 assert not pairs.a.isin(read('movers',['a']).a).any()
 assert pairs.switched.eq(pairs.r.ne(pairs.rid0.map(cases.p0))).all()
 out=[]; prof=[]; coverage=[]
 for pool in [0,1]:
  archive=cases[cases.cohort==pool]
  cut=pairs[pairs.rid0.isin(archive.index)]
  denom=10595 if pool==0 else 2555
  for kind,ok in [('regular',cut.age_ok),('age_free',np.ones(len(cut),bool)),('stable',cut.age_ok&cut.stable)]:
   d=archive[archive.stable] if kind=='stable'else archive
   pre=cut[ok&cut.rid0.isin(d.index)]
   for shift in [False,True]:
    req=d[d.D] if shift else d
    pp=pre[pre.switched&pre.rid0.isin(req.index)]if shift else pre
    x=pp.assign(tohub=pp.H & pp.switched).groupby('rid0').agg(n=('a','size'),prior_H=('H','mean'),prior_D=('switched','mean'),prior_DH=('tohub','mean'))
    z=req.join(x,how='inner')
    for k in ([1,5,20]if kind=='regular'and not pool else [5]):
     r=z[z.n>=k].copy()
     m=pp[pp.rid0.isin(r.index)]
     if len(r)==0:continue
     wm=(1/m.rid0.map(r.n)).groupby(m.a).sum()
     assert abs(wm.sum()-len(r))<1.e-7
     pos=dict(pool=['main','second'][pool],restriction=kind,condition_D=shift,minimum=k)
     coverage.append(dict(**pos,people=denom,eligible=len(req),matched=len(r),countries=r.orig.nunique(),dyads=len(m),individuals=len(wm),median=r.n.median(),meff=wm.sum()**2/(wm@wm),heaviest=wm.max()/wm.sum(),H=r.h0.sum(),U=(1-r.h0).sum()))
     if pool==0 and k==5 and kind=='regular':
      for origin,g in req.groupby('orig'):
       one=r[r.orig==origin]
       prof.append(dict(condition_D=shift,orig=origin,eligible=len(g),retained=len(one),U=(1-one.h0).sum(),actual=one.h1.mean()*100,peer=one.prior_H.mean()*100,gap=100*(one.h1-one.prior_H).mean()))
     for scope,b in [('both',r),('U',r[r.h0==0]),('H',r[r.h0==1])]:
      if not shift and b.D.sum()>0 and b.prior_D.sum()>0:
       uh=b.D*b.h1
       out.append(dict(**pos,scope=scope,metric='conditional_share_in_D',n=len(b),actual=100*uh.sum()/b.D.sum(),peer=100*b.prior_DH.sum()/b.prior_D.sum(),n_actual_D=b.D.sum(),n_weighted_D=b.prior_D.sum(),**sdif(b.orig,uh,b.D,b.prior_DH,b.prior_D)))
      for col,truth,expected in [('hub',b.h1,b.prior_H),('net',b.G,b.prior_H-b.h0),('D',b.D.astype(float),b.prior_D)]:
       if shift and col=='D' or len(b)==0:continue
       if col=='net' and scope!='both':continue
       out.append(dict(**pos,scope=scope,metric=col,n=len(b),actual=100*truth.mean(),peer=100*expected.mean(),**avg(b.orig,truth-expected)))
     # Expected pair concentration for independent draws from the matched comparison
     # records. One peer can be reused. Same origin and calendar, field and age restrictions.
     cells=[]
     for (country,period),v in r.groupby(CP):
      if len(v)<2:continue
      # same number of cases in real and comparator arrays
      z0=ppsub(m,v)
      ypref=(z0.sum(axis=0)@z0.sum(axis=0)-(z0*z0).sum())/len(v)/(len(v)-1)
      yg=v.p1.value_counts().to_numpy(dtype=float)
      yobs=(yg@(yg-1))/len(v)/(len(v)-1)
      pre0=v.p0.value_counts().to_numpy(dtype=float)
      yold=(pre0@(pre0-1))/len(v)/(len(v)-1)
      cells.append(dict(orig=country,n=len(v),obs=yobs,peer=ypref,before=yold))
     if cells:
      q=pd.DataFrame(cells)
      out.append(dict(**pos,scope='both',metric='concentration',n=q.n.sum(),actual=100*np.average(q.obs,weights=q.n),peer=100*np.average(q.peer,weights=q.n),before=100*np.average(q.before,weights=q.n),**avg(q.orig,q.obs-q.peer,q.n)))
  printlog('comparators',pool)
 csvout(coverage,'comparison_coverage');csvout(prof,'comparison_country');a=csvout(out,'comparison_tests')
 print(a[(a.pool=='main')&(a.minimum==5)&(a.restriction=='regular')][['scope','condition_D','metric','n','actual','peer','value','lo','hi','p']].round(4).to_string(index=False))
def ppsub(m,v):
 t=m[m.rid0.isin(v.index)].groupby(['rid0','r']).size().unstack(fill_value=0)
 assert len(t)==len(v)
 x=t.to_numpy(float)
 return x/x.sum(axis=1)[:,None]
if __name__=='__main__':peerTests()
