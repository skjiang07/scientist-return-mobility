from overlap20 import *
def hub(q,r):
 b=balance(q.assign(A=(q.S&~q[r])*100.))
 v=regression(b,[])
 return dict(hn=v['N'],hest=v['adjusted'],hlo=v['low'],hhi=v['high'],hc=v['systems'])
def trial(q,name,r,seed=789,nmc=4500,focus=False):
 q=q.reset_index(drop=True)
 assert np.all(~q[r]|q.S)
 if name=='base':
  C=rd('C1_'+r,R);E=rd('C2_'+r,R)
 else:
  C=cond(q,r,seed=seed,nmc=nmc);E=temporal(q,r,seed=seed+100,nmc=nmc)
 a=condstat(C);b=tstat(E)
 row=dict(sample=name,rule=r,N=len(q),O=int(q[r].sum()),A=int((q.S&~q[r]).sum()),D=int((~q.S).sum()),early=int((q.late==0).sum()),late=int((q.late==1).sum()),cn=a['n'],cest=a['est'],clo=a['lo'],chi=a['hi'],cG=a['G'],cflip=a['vary'],tn=b['n'],tnfree=b['nfree'],tG=b['G'],tOE=b['dOE'],tex=b['dex'],tgap=b['est'],tlo=b['lo'],thi=b['hi'],**hub(q,r))
 for k in ['dOE','dex','dAE','dSE','dQ','change','same_den','freerate','RO0','RO1','RG0','RG1']:
  for wt in ['w','w_all']:
   x=fit(E[k],E[wt],E.orig)
   for y in ('est','lo','hi'):
    row[k+'_'+wt+'_'+y]=x[y]
 if focus:
  C.to_csv(R/f'S_{name}_{r}_C.csv',index=False);E.to_csv(R/f'S_{name}_{r}_E.csv',index=False)
 print(name,r,len(q),a['n'],b['n'],','.join('%.2f'%row[k]for k in ['cest','tOE','tex','tgap','tlo','thi','hest']),flush=True)
 return row
def geo_input():
 d=pd.read_pickle(R/'cases.pkl');d=d[~d.secondary].copy()
 db=dbprep();db.register('ppl',d[['a','prevA','lastA','L','p0','p1','B']])
 chk=db.sql("""select a,max(r)filter(y=prevA)rA,max(r)filter(y=lastA)rB,max(r)filter(y=L-1)rC,max(r)filter(y=L)rD,
 count(*)filter(c=a0 and y between B+1 and B+2)as cf12, count(*)filter(c=a0 and y between B+1 and L-2)as cfany
 from ppl join (select a,m.a0,c,r,y from confirmed_years join movers m using(a))x using(a) group by a""").df()
 d=d.merge(chk,on='a',validate='1:1')
 e=readp('institutions');mapping=e.set_index('i').rprimary.to_dict()
 def uni(v):
  y={mapping.get(i,0)for i in v}-{0}
  return y.pop()if len(y)==1 else 0
 d['onereg']=d.f.map(uni);d['endreg']=d.t.map(uni)
 assert (d.onereg[d.p0>0]==d.p0[d.p0>0]).all()
 assert (d.endreg[d.p1>0]==d.p1[d.p1>0]).all()
 tags=np.select([(d.rA>0)&(d.rB>0)&(d.rA==d.rB),(d.rA>0)&(d.rB>0),(d.rA>0)|(d.rB>0)],['both_equal','two_conflicting','one_year_only'],default='neither')
 d['why']=tags
 summary=d.groupby(['why',d.p1.gt(0).rename('end_known')]).agg(n=('a','size'),unambiguous_prior=('onereg',lambda x:(x>0).sum()),unambiguous_end=('endreg',lambda x:(x>0).sum()),raw_O=('O','sum')).reset_index()
 table(summary,'missing_reasons')
 t=readp('active_authors',root=R/'compact')
 ranks={}
 for per,y in enumerate([1998,2005,2012]):
  a=t[t.y.between(y-5,y-1)].groupby(['cc','rid']).authors.sum().reset_index().sort_values(['authors','rid'],ascending=[False,True])
  for _,x in a.groupby('cc'):
   for j,k in enumerate(x.rid):ranks[per,int(k)]=int(j<math.ceil(.2*len(x)))
 d['hub']=np.array([ranks.get((k,r),0)for k,r in zip(d.period,d.onereg)])
 assert (d.loc[d.p0>0,'h0']==d.loc[d.p0>0,'hub']).all()
 # Profile and observed affiliation checks on the same set. Require old and new institutions to map consistently.
 d['strict_o']=d.p0.gt(0)
 d['strict_d']=d.p1.gt(0)
 d['some_o']=d.rA.gt(0)|d.rB.gt(0)
 d['some_d']=(d.rC==d.endreg)&d.rC.gt(0)
 # Exclude reassigned cases with overlapping unlocated IDs on the two sides but different observably assigned regions
 q=d[d.onereg.gt(0)&d.endreg.gt(0)].copy()
 q['S']=q.onereg==q.endreg;q['p0']=q.onereg;q['p1']=q.endreg;q['h0']=q.hub
 # For relaxed samples, define the rule only using institutions assignable to the corresponding geographic unit.
 valid=set(e.loc[e.rprimary>0,'i']);fam=e.set_index('i').family.to_dict();points=loc(e)
 for c in ['f','t']:
  q[c]=q[c].map(lambda u:frozenset(u&valid))
  q[c+'g']=q[c].map(lambda u:frozenset(fam[i]for i in u));q[c+'s']=q[c].map(lambda u:frozenset(points[i]for i in u))
 q['O']=[bool(f&t)for f,t in zip(q.f,q.t)]
 q['G']=[bool(f&t)for f,t in zip(q.fg,q.tg)]
 q['P']=q.G|np.array([bool(f&t)for f,t in zip(q.fs,q.ts)])
 print('relaxed',len(q),q.strict_o.sum(),q.strict_d.sum(),'O G P cross',q.loc[~q.S,['O','G','P']].sum().to_dict(),flush=True)
 assert d[d.known][['a','p0','p1','h0','O','G','P']].reset_index(drop=True).astype(int).equals(q[q.known][['a','p0','p1','h0','O','G','P']].reset_index(drop=True).astype(int))
 d.to_pickle(R/'geo_all.pkl');q.to_pickle(R/'geo_relaxed.pkl')
 return d[d.known].copy(),q
def loop():
 d,q=geo_input();rows=[]
 # All exploratory. The country thresholds and country codes are always those of the manuscript.
 for lab,x,rules in [('base',d,'OGP'),('one_prior_confirmed',q[q.some_o&q.strict_d],'O'),('relaxed_origin',q[q.strict_d],'O'),('relaxed_both',q,'OGP'),('two_returns_same_id',d[d.lag],'OGP'),('single_old_and_new',d[d.single],'OGP'),('clean_first_two',d[(d.k>=4)&(d.cf12==0)],'O'),('k4plus',d[d.k>=4],'OGP'),('k5plus',d[d.k>=5],'O'),('never_prior_origin_any',d[d.cfany==0],'OGP'),('no_prior_dest',d[~d.dest_early],'O'),('repeated_new_2y',d[(d.B<=2012)&d.follow],'O'),('same_two_and_no_prev',d[d.lag&~d.dest_early],'OGP'),('excluding_FR_CN',d[~d.orig.isin(['CN','FR'])],'OGP'),('cohorts_before_2005',d[d.B<=2004],'O'),('cohorts_2005_2014',d[d.B>=2005],'O')]:
  for r in rules:
   if r!='O' and ((~x.S)&x[r]).any():continue
   try:rows.append(trial(x,lab,r,focus=True))
   except AssertionError as err:
    print('ERROR',lab,r,repr(err),flush=True)
    if r=='O':raise
   table(pd.DataFrame(rows),'stress_checks')
if __name__=='__main__':loop()
