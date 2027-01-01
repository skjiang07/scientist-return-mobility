"""Population denominators and post-stratification of fixed conditional-exchange
residuals. A sensitivity analysis of composition only. Does not identify
the geographic response for people whose origin is missing.
"""
from stats24 import *
def original():
 d=read('movers').query('B<=2014').copy()
 r=pub.returns(d);g=r[r.p0>0].copy()
 assert len(r)==18666 and len(g)==13035
 x=pub.institutions(g)
 for rule in rules:g[rule]=pub.Links(g,x,rule).O
 e=read('institutions')
 a=x[x.new].merge(e[['i','rprimary']],on='i',how='left').merge(g[['a','p0']],on='a')
 g['ok']=g.a.isin(a.loc[(a.rprimary==a.p0)|a.rprimary.fillna(0).eq(0),'a'])
 g['local']=g.p0==g.p1
 res=[]
 for name,m in [('departures',d[d.p0>0].merge(g[['a','p1','local','ok']+rules],on='a',how='left')),('returns',g),('placed',g[g.p1>0])]:
  b=balance(m)
  h=b.h0.to_numpy('float64');w=b.weight.values
  obs=b.local.eq(True)
  unknown=b.p1.eq(0)
  num=w*(h*2-1)
  for rule in rules:
   hit=b[rule].eq(True)
   A=obs&~hit;O=obs&hit
   masked=unknown&~hit;ok=masked&b.ok.eq(True)
   def gap(y):
    return stat(b.orig,y.astype(float).values*num,w*h,100)
   for k,y in [('national',b.p1.notna()),('placed',b.p1.gt(0)),('missing_end',unknown),('S',obs),('O',O),('A',A),('D',b.p1.gt(0)&~obs),('A_minus_O',A.astype(float)-O.astype(float))]:
    t=gap(y);f=y.to_numpy(float)
    avgH=100*w@(f*h)/(w@h);avgN=100*w@(f*(1-h))/(w@h)
    assert abs(avgH-avgN-t['value'])<1e-7
    l=dict(pool=name,rule=rule,target=k,n=len(b),nh=int(h.sum()),cells=b.stratum.nunique(),weighted_total=w@h,hub=avgH,other=avgN,**t)
    if k=='A':
     for rule2,elig in [('unrestricted',masked),('compatible',ok)]:
      lo=t['value']-100*((1-h)*w@elig.to_numpy(float))/(w@h)
      hi=t['value']+100*(h*w@elig.to_numpy(float))/(w@h)
      l.update({rule2+'_n':int(sum(elig)),rule2+'_low':lo,rule2+'_high':hi})
    res.append(l)
 z=csvout(res,'denominators')
 q=z[(z['rule']=='identifier')&(z.target=='A')].set_index('pool')
 assert np.allclose(q.value,[2.039976785,10.0256200,12.223054395])
 assert np.allclose(q.loc['departures',['compatible_low','compatible_high']].values.astype(float),[1.18083009,3.4335688])
 assert np.allclose(q.loc['departures',['unrestricted_low','unrestricted_high']].values.astype(float),[-.22761823,4.4006975])
 return r
def adjust(r):
 d=load();x=optget('joint');z=optget('hub_joint');b=balance(d)
 res=[]
 r['late']=(r.k>=6).astype(int)
 r['usa']=r.host.eq('US').astype(int)
 d['usa']=d.host.eq('US').astype(int)
 for scope,t in [('full',r),('origin_known',r[r.p0>0])]:
  for mod,fields in [('origin_period',T0),('domain',KD),('domain_late',KD+['late']),('domain_late_host',KD+['late','usa']),('field',K)]:
   f=fields+(['h0'] if scope=='origin_known'else[])
   g=t.groupby(f).size().to_frame('pop')
   g['placed']=d.groupby(f).size().reindex(g.index,fill_value=0)
   supported=int(g.loc[g.placed>0,'pop'].sum())
   ip=(g['pop']/g.placed.replace(0,np.nan)).reindex(pd.MultiIndex.from_frame(d[f])).to_numpy()
   assert np.isfinite(ip).all()and(ip>=1).all()
   for method in ['raw','cap5']:
    w=ip if method=='raw'else np.minimum(ip,5.)
    flag=dict(population=scope,controls=mod,weight=method,n_pop=len(t),supported=supported,support_pct=100*supported/len(t),max_weight=w.max())
    use=x.keep
    den=w[use];num=100*den*x.loc[use,'diff'].values
    res.append(dict(**flag,target='unlinked_X',n=len(den),effective=(den.sum()**2)/(den@den),**stat(d.orig[use],num,den)))
    m=b.copy()
    m['w']=w[m.index];N=m.groupby(['stratum','h0']).w.transform('sum')
    wt=m.w*N.groupby(m.stratum).transform('min')/N
    den=wt*m.h0;num=wt*(2*m.h0.astype(float)-1)*100
    for label,y in [('A_gap',z.obs),('DELTA',z['diff'])]:
     res.append(dict(**flag,target=label,n=len(b),effective=(wt.sum()**2)/(wt@wt),**stat(b.orig,num*y.loc[b.index],den)))
 csvout(res,'poststratification')
def influence():
 d=load();q=optget('joint');z=optget('hub_joint')
 c,b=aggregates(d,z)
 people=d.loc[q.keep,'orig'].value_counts()
 mass=c.mass.sort_values(ascending=False)
 gap=q[q.keep].groupby(d.orig)['diff'].sum().sort_values(ascending=False)
 sub=[];res=[]
 for k,g in [('most_people',people),('largest_mass',mass),('largest_X_contribution',gap)]:
  for n in [1,3,5]:
   skip=g.head(n).index.to_list()
   label=' '.join(skip)
   use=~d.orig.isin(skip)
   y=c1stat(d,q,use)
   v,_,_=hubstat(d,z,inside=use,plus=True)
   sub.append(dict(by=k,count=n,skip=label,**y))
   res.append(dict(by=k,count=n,skip=label,**v))
 csvout(sub,'influence_local');csvout(res,'influence_hub')
if __name__=='__main__':
 r=original();adjust(r);influence()
