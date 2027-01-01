"""Resolve named endpoints by paper support. Illustrations rather than validated 'true' addresses.
Each distinct paper gets total weight one over the focal author's distinct named regions."""
from base25 import *
from scipy.optimize import brentq
def votes(d):
 b=d[['a','prevA','lastA','L']].copy()
 e=read('institutions',['i','rprimary'])
 support=pd.concat([d[['a',name]].explode(name).dropna().rename(columns={name:'reg'}).assign(pos=i) for i,name in enumerate(['initial','final'])],ignore_index=True)
 support['reg']=support.reg.astype(int)
 db=dbnew()
 v=db.sql(f"""
 with ap as (select distinct a,wid,y,(y=L)::int as pos from read_parquet('{PEOPLE}/paper_list.pq') join b using(a)
 where y=prevA or y=lastA or y=L),
 ma as (select distinct a,ap.wid,y,pos,rprimary as reg from read_parquet('{PEOPLE}/paper_authors/*.pq') au
 join ap on au.wid=ap.wid and au.j=ap.a join e using(i) where rprimary>0),
 tmp as (select *, 1./count(*) over(partition by a,wid,pos) as paper from ma semi join support using(a,pos,reg))
 select a,pos,reg,sum(paper) as wt from tmp group by all order by all""").df()
 db.close()
 v=support.merge(v,how='left',validate='one_to_one').fillna(0.)
 v['total']=v.groupby(['a','pos']).wt.transform('sum')
 audit=v.groupby('pos').agg(listed=('a','size'),endpoints=('a','nunique'),any_papers=('wt',lambda x:(x>0).sum()))
 audit['no_paper']=v[v.total==0].groupby('pos').a.nunique()
 csvout(audit.reset_index(),'address_vote_check')
 v['wt']=np.where(v.total==0,1.,v.wt)
 v.to_parquet(private('papersupport'),index=False)
 return v
def prep(d,v):
 h=ranked(active5());tabs=[]
 which=v.pivot(index=['a','pos'],columns='reg',values='wt').fillna(-1)
 for k,g in d.groupby(CP):
  hh=h[(h.orig==k[0])&(h.period==k[1])]
  ids=[r for r,u in rc().items() if u[:2]==k[0]]
  hub=1.*np.isin(ids,hh.r[hh.hub==1])
  def mat(j):
   zz=which.loc[pd.MultiIndex.from_arrays([g.a,[j]*len(g)])].reindex(columns=ids,fill_value=-1).to_numpy()
   assert (zz.max(1)>0).all()
   return zz
  tabs.append((k,mat(0),mat(1),hub))
 return tabs
def measure(X,rule,bias=1):
 vals=[]
 for k,W,V,h in X:
  def mass(m,power):
   if rule=='uniform':m=1.*(m>=0)
   elif rule=='plurality':m=1.*np.isclose(m,m.max(1)[:,None])
   elif rule=='smoothed':m=np.where(m>=0,m+.5,0.)
   else:m=np.maximum(m,0.)
   s=m*np.where(h,bias**power,1.)
   return s/s.sum(1)[:,None]
  a=mass(W,-1.);b=mass(V,1.)
  n=len(a)
  def conc(u):return ((u.sum(0)**2).sum()-(u**2).sum())/n/(n-1)
  ia=a@h;ib=b@h
  vals.append(dict(orig=k[0],period=k[1],n=n,C0=conc(a),C1=conc(b),H0=ia.mean(),H1=ib.mean(),UU=((1.-ia)*(1.-ib)).sum()-(a*b*(1.-h)).sum(),UH=((1.-ia)*ib).sum(),HU=(ia*(1.-ib)).sum()))
 return pd.DataFrame(vals)
def main():
 d=pd.read_parquet(private('locall'))
 have=d.initial.str.len().gt(0)&d.final.str.len().gt(0)
 v=votes(d)
 tab=[];turn=[]
 for pop,sel in [('main',(d.p0>0)&(d.p1>0)),('known_start_named_end',have&(d.p0>0)),('both_named',have),('all_names_complete',have&~(d.initial_missing|d.final_missing))]:
  X=prep(d[sel],v)
  for method in ['uniform','papers','plurality','smoothed']:
   for b in ([.5,1.,1.5,2.,3.,5.,10.,25.] if method=='papers' and pop!='main' else [1.]):
    z=measure(X,method,b)
    item=dict(population=pop,rule=method,bias=b,n=z.n.sum(),UH=z.UH.sum(),HU=z.HU.sum(),UDtoH=100*z.UH.sum()/(z.UH+z.UU).sum())
    for j in ('H','C'):
     for a in ('0','1'):item[j+a]=100*np.average(z[j+a],weights=z.n)
     value=avg(z.orig,z[j+'1']-z[j+'0'],z.n,ci=b==1)
     item.update({j+'_'+key:v for key,v in value.items()})
    if method=='uniform' or pop=='main':
     m=inputs('missing');t=m[m.scenario==pop].iloc[0]
     assert np.allclose([item['H_value'],item['C_value'],item['UDtoH']],[t.G,t.C,t.UDtoH])
    tab.append(item)
  if pop=='main':continue
  for j in ('H','C'):
   def val(x):
    z=measure(X,'papers',x)
    return np.average(z[j+'1']-z[j+'0'],weights=z.n)
   root=brentq(val,1.,1.e5) if val(1.)<0 and val(1.e5)>0 else np.nan
   turn.append(dict(population=pop,metric=j,bias_multiplier=root))
   printlog(pop,j,root)
 a=csvout(tab,'address_weights')
 csvout(turn,'address_tipping')
 print(a[a.bias.eq(1)][['population','rule','n','UDtoH','H_value','H_lo','H_hi','C_value','C_lo','C_hi']].round(3).to_string(index=False))
if __name__=='__main__':main()
