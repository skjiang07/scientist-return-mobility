"""Accounting checks that separate rate contrasts, the home composition and destination concentration."""
from base25 import *
from flows25 import counts
from spread25 import changes
def composition():
 z=[];e=[];lens=[];h=ranked(active5())
 for pool in ['main','second']:
  d=load(pool)
  # Rates within the actual population of located returnees
  for tag,keys in [('pooled',[]),('country',['orig']),('country_period',CP),('country_period_domain',CEL)]:
   a=[]
   for k,t in d.groupby(keys,sort=True) if keys else [(('all',),d)]:
    r=counts(t);f=r['U_cross']/100.;g=r['H_cross']/100.
    if min(r['U'],r['H'])<=0:continue
    s=r['before']/100;u=t.stock_hub.mean()
    assert abs(100*((1-s)*f-s*g)-r['G'])<1.e-8
    a.append(dict(orig=t.orig.iloc[0],n=len(t),actual=s,threshold=f/(f+g) if f+g>0 else 0.,prior=u,net=(1-s)*f-s*g,atPrior=(1-u)*f-u*g,atHalf=.5*(f-g)))
   b=pd.DataFrame(a)
   b['composition']=b.net-b.atPrior
   for col in ['net','atPrior','composition','atHalf','actual','prior','threshold']:
    if col=='threshold' and keys:continue
    z.append(dict(pool=pool,weighting=tag,measure=col,n=b.n.sum(),ncells=len(b),**avg(b.orig,b[col],b.n)))
  # Exact cross-term decomposition with pair types set by place of origin.
  # A divided difference has a simple interpretation even if either group has fewer than two.
  for key,t in d.groupby(CP):
   n=len(t)
   parts={}
   for stage,v in enumerate(['p0','p1']):
    a=t[t.h0==0][v].value_counts().astype(float)
    b=t[t.h0==1][v].value_counts().astype(float)
    a,b=a.align(b,fill_value=0.)
    xx=1./(n*(n-1))
    parts[stage]=[float(a@(a-1))*xx,float(b@(b-1))*xx,float(2*(a@b))*xx]
   r=np.array(parts[1])-np.array(parts[0])
   assert abs(r.sum()-changes(t,h[(h.orig==key[0])&(h.period==key[1])],False)['distinct'])<1.e-12
   assert parts[0][2]==0
   e.append(dict(pool=pool,orig=key[0],period=key[1],n=n,both_other=r[0],both_hub=r[1],mixed=r[2]))
  # Compare with active profiles not in this same confirmation-year cohort, using each person's own hub map
  annual=pd.read_parquet(private('annual'))
  aa=annual.set_index(['orig','y','r']).n
  rates={k:set(t.r[t.hub==1])for k,t in h.groupby(CP)}
  for key,t in d.groupby(['orig','L']):
   obs=aa.loc[key]
   outside=obs-t.p1.value_counts().reindex(obs.index,fill_value=0.)
   assert min(outside)>=0 and outside.sum()==obs.sum()-len(t)
   for p,w in t.groupby('period'):
    ids=rates[key[0],p]
    share=outside[outside.index.isin(ids)].sum()/outside.sum()
    lens.append(dict(pool=pool,orig=key[0],n=len(w),h0=w.h0.mean(),h1=w.h1.mean(),other=share))
 csvout(z,'rate_accounting')
 a=pd.DataFrame(e);b=pd.DataFrame(lens);tab=[]
 for pool in ['main','second']:
  t=a[a.pool==pool]
  for k in ['both_other','both_hub','mixed']:
   tab.append(dict(pool=pool,metric=k,n=t.n.sum(),**avg(t.orig,t[k],t.n)))
  t=b[b.pool==pool]
  for k in ['h0','h1']:
   tab.append(dict(pool=pool,metric=k+'_vs_other',n=t.n.sum(),observed=100*np.average(t[k],weights=t.n),reference=100*np.average(t.other,weights=t.n),**avg(t.orig,t[k]-t.other,t.n)))
 r=csvout(tab,'pair_accounting')
 print(r[r.pool=='main'][['metric','observed','reference','value','lo','hi','p']].round(4).to_string(index=False))
 print(pd.DataFrame(z).query("pool=='main' and measure in ['net','atPrior','composition','threshold']")[['weighting','measure','n','value','lo','hi','p']].round(3).to_string(index=False))
def tests():
 def first(t,**keys):
  d=pd.read_csv(RES/(t+'.csv'))
  for k,v in keys.items():d=d[d[k]==v]
  assert len(d)==1,(t,keys)
  return d.iloc[0]
 s=[]
 for fam,keys in [
    ('direction_and_concentration',[
    ('D_from_U_field','benchmarks',dict(scope='UD',reference='field')),
    ('G','direction_tests',dict(metric='G')),
    ('delta_C','concentration',dict(metric='distinct',weight='n',scope='all')),
    ('D_U_vs_H_field','benchmarks',dict(scope='UD_minus_HD',reference='field'))]),
    ('domestic_six',[(a+'_'+b,'domestic_transfers',dict(exposure=a,subject=b,scope='U',minimum=5))for a in ('pre','current')for b in ('subject','all','field')]),
    ('four_flows',[('part_'+a,'concentration',dict(metric='part_'+a,weight='n',scope='all')) for a in ['UH','HU','HH','UU']]),
    ('departures',[(a,'balanced',dict(measure=a,denominator='departures',grouping='orig.period.dom'))for a in ['national','S','D','missing','D_to_H','D_to_U']]),
    ('UD_alternatives',[(a,'benchmarks',dict(scope='UD',reference=a))for a in ['period','field','external_field','external_all','topic_groups','topic_intensity','no_prior_groups']])]:
   tbl=[]
   for desc,t,fil in keys:
    x=first(t,pool='main',**fil)
    tbl.append(dict(family=fam,label=desc,tab=t,value=x.value,lo=x.lo,hi=x.hi,p=x.p,clusters=x.clusters))
   for val,q in zip(tbl,holm([f['p']for f in tbl])):
    s.append(dict(**val,holm=q,tests=len(tbl)))
 z=csvout(s,'sensitivity_holm')
 print(z.iloc[:4].to_string(index=False))
if __name__=='__main__':
 composition();tests()
