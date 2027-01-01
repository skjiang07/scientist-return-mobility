"""Opportunity comparisons over common cells. U minus H is the direction for D here."""
from base25 import *
from spread25 import cells,agg
from flows25 import balanced
def main():
 tab=[];checks=[]
 for pool in ('main','second'):
  d=pd.read_parquet(private('cap_'+pool)).query('D').copy()
  for keys in [CEL,CP+['field']]:
   for ref in ['field','period','external_field','topic_intensity','topic_groups','no_prior_groups']:
    t=d[d['D_'+ref].notna()].copy()
    t['D_to_H']=t.h1
    t['all_to_H']=t['D_'+ref]
    t['all_to_U']=t.h1-t['D_'+ref]
    t['all_access']=t['all_'+ref]
    r={a['measure']:a for a in balanced(t[CEL+['field','a','h0','D_to_H','all_to_H','all_to_U']],keys=keys)}
    raw=r['D_to_H'];null=r['all_to_H'];v=r['all_to_U']
    assert abs(v['value']-(raw['value']-null['value']))<1.e-9
    a=dict(pool=pool,by='.'.join(keys),reference=ref,n=v['units'],n_U=v['n_U'],n_H=v['n_H'],cells=v['cells'],wt=v['total_wt'],
     observed_U=raw['U'],observed_H=raw['H'],expect_U=null['U'],expect_H=null['H'],raw=-raw['value'],expected=-null['value'],value=-v['value'],lo=-v['hi'],hi=-v['lo'],p=v['p'],clusters=v['clusters'])
    small=t.groupby(keys+['h0']).size().unstack('h0').dropna().min(axis=1)
    t=t.merge(small.rename('wt').reset_index(),on=keys)
    u=t[t.h0==0]
    w=u.wt/u.groupby(keys).a.transform('size')
    a.update({'U_'+k:v for k,v in avg(u.orig,u.all_to_U,w).items()})
    wt=t.wt/t.groupby(keys+['h0']).a.transform('size')
    assert np.isclose(sum(wt*(1-t.h0)),sum(wt*t.h0))
    for lab,sco in [('all',t.all_access),('exclusion',t.all_to_H-t.all_access),('residual_exclusion',t.all_to_U),('difference_obs',t.D_to_H),('difference_ref',t.all_to_H)]:
     z=pub.Stat(t.orig,100*(1-2*t.h0)*wt*sco,wt*t.h0)
     stats=summaries(z)
     a.update({lab+'_'+k:v for k,v in stats.items()})
    assert abs(a['value']-a['residual_exclusion_value'])<1.e-9 and abs(a['all_value']+a['exclusion_value']-a['expected'])<1.e-9
    tab.append(a)
  # Diagnostic transport of the same main D weights onto each origin source
 h=ranked(active5())
 d=load()
 c=cells(d,h,False)
 by=d.groupby('orig').size()
 groups=[('size_200',list(by[by>=200].index)),('size_400',list(by[by>=400].index)),('largest_5',list(by.nlargest(5).index)),('no_small_or_top3net',list(set(by[by>=200].index)-{'IN','JP','KR'}))]
 for k,v in groups:
  dd=d[d.orig.isin(v)]
  subset=c[c.orig.isin(v)]
  x=agg(subset)
  checks.append(dict(spec=k,members=' '.join(sorted(v)),n=len(dd),**x,**{'G_'+n:f for n,f in avg(dd.orig,dd.G).items()}))
 for k in [1,2,5,10,20,30]:
  subset=c[c.n>=k]
  x=agg(subset)
  checks.append(dict(spec='cell_min_'+str(k),members='',n=subset.n.sum(),**x,**{'G_'+n:f for n,f in avg(subset.orig,subset.H_change,subset.n).items()}))
 t=csvout(tab,'standard_D')
 a=csvout(checks,'size_checks')
 print(t.query("pool=='main' and by=='orig.period.dom'")[['reference','n','observed_U','expect_U','U_value','U_lo','U_hi','raw','expected','value','lo','hi','p']].round(2).to_string(index=False))
 print(a[['spec','n','value','lo','hi','p']].round(3).to_string(index=False))
if __name__=='__main__':main()
