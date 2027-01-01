"""Test annotations for the figures, tables and source data.

Uses existing null-imposed tests or deletion standard errors from the original
fit. No test is inferred from rounded limits. Run from the aggregate folder
with Python 3, pandas, numpy and scipy. Source row is a one-based DATA index.
"""
from pathlib import Path
from functools import lru_cache
from dataclasses import dataclass,asdict
from math import isfinite, isclose
import pandas as pd
import numpy as np
from scipy.stats import t
ROOT=Path(__file__).resolve().parent
RESTRICTED=('C1_assignment_support','C2_relative','C3_supply_overlap','address_C3_scenarios','hub_scales_official')
ALPHA=(.05,.01,.001)
def stars(p):
    if p is None or pd.isna(p):return ''
    p=float(p)
    assert isfinite(p) and 0<=p<=1,p
    return '*'*sum(p<q for q in ALPHA)
def texmark(p):
    s=stars(p)
    return r'\sig{'+s+'}' if s else ''
@lru_cache(None)
def source(f):
    return pd.read_csv(ROOT/'data'/(f+'.csv'),keep_default_na=False,na_values=[''],float_precision='round_trip')
def which(f,**kw):
    d=source(f)
    for k,v in kw.items():d=d[d[k].eq(v)]
    assert len(d)==1,(f,kw,len(d))
    return int(d.index[0])
@dataclass(frozen=True)
class Result:
    source:str
    row:int
    spec:str
    method:str
    estimate:float
    lower:float
    upper:float
    null:object
    p:object
    stars:str
    clusters:object
    se:object
    explanation:str
    @property
    def key(self):return self.source,self.row,self.spec
    @property
    def tex(self):return r'\sig{'+self.stars+'}' if self.stars else ''
    @property
    def code(self):return f'{self.source}:{self.row}:{self.spec}'
    @property
    def flag(self):
        if self.spec=='percentile' and self.null is not None:return 'inverted'
        if self.p is None or pd.isna(self.p):return 'not tested'
        if not (isfinite(self.lower) and isfinite(self.upper)):return 'P only'
        return 'agrees' if (self.lower>self.null or self.upper<self.null)==(self.p<.05) else 'review'
def holm():
    # The unit of correction is a claim, not each separate specification.
    d=source('corrected_p_values')
    dd=source('main_comparisons')
    h=d[['identifier','group','site']].max(axis=1).values
    order=np.argsort(h)
    adj=h.copy()
    adj[order]=np.maximum.accumulate(np.minimum(1,h[order]*np.arange(len(order),0,-1)))
    assert np.allclose(h,d.largest,rtol=0,atol=1e-12)
    assert np.allclose(adj,d.holm,rtol=0,atol=1e-12)
    for _,row in d.iterrows():
        for rule in ('identifier','group','site'):
            z=dd[(dd.id==row.comparison+'.main')&(dd.rule==rule)]
            assert len(z)==1 and abs(z.p.item()-row[rule])<1e-12
    return d
def tmethod(f):
    return dict(C1_assignment_support=('vary_est','vary_lo','vary_hi','vary_G'), C2_relative=('est','jack_low','jack_high','countries'),C3_supply_overlap=('adjusted','low','high','systems'),address_C3_scenarios=('adjusted','low','high','systems'),hub_scales_official=('value','lo','hi','systems'))[f]
def codes(r,cols):
    return ' / '.join(str(r[k])for k in cols.split() if k in r and not pd.isna(r[k]))
@lru_cache(None)
def se_data():
    x=pd.read_csv(ROOT/'check'/'delete_country_se.csv',float_precision='round_trip')
    return x.set_index(['source','row']).se.to_dict()
def tnull(f,r):
    if f=='hub_scales_official':
        if r.metric in ['nonhub_observed','nonhub_expected','hub_observed','hub_expected']:return None
        if r.metric in ['ratio_oe','hub_oe','nonhub_oe','ratio_or']:return 1
    if f=='C2_relative' and r.metric in ['ratio_O','ratio_R','ratio_ratios','fold_o_early','fold_o_late','fold_r_early','fold_r_late']:return 1
    if f=='address_C3_scenarios' and 'assuming_concordance' in r.route:return None
    return 0
def point_test(f,r):
    # Descriptive levels and fractions are not compared to 0% or to 100%.
    # An excess or a within-study contrast is on the difference scale.
    if r.unit=='ratio':
        assert f=='main_comparisons' and '.ratio.' in r.id
        return 1
    if r.unit=='points':return 0
    return None
def f64(v):
    return float(v) if not pd.isna(v) else float('nan')
@lru_cache(None)
def test(f,i,how='published'):
    # i is a zero-based DataFrame index.
    r=source(f).loc[i]; where=codes(r,'rule id scenario test subsample sample cut subset groups metric pair early later controls comparison by label outcome route')
    se=None;p=None;g=r.get('systems',r.get('G',None));null=0
    if how.startswith('support:'):
        letter=how.split(':')[1]
        v,l,h,gkey={'c':('cest','clo','chi','cG'),'t':('tgap','tlo','thi','tG'),'h':('hest','hlo','hhi','hc')}[letter]
        st=pd.read_csv(ROOT/'check'/'additional_se.csv',float_precision='round_trip')
        q=st[(st.source==f)&(st.row==i+1)&(st.outcome==letter)]
        assert len(q)==1 and r[gkey]==q.clusters.item()
        g=int(r[gkey]);method='Country jackknife t'
        se=float(q.se.item())
        assert isfinite(se) and se>0 and g>1
        rad=t.ppf(.975,g-1)*se
        np.testing.assert_allclose((r[v]-rad,r[v]+rad),(r[l],r[h]),rtol=2e-8,atol=2e-7)
        p=float(2*t.sf(abs(r[v])/se,g-1))
        where+=' / '+dict(c='Regional excess',t='Timing contrast',h='Hub difference')[letter]
    elif how=='deletion':
        v,l,h,gkey=tmethod(f)
        g=int(r[gkey]);method='Country jackknife t'
        null=tnull(f,r)
        se=float(se_data()[f,i+1])
        assert isfinite(se) and se>0 and g>1,(f,i,se,g)
        rad=t.ppf(.975,g-1)*se
        np.testing.assert_allclose((r[v]-rad,r[v]+rad),(r[l],r[h]),rtol=2e-8,atol=2e-7,err_msg=f'{f} row {i+1}')
        if null is not None:p=float(2*t.sf(abs(r[v]-null)/se,g-1))
    elif how.startswith('wb'):
        px=how.split(':')[-1]+'_' if ':' in how else ''
        if px:g=r[px+'G']
        v,l,h=tuple(px+k for k in ('mid','lower','upper'))
        method='Wild bootstrap'
        p=f64(r[px+'p'])
        if pd.isna(p):null=None;p=None
    elif how=='percentile':
        v,l,h='value','lo','hi';method='Percentile interval only';null=None
        if r.unit=='points':
            b=pd.read_csv(ROOT/'check'/'percentile_checks.csv').set_index('id').loc[r.id]
            np.testing.assert_allclose([r.value,r.lo,r.hi],[b.value,b.lo,b.hi],atol=1e-8)
            limits=[(b.lo,b.hi),(b.lo99,b.hi99),(b.lo999,b.hi999)]
            rejected=[lo>0 or hi<0 for lo,hi in limits]
            assert rejected==sorted(rejected,reverse=True)
            result='*'*sum(rejected)
            return Result(f,int(i)+1,how,'Nested percentile intervals',float(r.value),float(r.lo),float(r.hi),0,None,result,int(b.clusters),None,where)
    elif how=='legacy':
        v,l,h='value','lo','hi';method='Historical results';null=None
    else:
        v='value'
        l,h,key,method={'published':('lo','hi','p','Wild bootstrap'),'webb':('webb_lo','webb_hi','p_webb','Webb bootstrap'),'jack':('jack_lo','jack_hi','jack_p','Country jackknife t')}[how]
        null=point_test(f,r)
        if null is not None:
            if how=='jack':assert null==0
            p=f64(r[key])
            assert isfinite(p),(f,i,r.id,p)
    a,b,c=map(lambda k:f64(r[k]),(v,l,h))
    ns='' if null is not None else ' | Interval only' if how=='percentile' else ' | Descriptive or no test'
    if g is not None and not pd.isna(g):g=int(g)
    if p is not None:assert b<=a<=c,(f,i,a,b,c,p)
    return Result(f,int(i)+1,how,method,a,b,c,null,p,stars(p),g,se,where+ns)
def gettest(f,how='published',**kw):return test(f,which(f,**kw),how)
def idtest(f,k,rule='identifier',how='published'):return gettest(f,how,id=k,rule=rule)
def method_for(f):
    if f in RESTRICTED:return 'deletion'
    if f in ['hub_departures','C2_common_pool','C2_time_contrasts','coauthor_paired','strict_C1_support','domain_period_country','origin_mix_standardized','additional_departures']:return 'wb'
    if f=='late_papers':return 'percentile'
    return 'published'
def match(f,i,how=None):
    return test(f,int(i),how or method_for(f))
def report(z):
    info=asdict(z)
    info.update(test_id=z.code,ci_check=z.flag)
    if z.flag=='inverted':
        info['P_range']={0:'P >= 0.05',1:'0.01 <= P < 0.05',2:'0.001 <= P < 0.01',3:'P < 0.001'}[len(z.stars)]
    return info
if __name__=='__main__':
    print(holm().to_string(index=False))
    for f,k in [('routes_and_excess','excess.A.main'),('main_comparisons','C1.ratio.main'),('number_of_institutions','supply.C3.number.main')]:
        z=idtest(f,k);print(z.code,z.estimate,z.p,z.stars,z.flag)
