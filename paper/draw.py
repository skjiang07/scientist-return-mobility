"""Create article figures and source rows for the final main and supplementary displays.
Uses fixed aggregate tables only. With the graphics requirements and Arial installed,
run python paper/draw.py.  The defaults read paper/tables and write paper/rendered.
"""
from pathlib import Path
from functools import lru_cache
import csv,sys,os,argparse
import pandas as pd
import numpy as np
HERE=Path(__file__).resolve().parent
REF=HERE.parent/'reference'/'current'
sys.path.insert(0,str(REF/'scripts'))
import draw31 as g
from draw31 import l, title, axis, cig, dot, ln, area, txt, orange, green, blue, grey, navy, K, pale, fmt, star
parser=argparse.ArgumentParser()
parser.add_argument('--tables',type=Path,default=HERE/'tables')
parser.add_argument('--out',type=Path,default=HERE/'rendered')
args=parser.parse_args()
out=args.out
out.mkdir(exist_ok=True,parents=True)
@lru_cache(None)
def table(src):
    return pd.read_csv(args.tables/(src+'.csv'),float_precision='round_trip',keep_default_na=False)
def select(src,**filters):
    z=table(src)
    for col,v in filters.items():z=z[z[col]==v]
    assert len(z)==1,(src,filters,z.shape)
    return z.iloc[0],src+'.csv',', '.join(str(k)+'='+str(v) for k,v in filters.items())
def stage(key):
    return select('nested_stage',mode='pre',spec='main',group='all',stage=key)
def diff(mode='pre',spec='main',group='all',scale='per1000'):
    return select('nested_contrast',mode=mode,spec=spec,group=group,left='organization',right='region',scale=scale)
def rec(panel,measure,label,rule,t,unit='1,000 × loss reduction',rel=False):
    r,name,key=t
    v,lo,hi,p=(r.relative_pct,r.rel_lo,r.rel_hi,None) if rel else (r.value,r.lo,r.hi,r.p)
    g.rec(panel,measure,label,rule,r.n,v,name,key,unit,lo,hi,p,'Pointwise 95% country jackknife CI',
          'Descriptive scale' if p is None else 'Paired country jackknife t')
    return float(v),float(lo),float(hi),p
import multiplicity as correction
# Each label retains its unadjusted probability until all rows are known.
markers=[]
def marked(value,p,decimals=2,signed=True):
    base=(g.fmt if signed else g.num)(value,None,decimals)
    if p is None:return base
    markers.append(float(p))
    return base+f'@P{len(markers)-1}@'
def annotate():
    import re
    ps=correction.raw(g.u)
    assert sorted(ps)==sorted(markers)
    ph=dict(zip(ps,correction.holm(ps)))
    done=[]
    def expand(m):
        j=int(m.group(1));done.append(j)
        return correction.stars(ph[markers[j]])
    for t in g.F.texts:
        if '@P' in t.get_text():
            t.set_text(re.sub(r'@P([0-9]+)@',expand,t.get_text()))
    assert sorted(done)==list(range(len(markers)))
    markers.clear()

def row(a,x,y,h,right,label,q,c,m,fill=None,labsize=7.7):
    v,lo,hi,p=q
    l(x-6,y+h,label,labsize,K,False,'right')
    cig(a,v,h,lo,hi,c,m,fill)
    l(right,y+h,marked(v,p,2),7.8,c,True,'right')
def write(fname,rows):
    with open(out/fname,'w',newline='',encoding='utf8') as f:csv.writer(f).writerows(rows)
def finish(stem,short,caption):
    if short in ("3","4"): annotate()
    g.F.savefig(out/(stem+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Aggregate figure script','Title':caption})
    g.F.savefig(out/(stem+'.png'),dpi=300,metadata={'Software':'Matplotlib'})
    g.plt.close(g.F)
    g.u[0]=g.u[0][:16]
    assert all(len(q)==16 for q in g.u)
    if short=='3':
        for i,r in enumerate(g.u):
            r.append('Can vary' if not i else int(g.sel('specialty',subset=r[11]).flips) if r[0]=='3c' else '')
    write('Fig_'+short+'.csv',g.u)
    print(stem,len(g.u)-1,'source rows')
def oldcsv(name):
    base = HERE/'figure_data' if name.startswith('S') else REF/'legacy_panels'
    with open(base/('Fig_'+name+'.csv'),encoding='utf-8-sig') as f:return list(csv.reader(f))
# The timing display is unchanged. Update the panel references in its source data.
timing=oldcsv('3')
for r in timing[1:]:
    assert r[0].startswith('3')
    r[0]='2'+r[0][1:]
write('Fig_2.csv',timing)
former=oldcsv('2')
write('T1_Exchange.csv',[['Table']+former[0][1:16]]+[['T1']+r[1:16] for r in former[1:] if r[0]=='2a'])

# Fig. 3a,b. The group estimates and their tests also underlie Supplementary Fig. 5.
from scipy.stats import t as student
def take(name,**filters):
    df=pd.read_csv(REF/'charts/data'/(name+'.csv'),float_precision='round_trip')
    for k,v in filters.items():df=df[df[k]==v]
    assert len(df)==1
    return df.iloc[0]
def append_num(r,panel):
    r=r.copy()
    r[0]=panel
    for j in (4,5,6,7,12,13):r[j]=float(r[j]) if r[j] else None
    r[4]=int(r[4])
    assert star(r[13])==r[14]
    g.u.append(r)
    return r
def ratio_p(v,null):
    assert abs((v.hi+v.lo)/2-v.value)<1e-12 and v.systems==24
    se=(v.hi-v.lo)/(2*student.ppf(.975,v.systems-1))
    return 2*student.sf(abs(v.value-null)/se,v.systems-1)
# Table 25, all three definitions. Identical published estimates; t tests use
# unrounded symmetric country jackknife intervals, with the null given in each row.
s25=[['Table']+former[0][1:16]]
for code,label in [('O','Identifier'),('G','Group'),('P','Site')]:
    m={}
    for side,origin,count in [('hub','Hub',7454),('nonhub','Other',2804),('ratio','Hub / other',10258)]:
        keys=['oe'] if side=='ratio' else ['observed','expected','excess','oe']
        for tag in keys:
            key=side+'_'+tag
            v=take('hub_scales_official',rule=code,keys='dom',scenario='official',metric=key)
            m[key]=v.value
            test=tag in ['excess','oe']
            null=1 if tag=='oe' else 0 if test else None
            p=ratio_p(v,null) if test else None
            item={'observed':'Observed A','expected':'Expected A','excess':'Absolute excess','oe':'Multiple'}[tag]
            if side=='ratio':item='Ratio of multiples'
            unit='pp' if tag=='excess' else 'multiple' if tag=='oe' else '%'
            s25.append(['T25',item,origin,label,count,v.value,v.lo if test else None,v.hi if test else None,unit,'95% jackknife t CI' if test else 'Descriptive','hub_scales_official.csv',code+' / dom / official / '+key,null,p,star(p),'t(23)' if test else ''])
    v=take('number_of_institutions',id='supply.C3.beyond.main',rule=label.lower())
    assert abs(m['hub_excess']-m['nonhub_excess']-v.value)<1.e-9 and abs(m['hub_oe']/m['nonhub_oe']-m['ratio_oe'])<1.e-9
    s25.append(['T25','Difference in excesses','Hub minus other',label,int(v.n),v.value,v.lo,v.hi,'pp','95% country wild bootstrap CI','number_of_institutions.csv',v.id,0,v.p,star(v.p),'Bootstrap'])
write('N17_Scales.csv',s25)
g.begin(452,'Fig 3')
scales=oldcsv('S5')
title(2,8,'a','Returns to another local institution')
g.leg(53,27,'Observed',navy)
g.leg(121,27,'Expected',navy,'o','white')
l(245,27,'Excess (pp)',7.45,txt,True,'right')
a=axis(52,38,141,50,(-.5,21),[0,5,10,15,20],'Share of returnees (%)')
title(259,8,'b','The same returns relative to expectation')
l(273,27,'Same 10,258 returnees',7.65,txt)
l(501,27,'Multiple',7.45,txt,True,'right')
b=axis(311,38,144,50,(-.1,6.1),[0,1,2,3,4,5,6],'Observed / expected')
b.axvline(1,color=txt,lw=.7,dashes=[2.1,2.1],zorder=1.1)
for j,(lab,co) in enumerate([('Hub',orange),('Other',blue)]):
    obs,exp,exc=[append_num(scales[q+j],'3a') for q in (1,3,5)]
    multi=append_num(scales[7+j],'3b')
    assert all(z[2]==lab for z in [obs,exp,exc,multi])
    assert abs(obs[5]-exp[5]-exc[5])<1e-9 and abs(obs[5]/exp[5]-multi[5])<1e-9
    y=12.5+25*j
    for x in (46,305):l(x,38+y,lab,8.0,K,False,'right')
    a.plot([exp[5],obs[5]],[y,y],c=co,lw=1.12,zorder=2)
    dot(a,exp[5],y,co,'o','white',4.8)
    dot(a,obs[5],y,co,'o',None,5)
    l(244,38+y,marked(exc[5],exc[13]),8.2,co,True,'right')
    cig(b,multi[5],y,multi[6],multi[7],co)
    l(501,38+y,marked(multi[5],multi[13],signed=False),8.2,co,True,'right')
w=take('number_of_institutions',id='supply.C3.beyond.main',rule='identifier')
r=take('hub_scales_official',rule='O',keys='dom',scenario='official',metric='ratio_oe')
# The published country jackknife t interval is symmetric on the ratio scale.
# Recover its original t standard error from the unrounded endpoints; null ratio = 1.
assert abs((r.hi+r.lo)/2-r.value)<1e-12 and r.systems==24
se=(r.hi-r.lo)/(2*student.ppf(.975,r.systems-1))
prob=2*student.sf(abs(r.value-1)/se,r.systems-1)
g.rec('3a','Difference in excesses','Hub minus other','Identifier',w.n,w.value,'number_of_institutions.csv',w.id,'pp',w.lo,w.hi,w.p,ident='3a.difference')
g.rec('3b','Ratio of multiples','Hub / other','Identifier',r.n,r.value,'hub_scales_official.csv','O / dom / official / ratio_oe','ratio',r.lo,r.hi,prob,'95% country jackknife t CI','3b.ratio, t(23)')
g.u[-1][12]=1
l(16,126,'Hub minus other',7.85,K,True)
l(244,126,f'{marked(w.value,w.p)} pp  [{w.lo:.2f}, {w.hi:.2f}]',8.2,green,True,'right')
l(273,126,'Hub / other',7.85,K,True)
l(501,126,f'{marked(r.value,prob,signed=False)}  [{r.lo:.2f}, {r.hi:.2f}]',8.2,green,True,'right')
# Keep a stable panel order in the workbook.
g.u[1:]=sorted(g.u[1:],key=lambda r:r[0])

title(2,151,'c','Regional excess without recorded links')
l(16,170,'Exclude links in all pairings',7.65,txt)
l(244,170,'Excess (pp)',7.45,txt,True,'right')
a=axis(83,181,114,74,(-.5,13.2),[0,3,6,9,12],'Regional excess (pp)',True)
for j,(name,lab) in enumerate(zip(['full_nofit','full','one-one','full_50'],['Any topic fit','Similar fit','One ID each','Beyond 50 km'])):
    z=g.sel('specialty',subset=name)
    co=navy if j==0 else orange
    row(a,83,181,[9,27,47,65][j],244,lab,(z.value,z.lo,z.hi,z.p),co,'s' if not j else 'o','white' if not j else None)
    g.rec('3c','Regional excess without recorded links',lab,'Identifier',z.n,z.value,'specialty.csv',name,'pp',z.lo,z.hi,z.p,ident='3c.'+name)
ln(16,218,77,218,g.linec,.5)
title(259,151,'d','Hub gap under restricted exchange')
l(273,170,'360 of 2,227 can switch local status',7.65,txt)
l(501,170,'Gap (pp)',7.45,txt,True,'right')
a=axis(355,181,100,74,(-2,23),[0,5,10,15,20],'Hub minus other origins (pp)',True)
for j,(name,lab) in enumerate(zip(['obs','expected_supply','coarse','real'],['Observed','Expected, full','Excess, initial','Excess, full'])):
    z=g.sel('direct_gap',pool='main',groups='field',stat=name)
    co=[green,grey,navy,navy][j]
    row(a,355,181,[9,27,47,65][j],501,lab,(z.delta,z.wild_lo,z.wild_hi,z.wild_p),co,['o','s','D','D'][j],'white' if j in [1,2] else None)
    for k,t in [('H','Hub origin'),('U','Other origin')]:g.rec('3d',lab,t,'Identifier',z.N,z[k],'direct_gap.csv','field / '+name+' / '+k,'%' if j<2 else 'pp')
    g.rec('3d',lab,'Hub minus other origin','Identifier',z.N,z.delta,'direct_gap.csv','field / '+name,'pp',z.wild_lo,z.wild_hi,z.wild_p,ident='3d.'+name)
ln(273,218,349,218,g.linec,.5)
z=g.sel('direct_gap',pool='main',groups='field',stat='change')
g.rec('3d','Change in excess gap','Full minus initial','Identifier',z.N,z.delta,'direct_gap.csv','field / change','pp',z.wild_lo,z.wild_hi,z.wild_p,ident='3d.change')
l(273,292,'Full minus initial',7.8,K,True)
l(501,292,f'{marked(z.delta,z.wild_p)} pp  [{g.num(z.wild_lo)}, {g.num(z.wild_hi)}]',8.1,green,True,'right')
z=g.sel('specialty',subset='full')
l(16,292,'Any fit and similar fit',7.8,K,True)
l(244,292,f'Same {int(z.n):,} returnees',7.9,txt,False,'right')
title(2,315,'e','Multiple organizations covering a topic')
l(16,334,'10,595 returnees',7.65,txt)
l(213,334,'Gap (pp)',7.45,txt,True,'right')
a=axis(63,349,102,50,(-7,43),[0,10,20,30,40],'Hub minus other regions (pp)',True)
for j,(name,lab) in enumerate(zip(['two_original','two_equalised'],['All','Equal'])):
    z=g.sel('paired_regions',pool='main',criterion=3,dimension='all',measure=name)
    co=[blue,navy][j]
    row(a,63,349,[12.5,37.5][j],213,lab,(z.value,z.lo,z.hi,z.p),co,['o','s'][j],'white' if j else None)
    for k,t in [('H','Hub'),('U','Other region')]:g.rec('3e',lab,t,'Organization',z.N,z[k],'paired_regions.csv',name+' / '+k,'%')
    g.rec('3e',lab,'Hub minus other region','Organization',z.N,z.value,'paired_regions.csv',name,'pp',z.lo,z.hi,z.p,ident='3e.'+name)
# Use the saved paired contributions for the interval and test. A difference
# of two marginal intervals would not retain the dependence within a pair.
z=g.sel('coverage_changes',pool='main',criterion=3)
assert z.n==10595 and abs(z.value-(g.u[-1][5]-g.u[-4][5]))<1e-9
g.rec('3e','Change in coverage gap','Equal minus all','Organization',z.n,z.value,'coverage_changes.csv','pool=main, criterion=3','pp',z.lo,z.hi,z.p,ident='3e.change')
l(16,440,'Equal minus all',7.8,K,True)
l(213,440,f'{marked(z.value,z.p)} pp  [{g.num(z.lo)}, {g.num(z.hi)}]',8.0,green,True,'right')
title(226,315,'f','Topic coverage gap across 25 countries')
g.leg(270,334,'All organizations',blue,'o')
g.leg(369,334,'Equal numbers',navy,'s','white')
t=g.get('coverage_countries')
t=t[(t.pool=='main')&(t.criterion==3)].sort_values('delta_full',ascending=False)
assert t.n.sum()==10595 and t.pairs.sum()==1512083 and (t.delta_full>0).sum()==25 and (t.delta_equal>0).sum()==13
lo=np.floor(min(-1,t.delta_equal.min())/10)*10
hi=np.ceil(max(t.delta_full.max(),t.delta_equal.max())/10)*10
a=area(264,349,237,72)
a.set(xticks=np.arange(25),xticklabels=t.country,xlim=(-.55,24.55),ylim=(lo-2,hi+1),yticks=np.arange(lo,hi+1,10 if hi-lo<=85 else 20))
a.tick_params(axis='x',labelrotation=90,labelsize=7.35)
a.spines[['top','right']].set_visible(False)
a.grid(axis='y',color=pale,lw=.5)
a.axhline(0,c=txt,lw=.7,dashes=[2,2])
a.set_ylabel('Hub minus other (pp)',labelpad=2)
for i,z in enumerate(t.itertuples()):
    a.plot([i,i],[z.delta_full,z.delta_equal],color=g.linec,lw=1.1,zorder=2)
    dot(a,i,z.delta_full,blue,'o',None,4.0)
    dot(a,i,z.delta_equal,navy,'s','white',3.8)
    for k,v in [('All organizations',z.delta_full),('Equal numbers',z.delta_equal)]:
        g.rec('3f',k,z.country,'Organization',z.n,v,'coverage_countries.csv',z.country,'pp')
finish('Fig3','3','Local return by origin and coverage of research topics')


g.begin(468,'Fig 4')
title(2,8,'a','Local return without a recorded link')
l(16,27,'3,384 returnees with comparable peers',7.65,txt)
l(244,27,'Gain',7.35,txt,True,'right')
a=axis(91,39,107,75,(-4,4),[-4,-2,0,2,4],'Gain in prediction score',True)
aa=[
 ('Add own profile','Personal coverage minus baseline',select('primary_contrasts',spec='t57_peer',target='Au',comparison='true_vs_base',metric='log',weighting='people')),
 ('Replace one peer','Personal coverage minus a random peer, average of 399 refits',select('random_profile',comparison='true_vs_random',metric='log',weighting='people')),
 ('Add to peer mean','Personal and mean peer coverage minus mean peer coverage',select('primary_contrasts',spec='t57_peer',target='Au',comparison='true_over_expected',metric='log',weighting='people'))]
for i,(lab,rule,t) in enumerate(aa):
    row(a,91,39,12.5+i*25,244,lab,rec('4a','Local return without a prior link',lab,rule,t),navy,'s','white')
title(259,8,'b','What personal topics help predict')
l(273,27,'Same 3,041 people, two levels',7.65,txt)
l(501,27,'Gain',7.35,txt,True,'right')
a=axis(346,39,109,75,(-8,48),[0,10,20,30,40],'Gain in prediction score',True)
for i,(lab,s,c,m,fl) in enumerate([('Former or other','home',orange,'o','white'),('Which other','other_region_weighted',orange,'o','white'),('Region, total','region',orange,'o',None),('Organization','organization',blue,'s',None)]):
    row(a,346,39,9.375+i*18.75,501,lab,rec('4b','Same returnees',lab,'Add own profile to peer and activity benchmark',stage(s)),c,m,fl)
ln(273,76.5,338,76.5,g.linec,.5)
title(2,156,'c','Paired gains relative to initial loss')
l(16,175,'Same 3,041 returnees',7.65,txt)
l(244,175,'Gain (%)',7.35,txt,True,'right')
a=axis(76,187,132,51,(-.25,2.5),[0,.5,1,1.5,2,2.5],'Reduction in mean log loss (%)',True)
a.set_xticklabels(['0','0.5','1','1.5','2','2.5'])
for i,(lab,s,c,m) in enumerate([('Region','region',orange,'o'),('Organization','organization',blue,'s')]):
    v,lo,hi,_=rec('4c','Relative gain',lab,'Reduction divided by the starting loss at that level',stage(s),'%',True)
    h=12.75+i*25.5
    l(70,187+h,lab,7.7,K,False,'right')
    cig(a,v,h,lo,hi,c,m)
    l(244,187+h,f'{v:.2f}',7.8,c,True,'right')
v,lo,hi,p=rec('4c','Paired difference','Organization minus region','Difference in relative gains',diff(scale='relative_pct'),'pp')
l(16,281,'Paired difference',7.9,K,True)
l(244,281,f'{marked(v,p)} pp  [{lo:.2f}, {hi:.2f}]',8.35,green,True,'right')
title(259,156,'d','Organization minus region')
l(273,175,'Specification',7.65,txt)
l(501,175,'Difference',7.35,txt,True,'right')
a=axis(350,186,103,89,(-20,60),[-20,0,20,40,60],'Difference in prediction gains',True)
for i,(lab,t) in enumerate([('Main comparison',diff()),('Wider sets',diff('wide')),('Add subfield',diff(spec='subfield')),('Exclude later links',diff('extended')),('Equal weights',diff(group='equal_country')),('Later cohort',diff(spec='time'))]):
    row(a,350,186,89*(i+.5)/6,501,lab,rec('4d','Organization minus region',lab,'Difference in absolute gains',t),green,'D',None if not i else 'white',7.55)
title(2,321,'e','Organization given the region of return')
l(501,321,'Separate models by route',7.65,txt,False,'right')
for j,(route,heading,co,sym) in enumerate([('Au','Former region',blue,'s'),('Du','Another region',navy,'D')]):
    x=16+257*j
    l(x,341,heading,8.1,co,True)
    l(x+86,341,'n',7.45,txt,True,'right')
    l(x+228,341,'Gain',7.45,txt,True,'right')
    a=axis(x+94,353,92,65,(-93,103),[-80,-40,0,40,80],'Gain in prediction score',True)
    for i,(k,lab) in enumerate([('standard','Main'),('no_contact','No later links'),('time','Later cohort')]):
        z=select('conditional_effects',route=route,rule=k,comparison='true_over_peer',metric='log',weighting='people')
        v,lo,hi,p=rec('4e','Organization, given region',heading+' / '+lab,'Separate fit by route. Add own topics to peer and activity benchmark',z)
        h=65*(i+.5)/3
        cig(a,v,h,lo,hi,co,sym,None if not i else 'white')
        l(x,353+h,lab,7.7)
        l(x+86,353+h,f'{z[0].n:,}',7.65,txt,False,'right')
        l(x+228,353+h,marked(v,p,2),7.8,co,True,'right')
z,src,sel=select('conditional_route_contrast',rule='standard',comparison='true_over_peer',metric='log')
g.rec('4e','Difference between routes','Former minus another region','Compare separate fits, main samples',670+2373,z.value,src,sel,'1,000 × loss reduction',z.lo,z.hi,z.p,'Pointwise 95% country jackknife CI','Contrast across routes')
l(16,460,'Former minus another region, main samples',7.8,K,True)
l(501,460,f'{marked(z.value,z.p)}  [{g.num(z.lo)}, {g.num(z.hi)}]',8.2,green,True,'right')
assert len(g.u)==24
finish('Fig4','4','Which destinations do personal research topics help predict?')
g.begin(140,'Fig S10')
l(2,8,'Organizational minus regional gain by origin country',8.9,K,True)
l(501,8,'Ordered by number of returnees',7.55,txt,False,'right')
z=table('nested_by_country')
z=z[(z['mode']=='pre')&(z.stage=='org_minus_reg')&(z.n>=30)].sort_values('n',ascending=False)
assert len(z)==17 and sum(z.mean_gain>0)==16
a=area(38,25,461,81)
a.set(xlim=(-.6,len(z)-.4),ylim=(-25,77),yticks=[-20,0,20,40,60],xticks=np.arange(len(z)))
a.set_xticklabels(z.origin)
a.set_ylabel('Difference in gains',labelpad=2)
a.spines[['right','top']].set_visible(False)
a.grid(axis='y',lw=.5,color=pale)
a.axhline(0,lw=.7,color=txt,dashes=[2.1,2.1])
for i,r in enumerate(z.itertuples()):
    v=r.mean_gain
    a.plot([i,i],[0,v],color=g.linec,lw=1.2,zorder=2)
    dot(a,i,v,green,'D',None if v>=0 else 'white',4.2)
    l(38+461*(i+.6)/(len(z)+.2),126,str(r.n),7.35,txt,False,'center')
    g.rec('S10','Organization minus region',r.origin,'Countries with at least 30 eligible returnees',r.n,v,'nested_by_country.csv','pre, org_minus_reg, '+r.origin,'1,000 × loss reduction')
l(34,126,'n',7.6,txt,False,'right')
finish('FigS10','S10','Differences in gains by country')
with open(REF/'legacy_panels'/'Fig_4.csv',encoding='utf-8-sig') as f:old=list(csv.reader(f))
for row0 in old[1:]:
    assert row0[0][0]=='4'
    row0[0]='S9'+row0[0][1:]
write('Fig_S9.csv',old)

# Recover adjusted probabilities for both families after drawing the panels.
correction.generate(out)
