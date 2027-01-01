"""Export the exact points in Supplementary Fig. 11 and the diagnostics in Tables 79 and 80.
Standard library only. Paths are relative to this file.
"""
import csv, sys, math
from pathlib import Path
HERE=Path(__file__).resolve().parent.parent
def read(name):
    folder = HERE if name in {'corroboration','corroboration_counts','scale_bridge'} else HERE.parent
    with open(folder/'results'/(name+'.csv'),encoding='utf-8-sig',newline='')as f:
        return list(csv.DictReader(f))

def make():
    columns=['Measure','Group or specification','Rule','People','Estimate','Lower','Upper','Unit','Interval or bounds','Aggregate source','Record or column','Null','P (two-sided)','Stars','Test ID']
    fig=[['Panel']+columns]
    note=[['Table']+columns]
    def add(out,panel,measure,name,rule,n,est,unit,src,rec,lo='',hi=''):
        out.append([panel,measure,name,rule,int(n),float(est),float(lo) if lo!='' else None,float(hi) if hi!='' else None,unit,
                    '95% country wild bootstrap' if lo!='' else 'Descriptive',src+'.csv',rec,None,None,None,None])
    y=read('yearly_affiliations')
    for panel,col,label in [('a','origin_country','Origin country'),('b','former_institution','Former institution'),('c','return_institution','Institution at confirmation')]:
        for route in 'OAD':
            rows=sorted([r for r in y if r['timing']=='all'and r['route']==route],key=lambda r:-int(r['years_before_L']))
            assert [int(x['years_before_L'])for x in rows]==list(range(9,0,-1))
            for r in rows:
                yr=r['years_before_L']
                add(fig,'S11'+panel,label,'Route '+route+' at L minus '+yr,'Identifier',r['n'],r[col],'%','yearly_affiliations','all / '+route+' / '+yr+' / '+col)
    c=read('clean_break')
    for label,key in [('All located returnees','all'),('Listed, B to L minus 2','not no affiliation in the origin country, B to L-2'),
                      ('None, B to L minus 2','no affiliation in the origin country, B to L-2'),
                      ('None, B to L minus 3','no affiliation in the origin country, B to L-3'),
                      ('None through L minus 2, later','no affiliation in the origin country, B to L-2, and return after 6 to 10 years')]:
        r,=[x for x in c if x['sample']==key and x['id']=='share'and x['rule']=='identifier']
        add(fig,'S11d','Institutional share of excess',label,'Identifier',r['n'],r['value'],'%','clean_break','share / '+key,r['lo'],r['hi'])
    labels={'no_listing':'No listing','at_least_one':'At least one year','every_year_min_two':'All years (at least two)','no_postbaseline_year':'No intervening year','no_corroboration':'No corroborated year','unknown_country':'Unassigned country'}
    counts={q['group']:int(q['n'])for q in read('corroboration_counts')}
    assert counts['no_listing']==sum(counts[k]for k in list(labels)[3:]+['at_least_one'])==3466
    for a in read('corroboration_counts'):
        add(note,'T79','People in screen or exclusion',labels[a['group']],'All routes',3466,a['n'],'people','corroboration_counts',a['group'])
    for a in read('corroboration'):
        assert int(a['n'])==counts[a['group']] and int(a['eligible'])<=int(a['outside_O'])
        assert abs(float(a['share'])-100*float(a['xO'])/float(a['xS']))<1e-8
        assert abs(float(a['C1'])-float(a['observed'])+float(a['expected']))<1e-8
        for key,measure,unit,scope in [('share','Institutional share of excess','%','n'),('lag_share','Share at equal time to return','%','n'),('C1','Regional excess outside O','pp','eligible')]:
            add(note,'T79',measure,labels[a['group']],a['rule'].title(),a[scope],a[key],unit,'corroboration',a['group']+' / '+key,a.get(key+'_lo',''),a.get(key+'_hi',''))
    b=read('scale_bridge')
    for a in b:
        assert abs(float(a['observed_pct'])-float(a['expected_pct'])-float(a['excess_pp']))<1e-8
        assert abs(float(a['excess_pp'])*float(a['n'])/100-float(a['equivalent_n']))<1e-8
        if a['benchmark']=='eligible outside former':
            q,=[r for r in b if r['benchmark']=='former returns fixed'and r['cell']==a['cell']and r['rule']==a['rule']]
            assert abs(float(q['equivalent_n'])-float(a['equivalent_n']))<1e-8
        for key,title,unit in [('observed_pct','Observed A','%'),('expected_pct','Expected A','%'),('excess_pp','Excess A','pp'),('equivalent_n','Observed minus expected A','matches')]:
            add(note,'T80',title,a['benchmark'].capitalize(),a['rule'].title()+' / '+('domain' if a['cell']=='dom' else 'field'),a['n'],a[key],unit,'scale_bridge',key)
    assert len(fig)==87 and len(note)==106
    return {'Fig S11':fig,'N40 Checks':note}
if __name__=='__main__':
    d=Path(sys.argv[1])
    d.mkdir(exist_ok=True,parents=True)
    for name,rows in make().items():
        with (d/(name.replace(' ','_')+'.csv')).open('w',encoding='utf8',newline='') as f:
            csv.writer(f).writerows(rows)
