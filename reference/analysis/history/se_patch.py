"""Export existing delete-country standard errors without changing any model or observations.
Run only inside a new staging copy of the analysis scripts. An unexpected version aborts.
"""
from pathlib import Path
def add_se(root):
    patches={'exchange20':('return dict(est=m,lo=m-half','return dict(se22=se,est=m,lo=m-half'),
             'overlap20':('out=dict(cells=q.ix.nunique()','out=dict(se22=se,cells=q.ix.nunique()'),
             'scale20':('dict(rule=lab,metric=y,countries=len(g)','dict(se22=se[j],rule=lab,metric=y,countries=len(g)'),
             'bridge20':('dict(rule=r,keys=keys[-1],scenario=phase,n=len(b)','dict(se22=se[j],rule=r,keys=keys[-1],scenario=phase,n=len(b)')}
    for file,(a,b) in patches.items():
        p=root/(file+'.py');s=p.read_text()
        assert s.count(a)==1,(p,a)
        p.write_text(s.replace(a,b))
if __name__=='__main__': add_se(Path.cwd())
