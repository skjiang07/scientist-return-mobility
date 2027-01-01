"""Check S19 and delayed-paper outputs against a fresh, private replay."""
from pathlib import Path
import sys
import pandas as pd, numpy as np
from scipy.stats import t
def check(folder,scratch):
    sys.path.insert(0,str(folder))
    from inference import source
    out=[]
    for f in ['stress_checks','paper_and_years']:
        d=source(f)
        y=pd.read_csv(scratch/'evidence'/(f+'.csv'),float_precision='round_trip',keep_default_na=False,na_values=[''])
        assert d[['sample','rule']].equals(y[['sample','rule']])
        for a,v,l,h,g in [('c','cest','clo','chi','cG'),('t','tgap','tlo','thi','tG'),('h','hest','hlo','hhi','hc')]:
            new=y[a+'se22'];rad=new*t.ppf(.975,d[g]-1)
            np.testing.assert_allclose(y[v],d[v],atol=1e-7,rtol=1e-8)
            np.testing.assert_allclose(d[l],y[v]-rad,atol=1e-7,rtol=1e-8)
            np.testing.assert_allclose(d[h],y[v]+rad,atol=1e-7,rtol=1e-8)
            for i,se in enumerate(new):out.append([f,i+1,a,se,int(d.iloc[i][g])])
    p=folder/'check'; print('Checked',len(out),'specifications')
    pd.DataFrame(out,columns=['source','row','outcome','se','clusters']).to_csv(p/'additional_se.csv',index=False)
    q=pd.read_csv(scratch/'repeat'/'late22.csv')
    o=source('late_papers')
    assert o.id.equals(q.id)
    np.testing.assert_allclose(q[['value','lo','hi']],o[['value','lo','hi']],atol=1e-9)
    assert q.valid.min()==q.valid.max()==9999
    print('Reproduced',len(q),'intervals with 9999 draws')
    q=q[q.unit=='points']
    q[['id','n','value','lo','hi','clusters','valid','nonpositive','nonnegative','lo99','hi99','lo999','hi999']].to_csv(p/'percentile_checks.csv',index=False)
if __name__=='__main__':check(Path(sys.argv[1]),Path(sys.argv[2]))
