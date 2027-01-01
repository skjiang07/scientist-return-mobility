"""Validate deletion SE against the frozen endpoints. Takes two paths: aggregate folder and the private replay's evidence folder."""
import os,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
def create(folder,evidence):
    sys.path.insert(0,str(folder))
    from inference import RESTRICTED,source,tmethod
    out=[];checks=[]
    for f in RESTRICTED:
        v,l,h,g=tmethod(f)
        d=source(f)
        tmp=(d[h]-d[l])/(2*t.ppf(.975,d[g]-1))
        y=pd.read_csv(evidence/(f+'.csv'),float_precision='round_trip',keep_default_na=False,na_values=[''])
        assert len(y)==len(d)
        new=y['vary_se22' if f=='C1_assignment_support' else 'se22']
        np.testing.assert_allclose(new,tmp,rtol=1.e-7,atol=1.e-7)
        for k in d.columns:
            if k not in (v,l,h,g) and d[k].dtype!='object':continue
            if d[k].dtype=='object':pd.testing.assert_series_equal(d[k],y[k],check_dtype=False)
            else:np.testing.assert_allclose(y[k],d[k],rtol=1.e-7,atol=1.e-7)
        checks.append([f,len(d),float(np.max(np.abs(new-tmp))),float((y[[l,h,v]]-d[[l,h,v]]).abs().max().max()),'verified'])
        for i,se in enumerate(new):out.append([f,i+1,se,int(d.iloc[i][g])])
    p=folder/'check'
    pd.DataFrame(out,columns=['source','row','se','clusters']).to_csv(p/'delete_country_se.csv',index=False)
    log=pd.DataFrame(checks,columns=['source','n','max_se_difference','max_interval_or_estimate_difference','status'])
    log.to_csv(p/'se_validation.csv',index=False)
    print(log.to_string(index=None))
if __name__=='__main__':
    create(Path(sys.argv[1]),Path(sys.argv[2]))
