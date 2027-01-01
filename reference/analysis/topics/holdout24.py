"""Post hoc predictive check on unordered swaps. Outcomes are orientations of
pairs of observed destinations, not probabilities of obtaining a research post.
Fit on all other countries. Loss is invariant to switching the presentation order.
"""
from pairs24 import *
def calc(t,model,cols,mode='pooled'):
    x=t[cols].values.astype(float)
    g,groups=pd.factorize(t.country,sort=True)
    wt=1./(t.n.values-1)
    if mode=='equal':
        wt=wt/np.bincount(g,wt)[g]
    elif mode=='person':
        count=np.bincount(np.r_[t.one,t.two])
        wt=.5/count[t.one]+.5/count[t.two]
    ww=wt/wt.sum()
    out=np.zeros(len(t))
    cs=[]
    for skip,cn in enumerate(groups):
        test=(g==skip);train=~test
        w=ww[train]/ww[train].sum()
        ss=np.sqrt(w@(x[train]**2))
        ss=np.maximum(ss,1e-6)
        xt=x[train]/ss
        def f(b):
            eta=xt@b
            return w@np.logaddexp(0.,-eta),-(w*expit(-eta))@xt
        r=minimize(f,np.zeros(len(cols)),jac=True,method='BFGS',options={'gtol':1e-7,'maxiter':250})
        assert np.abs(r.jac).max()<1e-5
        b=r.x/ss
        out[test]=x[test]@b
        cs.append(dict(held_out=cn,model=model,training=mode,**{c:k for c,k in zip(cols,b)}))
    return out,cs
def roll(x,score,base,weights,sub,mode,lab):
    c=(x.country.values)
    w0=weights*sub.astype(float)
    w=w0/w0.sum()
    g,labels=pd.factorize(c,sort=True)
    den=np.bincount(g,w)
    ll0=np.logaddexp(0.,-base)
    ll1=np.logaddexp(0.,-score)
    gain=ll0-ll1
    acc=lambda y:np.where(abs(y)<1e-7,.5,y>0).astype(float)
    diff=acc(score)-acc(base)
    means=(np.bincount(g,w*gain)[den>0]/den[den>0])
    vals=dict(model=lab,weight=mode,pairs=int(sub.sum()),people=len(pd.unique(x.loc[sub,['one','two']].values.ravel())),countries=len(means),
            positive=(means>1e-7).sum(),negative=(means< -1e-7).sum(),base_loss=w@ll0,loss=w@ll1,loss_gain=w@gain,median_gain=np.median(means),equal_gain=np.mean(means),acc0=100*(w@acc(base)),acc1=100*(w@acc(score)),accuracy_gain=100*(w@diff))
    return vals,[dict(country=k,pairs=int(sum((c==k)&sub)),gain=v)for k,v in zip(labels[den>0],means)]
def checkcv(pool):
    d=load(pool)
    f=pd.read_parquet(private('opps_'+pool))
    m=score_file(pool,'main')
    fit=np.empty(len(d));fit[m['ii'][m['ii']==m['jj']]]=m['score'][m['ii']==m['jj']]
    summaries=[];countries=[];fits=[];sign=[]
    for rule,subset in [('identifier','no_link'),('identifier','all'),('identifier','keep_link')]+([('site','no_link')]if pool=='main'else []):
        x=pd.read_parquet(private('pairs_'+pool+'_'+rule+'_'+subset))
        l=fit[x.one];r=fit[x.two]
        pp=(l>1e-6)&(r>1e-6)
        flag=dict(pool=pool,rule=rule,subset=subset)
        with_fit=(l+r>1e-6)
        large=x.highboth.values
        for name,yes in [('all',x.n>1),('bothzero',~with_fit),('bothpos',pp),('onepos',~pp&with_fit),('bothpos_n3',pp&large),('both0_n3',~with_fit&large),('both_zero_active',~with_fit&(x.bothactive==1)),('both_mid',pp&(l<.999999)&(r<.999999))]:
            for match,base in [('bin',x.samebin),('unchanged',x.exact)]:
                if (base&yes&(x['loc']!=0)).any():
                    sign.append(dict(**flag,variant=name,match=match,**check(x,base&yes)))
        fh=['score','cos','logvol','total','zero','full','weak','rich','active']+(['subfield']if pool=='main'else [])
        cnt=['own','co','dual'] if subset=='all' else []
        for mode in (['pooled','equal','person']if pool=='main' and rule=='identifier'else['pooled']):
            w=1./(x.n.values-1)
            if mode=='equal':
                w=w/x.country.map(pd.Series(w).groupby(x.country).sum()).values
            if mode=='person':
                count=np.bincount(np.r_[x.one,x.two])
                w=.5/count[x.one]+.5/count[x.two]
            eta={'random':np.zeros(len(x))}
            for model,cols in [('fit',fh+cnt),('region',fh+cnt+['loc']),('split',fh+cnt+['ngain','hgain'])]:
                eta[model],co=calc(x,model,cols,mode)
                fits.extend([dict(**flag,**c)for c in co])
            for lab,alt in [('fit','random'),('region','fit'),('split','region')]:
                for sample,sub in [('all',x.n.values>1),('informative',x['loc'].values!=0),('positive_fit',pp),('prior_activity',x.bothactive.values==1)]:
                    vals,by=roll(x,eta[lab],eta[alt],w,sub,mode,lab)
                    summaries.append(dict(**flag,slice=sample,baseline=alt,**vals))
                    if sample=='all':
                        countries.extend([dict(**flag,slice=sample,weight=mode,model=lab,baseline=alt,**c)for c in by])
            printlog('prediction',pool,rule,subset,mode)
        for label,t in [('paired_exact',sign),('prediction',summaries),('prediction_countries',countries),('cv_slopes',fits)]:csvout(t,pool+'_'+label)
if __name__=='__main__':
 for pool in ['main','second']:checkcv(pool)
