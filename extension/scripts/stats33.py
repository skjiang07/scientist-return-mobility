"""Country deletion inference. All intervals describe the chosen study design."""
from common33 import *
from scipy.stats import t
def jack(theta,drop,grps=None):
    z=np.array(drop,dtype=float)
    g=len(z)
    assert g>1 and np.isfinite(z).all()
    se=float(np.sqrt(g-1)*np.std(z))
    lo,hi=theta+se*t.ppf([.025,.975],g-1)
    lo90,hi90=theta+se*t.ppf([.05,.95],g-1)
    return dict(value=theta,se=se,lo=lo,hi=hi,p=t.sf(abs(theta)/se,g-1)*2 if se>1e-13 else np.nan,
                lo90=lo90,hi90=hi90,loo_min=z.min(),loo_max=z.max(),
                influence=(str(np.asarray(grps)[np.argmax(abs(z-theta))]) if grps is not None else ""))
def add_holm(table,keys,pc="p",out="p_holm"):
    from statsmodels.stats.multitest import multipletests
    table=table.copy()
    table[out]=np.nan
    for _,idx in table[table[pc].notna()].groupby(keys).groups.items():
        table.loc[idx,out]=multipletests(table.loc[idx,pc].values,method="holm")[1]
    return table

def within(x,w,g):
    ar=np.asarray(x,dtype=float)
    if ar.ndim==1:ar=ar[:,None]
    tot=np.bincount(g,w)
    assert tot.min()>0
    sumx=np.zeros((len(tot),ar.shape[1]))
    np.add.at(sumx,g,w[:,None]*ar)
    return ar-(sumx/tot[:,None])[g]

def demean(d,vars,w,key):
    if isinstance(key,str):key=[key]
    code,_=pd.factorize(pd.MultiIndex.from_frame(d[key]),sort=True)
    z=within(d[vars],w,code)
    return z,code

def fit(d,var="T",controls=CONTROL,keys=KEY,outcomes=None,weight="w",check=False):
    """Cell fixed effects nested within origin. Exposure slope in points. Categorical indicators supplied as columns."""
    if outcomes is None:outcomes=["Au","Al","A","O","local","D"]
    assert len(set([var]+controls))==len(controls)+1
    assert not set([var]+controls).intersection(outcomes)
    w=d[weight].to_numpy(float)
    n=len(w)
    z,g=demean(d,[var]+controls+outcomes,w,keys)
    assert np.isfinite(z).all() and (w>0).all()
    code,labels=categories(d.orig)
    assert pd.DataFrame({"g":g,"c":code}).groupby("g").c.nunique().max()==1
    ng=len(labels)
    k=1+len(controls)
    wx=z*np.sqrt(w[:,None])
    moments=np.array([wx[code==c].T@wx[code==c] for c in range(ng)])
    means=np.array([(w[code==c,None]*d.loc[code==c,outcomes].to_numpy(float)).sum(0) for c in range(ng)])
    def coef(m):
        # Partialling controls explicitly also detects whether T is estimable.
        qq=np.linalg.pinv(m[1:k,1:k],rcond=1.e-11,hermitian=True)@m[1:k,0]
        denom=m[0,0]-qq@m[1:k,0]
        assert denom>1.e-9,(var,denom,n)
        return (m[0,k:]-qq@m[1:k,k:])*100/denom,qq,denom
    def stats(M,b):
        r,qq,den=coef(M)
        result=dict(zip(outcomes,r))
        if all(name in outcomes for name in ["Au","Al","A","O","local"]):
            A,O,L=result["A"],result["O"],result["local"]
            s=b[outcomes.index("A")]/b[outcomes.index("local")]
            m=A-s*L
            assert abs(A+O-L)<1e-6 and abs(result["Au"]+result["Al"]-A)<1e-6
            if "D" in outcomes and "placed" in outcomes:assert abs(L+result["D"]-result["placed"])<1e-6
            if "confirmed" in outcomes:assert abs(L+result["D"]+result["ambiguous"]-result["confirmed"])<1e-6
            result.update(A_less_O=A-O,M=m,M_plus_L=m+L,M_minus_L=m-L,s=s*100,
                M_minus_abs_L=m-abs(L))
        return result,qq,den
    mat=moments.sum(0);scores=means.sum(0)
    theta,qq,den=stats(mat,scores)
    drops=pd.DataFrame([stats(mat-mm,scores-ss)[0] for mm,ss in zip(moments,means)],index=labels)
    influence=100*w*(z[:,0]-z[:,1:k]@qq)/den
    if check:
        align(influence@d[outcomes].values,[theta[a] for a in outcomes],tol=1e-5)
        align(influence@d[var].values,100,tol=1e-5)
    metadata=standard_stats(d)
    metadata.update(cells=int(g.max()+1),slope_variable=var,rel_variation=den/mat[0,0],
                    exposure_sd=np.sqrt(mat[0,0]/w.sum()),resid_sd=np.sqrt(den/w.sum()),
                    n_identified=int((np.abs(z[:,0]-z[:,1:k]@qq)>1.e-9).sum()))
    tab=[]
    for outcome,a in theta.items():
        # M-|L| has a kink. Supply point estimates only and use the two smooth tests for inference.
        if outcome=="M_minus_abs_L":continue
        jj=jack(a,drops[outcome],labels)
        tab.append(dict(**metadata,outcome=outcome,**jj))
    return pd.DataFrame(tab),drops,influence

def limits(tab,delta=(1,2,3,5)):
    U=tab.set_index("outcome")
    t0=U.loc["local"];p=U.loc["M_plus_L"];q=U.loc["M_minus_L"];m=U.loc["M"]
    df=t0.countries-1
    pjoint=max(t.sf(p.value/p.se,df),t.sf(q.value/q.se,df))
    out=[]
    for bound in delta:
        prob=max(t.sf((t0.value+bound)/t0.se,df),t.cdf((t0.value-bound)/t0.se,df))
        out.append(dict(n=t0.n,countries=t0.countries,limit=bound,local=t0.value,lo90=t0.lo90,hi90=t0.hi90,
                    min_bound=max(abs(t0.lo90),abs(t0.hi90)),p_TOST=prob,equivalent=int(prob<.05),
                    M=m.value,M_lo=m.lo,M_hi=m.hi,M_minus_abs_L=m.value-abs(t0.value),
                    M_plus_L=p.value,M_minus_L=q.value,p_joint=pjoint,p_both=max(prob,pjoint)))
    return pd.DataFrame(out)

def contrast(x,dx,y,dy):
    idx=dx.index.union(dy.index)
    d=dx.reindex(idx).fillna(x)-dy.reindex(idx).fillna(y)
    return dict(G=len(idx),**jack(x-y,d,idx))
