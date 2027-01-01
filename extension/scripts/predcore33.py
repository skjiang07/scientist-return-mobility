"""Country cross-validation and complete refits after deleting each source country."""
from stats33 import *
from paths33 import Y0, RICH, HISTORY
import itertools
from scipy.special import expit,logit
from scipy.linalg import solve
from scipy.linalg.blas import dsyrk

BASE=CONTROL+["gap","hostgap","h0","logregions"]
EXTENDED=BASE+[v for v in RICH if v not in BASE]+HISTORY
DUMMY=["field","period"]
FLAGS=["T","h0","old_edu","Tstrong","Tmodal","any1","two_any","wrong","Tsmall","Tinside"]
def design(d,features):
    """The known taxonomy supplies levels, not outcome encodings."""
    x=d[features].to_numpy(float)
    std=np.array([c not in FLAGS for c in features])
    oh=pd.get_dummies(d[DUMMY].astype(str),dtype=float).to_numpy(float)
    design=np.column_stack([np.ones(len(x)),x,oh])
    assert np.isfinite(design).all()
    return design,np.where(std)[0]+1
def normalize(x,col,tr,w):
    wt=w[tr]
    xx=x[tr][:,col]
    mean=np.average(xx,weights=wt,axis=0)
    scale=np.sqrt(np.average(np.square(xx-mean),weights=wt,axis=0))
    scale[scale<1.e-8]=1.
    z=x.copy()
    z[:,col]=(x[:,col]-mean)/scale
    return z
def logistic(Z,y,w,lam=1.,init=None):
    """Weighted binomial logit using a Newton solve. Objective is total weighted loss + lambda/2 times squared slopes."""
    p=Z.shape[1]
    beta=np.zeros(p)
    if init is None:
        mu=np.average(y,weights=w)
        assert 0<mu<1
        beta[0]=logit(mu)
    else:beta[:len(init)]=init
    penal=np.full(p,float(lam));penal[0]=0.
    for it in range(50):
        eta=Z@beta
        h=expit(eta)
        grad=Z.T@(w*(h-y))+penal*beta
        if np.max(abs(grad))<1.e-8:return beta
        root=np.sqrt(w*h*(1.-h))
        xw=(Z*root[:,None])
        H=dsyrk(1.,xw.T,lower=1)
        H.flat[::p+1]+=penal
        step=solve(H,grad,lower=True,assume_a="pos",overwrite_a=True,check_finite=False)
        score=step@grad
        if score<1.e-16:return beta-step
        if score>.001:
            direction=Z@step
            part=np.logaddexp(0.,eta)
            z=1.
            while z>1.e-6:
                diff=w@(np.logaddexp(0.,eta-direction*z)-part+y*(direction*z))
                diff+=.5*(penal@(step*z*(step*z-2*beta)))
                if diff<=-.001*z*score:break
                z*=.5
            step*=z
        beta-=step
        if np.max(abs(step))<1.e-9:return beta
    assert np.max(abs(grad))<1.e-6,("convergence",np.max(abs(grad)))
    return beta

def loss(p,y):
    p=np.clip(p,1e-14,1-1e-14)
    return np.where(y==1,-np.log(p),-np.log1p(-p))

def auc(score,y,w):
    k=w>0
    s=score[k];z=y[k];a=w[k]
    if len(np.unique(z))<2:return np.nan
    ix=np.unique(s,return_inverse=True)[1].ravel()
    pos=np.bincount(ix,weights=z*a);neg=np.bincount(ix,weights=(1-z)*a)
    return (pos@(np.cumsum(neg)-neg*.5))/(pos.sum()*neg.sum())

def folds(g,G,delete=True):
    for j in range(G):
        te=g==j
        yield ~te,te,[(0,te)]
    if delete:
        for j,h in itertools.combinations(range(G),2):
            left=g==j;right=g==h
            yield ~(left|right),left|right,[(j+1,right),(h+1,left)]

def predict(d,key,features,lam=1.,delete=True):
    X,col=design(d,features)
    g,labels=categories(d.orig);G=len(labels)
    y=d[key].to_numpy(float);w=d.w.to_numpy(float)
    P=np.full((1+G*int(delete),len(d)),np.nan)
    for tr,te,out in folds(g,G,delete):
        Z=normalize(X,col,tr,w)
        b=logistic(Z[tr],y[tr],w[tr],lam)
        for i,who in out:P[i,who]=expit(Z[who]@b)
    for i,row in enumerate(P):
        assert np.array_equal(np.isfinite(row),g!=(i-1))
    return P

def predict_time(tr,te,key,features,lam=1.):
    """Temporal check only. Training outcomes are fully observable no later than 2014."""
    assert tr.B.max()<=2009 and tr.L.max()<=2014 and te.B.min()>=2015
    d=pd.concat([tr,te],ignore_index=True)
    train=np.arange(len(d))<len(tr)
    X,col=design(d,features)
    y=d[key].to_numpy(float);w=d.w.to_numpy(float)
    groups=sorted(set(d.orig))
    P=np.full((1+len(groups),len(te)),np.nan)
    for i,s in enumerate(["(all)"]+groups):
        keep=d.orig.ne(s).to_numpy()
        u=keep&train;v=keep&~train
        Z=normalize(X,col,u,w)
        b=logistic(Z[u],y[u],w[u],lam)
        P[i,keep[~train]]=expit(Z[v]@b)
    return P,groups

def weighted_score(values,w):
    V=np.isfinite(values)
    counts=V@w
    assert counts.min()>0
    return (np.where(V,values,0.)@w)/counts

def summary(d,pred,outcome="Au",labels=None):
    y=d[outcome].to_numpy(float);w=d.w.to_numpy(float)
    labels=sorted(set(d.orig)) if labels is None else labels
    means=[];datas={}
    for name,P in pred.items():
        assert len(P)==len(labels)+1
        a=loss(P,y);b=(P-y)**2
        datas[name]={"log":a,"brier":b}
        means.append(dict(model=name,n=len(w),G=d.orig.nunique(),events=y.sum(),weight=w.sum(),
                    eff_people=w.sum()**2/(w@w),observed=np.average(y,weights=w),
                    predicted=np.average(P[0],weights=w),logloss=np.average(a[0],weights=w),
                    brier=np.average(b[0],weights=w),auc=auc(P[0],y,w)))
    return means,datas

def improvements(d,data,tests,labels=None,group=False,outcome="Au"):
    """Paired loss differences, per 1,000 cases. Models are refitted after each country deletion."""
    labels=sorted(set(d.orig)) if labels is None else labels
    y=d[outcome].to_numpy(float)
    orig=d.orig.to_numpy()
    W=d.w.to_numpy(float)
    eq=(d.w/d.groupby("orig").w.transform("sum")).to_numpy()
    allrows=[];sub=[];country=[];variation=[]
    for test,base,plus in tests:
        for loss_name in data[base]:
            diff=(data[base][loss_name]-data[plus][loss_name])*1000
            for how,w in [("people",W),("country",eq)]:
                z=weighted_score(diff,w)
                allrows.append(dict(comparison=test,base=base,extended=plus,metric=loss_name,weighting=how,
                        **jack(z[0],z[1:],labels)))
            if not group or loss_name!="log":continue
            for c in ["orig","dom","period","h0"]:
                groups=remap(d,c) if (c!="period" or d.B.max()<=2014) else pd.Series("2015-2019",index=d.index)
                arrays={}
                for level in sorted(groups.dropna().unique()):
                    mask=(groups==level).to_numpy()
                    w=W*mask
                    stat=dict(comparison=test,group=c,level=level,n=mask.sum(),events=int(y[mask].sum()),
                              G=d.orig[mask].nunique(),weight=w.sum(),share=w.sum()/W.sum())
                    if c=="orig":
                        country.append(dict(**stat,gain=np.average(diff[0],weights=w)))
                    elif stat["G"]>=4 and stat["n"]>=40:
                        vals=weighted_score(diff,w)
                        sub.append(dict(**stat,**jack(vals[0],vals[1:],labels)))
                        arrays[level]=vals
                for left,right in itertools.combinations(arrays.keys(),2):
                    vals=arrays[left]-arrays[right]
                    variation.append(dict(comparison=test,group=c,left=left,right=right,**jack(vals[0],vals[1:],labels)))
    return allrows,sub,country,variation

def check_models(d,target,covars):
    from sklearn.linear_model import LogisticRegression
    g=np.array(d.orig==d.orig.value_counts().index[0])
    Z,col=design(d,covars)
    w=d.w.to_numpy(float)
    X=normalize(Z,col,~g,w)
    y=d[target].to_numpy(float)
    v=logistic(X[~g],y[~g],w[~g])
    model=LogisticRegression(solver="lbfgs",penalty="l2",C=1.0,max_iter=2000,tol=1.e-12)
    model.fit(X[~g,1:],y[~g],sample_weight=w[~g])
    delta=np.max(np.abs(model.predict_proba(X[g,1:])[:,1]-expit(X[g]@v)))
    assert delta<5.e-5,delta
    return dict(outcome=target,training=int((~g).sum()),test=int(g.sum()),max_probability_error=delta)
