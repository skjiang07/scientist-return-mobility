"""Penalised binary logistic fit. Intercept unpenalised. The fit scales slopes in the training set only."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
def train26(X,y,penalty=1.):
 X=np.asarray(X,float); y=np.asarray(y,float)
 assert X.ndim==2 and len(X)==len(y)and y.min()==0 and y.max()==1 and np.isfinite(X).all()
 u=X.mean(0);s=X.std(0);off=s<1.e-10;s[off]=1.
 Z=np.ascontiguousarray((X-u)/s);Z[:,off]=0.
 def loss(beta):
  f=Z@beta[1:]+beta[0];v=expit(f)-y
  return (np.logaddexp(0.,f).sum()-y@f+.5*penalty*beta[1:]@beta[1:]),np.r_[v.sum(),Z.T@v+penalty*beta[1:]]
 m=minimize(loss,np.r_[np.log(y.mean()/(1.-y.mean())),np.zeros(X.shape[1])],jac=True,method='L-BFGS-B',options={'ftol':1.e-12,'maxiter':260,'gtol':1.e-7})
 assert m.success and max(abs(m.jac))/len(X)<1.e-5,(m.message,max(abs(m.jac)),len(X))
 b=m.x[1:]/s
 return np.r_[m.x[0]-u@b,b]
def score(X,b):
 return expit(X@b[1:]+b[0])
def auc26(y,p):
 from scipy.stats import rankdata
 yes=(y==1)
 npos=yes.sum()
 nneg=len(yes)-npos
 return (rankdata(p)[yes].sum()-npos*(npos+1)/2)/(npos*nneg)if npos*nneg>0 else np.nan
