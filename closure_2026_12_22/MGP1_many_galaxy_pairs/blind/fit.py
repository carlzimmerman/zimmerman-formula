import numpy as np
from scipy.optimize import minimize
from scipy.special import erf
ED=[50,100,200,350,500]
def fit(u,F,w=None,x0=None):
    """u scaled dv, F = half window in scaled units (per pair), returns s, floor share"""
    w=np.ones(len(u)) if w is None else w; w=w/w.sum()
    def nl(t):
        s=np.exp(t[0]);f=1/(1+np.exp(-t[1]))
        g=np.exp(-u*u/2/s/s)/(np.sqrt(2*np.pi)*s*erf(F/s/np.sqrt(2)))
        return -np.sum(w*np.log((1-f)*g+f/(2*F)))
    best=None
    for st in ([np.log(150),-2.],) if x0 is None else (x0,):
        r=minimize(nl,st,method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-8,maxiter=400))
        if best is None or r.fun<best.fun: best=r
    return np.exp(best.x[0]),1/(1+np.exp(-best.x[1])),best.x
def scale(mt): return (10**(11.3-mt))**(1/3)
def rings(R,dv,mt,w=None,vc=1000.):
    f=scale(mt);o=[]
    for lo,hi in zip(ED[:-1],ED[1:]):
        k=(R>=lo)&(R<hi);o.append(fit(dv[k]*f[k],vc*f[k],None if w is None else w[k])[:2])
    return np.array(o)
BM=np.arange(10.8,11.81,.2)
def weights(mt,mtd):
    b=np.clip(np.digitize(mt,BM),1,len(BM)-1);bd=np.clip(np.digitize(mtd,BM),1,len(BM)-1)
    n=np.bincount(b,minlength=len(BM));nd=np.bincount(bd,minlength=len(BM))
    return (nd/np.maximum(n,1)/len(mtd))[b]*len(mt)
