"""w1 = A f + b + noise. Core N(s_bin^2 + e^2 + A^2 sp^2) free in 4 bins of angular size, wide outliers without signal."""
import numpy as np
from scipy.optimize import minimize
S0=1e-3
def nll(t,w,e2,f,sp2,b):
    A,bb=t[0],t[1]*S0; v=np.exp(2*t[2:6])[b]*S0**2+e2+A*A*sp2; p=1/(1+np.exp(-t[6])); vo=(np.exp(2*t[7])*S0**2)+v-A*A*sp2
    r=w-bb-A*f; ro=w-bb
    c=(1-p)*np.exp(-.5*r*r/v)/np.sqrt(v)+p*np.exp(-.5*ro*ro/vo)/np.sqrt(vo); return -np.log(c+1e-300).sum()
def fit(w,e,f,sp,b,t0=None):
    t0=np.array([0.,0,-.3,-.3,-.3,-.3,-2,1.2]) if t0 is None else t0; a=(w,e**2,f,sp**2,b); best=None
    for A in ((0.,1.) if t0[0]==0 else (t0[0],)):
        x=t0.copy(); x[0]=A; r=minimize(nll,x,a,method="BFGS",options=dict(gtol=1e-3*max(1,len(w)/1000)))
        if best is None or r.fun<best.fun: best=r

    return best
def err(best,a):
    def prof(A):
        g=lambda y:nll(np.concatenate([[A],y]),*a); return minimize(g,best.x[1:],method="BFGS",options=dict(gtol=1e-2)).fun-best.fun
    out=[]
    for s in (1,-1):
        d=.05
        while prof(best.x[0]+s*d)<.5 and d<50: d*=1.6
        lo,hi=d/1.6 if d>.05 else 0,d
        for _ in range(7):
            q=(lo+hi)/2
            if prof(best.x[0]+s*q)<.5: lo=q
            else: hi=q
        out.append((lo+hi)/2)
    return sum(out)/2
def run(w,e,f,sp,b,nflip=0,rng=None):
    r=fit(w,e,f,sp,b); a=(w,e**2,f,sp**2,b); s=err(r,a); fl=[]
    for _ in range(nflip):
        q=rng.choice([-1.,1.],len(w)); x=r.x.copy(); x[0]=0.; fl.append(minimize(nll,x,(w,e**2,f*q,sp**2,b),method="BFGS",options=dict(gtol=1e-2)).x[0])
    return r.x,s,(np.std(fl) if nflip else np.nan)
