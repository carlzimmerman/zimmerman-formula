"""w1 = A f + b + noise. Core N(s_bin^2 + e^2 + A^2 sp^2) free in 4 bins of angular size, wide outliers without signal."""
import numpy as np
from scipy.optimize import minimize
S0=1e-3
SA=0.02            # step scale of A, so that the minimiser sees all parameters on one scale
def nll(t,w,e2,f,sp2,b):
    A,bb=t[0]*SA,t[1]*S0; v=np.exp(2*t[2:6])[b]*S0**2+e2+A*A*sp2; p=1/(1+np.exp(-t[6])); vo=(np.exp(2*t[7])*S0**2)+v-A*A*sp2
    r=w-bb-A*f; ro=w-bb
    c=(1-p)*np.exp(-.5*r*r/v)/np.sqrt(v)+p*np.exp(-.5*ro*ro/vo)/np.sqrt(vo); return -np.log(c+1e-300).sum()
def nlg(t,w,e2,f,sp2,b):
    """the same with its gradient"""
    A,bb=t[0]*SA,t[1]*S0; s2=np.exp(2*t[2:6])[b]*S0**2; S2=np.exp(2*t[7])*S0**2; v=s2+e2+A*A*sp2; vo=S2+s2+e2; p=1/(1+np.exp(-t[6])); ro=w-bb; r=ro-A*f
    c1=(1-p)*np.exp(-.5*r*r/v)/np.sqrt(v); c2=p*np.exp(-.5*ro*ro/vo)/np.sqrt(vo); c=c1+c2+1e-300; q1,q2=c1/c,c2/c; g1=q1*(r*r/v-1)/v/2; g2=q2*(ro*ro/vo-1)/vo/2
    G=np.concatenate([[SA*(q1*r*f/v+g1*2*A*sp2).sum(),S0*(q1*r/v+q2*ro/vo).sum()],np.bincount(b,(g1+g2)*2*s2,4),[(q2*(1-p)-q1*p).sum(),(g2*2*S2).sum()]]); return -np.log(c).sum(),-G
def fit(w,e,f,sp,b,t0=None):
    t0=np.array([0.,0,-.3,-.3,-.3,-.3,-2,1.2]) if t0 is None else t0; a=(w,e**2,f,sp**2,b); best=None
    for A in (0.,1.):
        x=t0.copy(); x[0]=A/SA; r=minimize(nlg,x,a,jac=True,method="BFGS",options=dict(gtol=1e-3*max(1,len(w)/1000)))
        if best is None or r.fun<best.fun: best=r

    return best
def err(best,a):
    def prof(A):
        g=lambda y:(lambda u:(u[0],u[1][1:]))(nlg(np.concatenate([[A/SA],y]),*a)); return minimize(g,best.x[1:],jac=True,method="BFGS",options=dict(gtol=1e-2)).fun-best.fun
    out=[]
    for s in (1,-1):
        d=.002
        while prof(best.x[0]*SA+s*d)<.5 and d<50: d*=2
        lo,hi=d/2 if d>.002 else 0,d
        for _ in range(7):
            q=(lo+hi)/2
            if prof(best.x[0]*SA+s*q)<.5: lo=q
            else: hi=q
        out.append((lo+hi)/2)
    return sum(out)/2
def run(w,e,f,sp,b,nflip=0,rng=None):
    r=fit(w,e,f,sp,b); a=(w,e**2,f,sp**2,b); s=err(r,a); fl=[]
    for _ in range(nflip):
        q=rng.choice([-1.,1.],len(w)); x=r.x.copy(); x[0]=0.; fl.append(minimize(nlg,x,(w,e**2,f*q,sp**2,b),jac=True,method="BFGS",options=dict(gtol=1e-2)).x[0]*SA)
    x=r.x.copy(); x[0]*=SA; run.flips=np.array(fl); return x,s,(np.std(fl) if nflip else np.nan)
