import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
G=4.30091727e-6; KPC=3.0856775814913673e16; GYR=3.15576e16
U=GYR/KPC              # 1 Gyr in kpc/(km/s)
H0=67.4e-3; Om=0.3153; OL=1-Om; LAM=OL*H0**2
T0=13.80*U
def tlook(z): # Gyr
    f=lambda x:1/((1+x)*np.sqrt(Om*(1+x)**3+OL))
    return quad(f,0,z,epsabs=1e-13)[0]/H0/U
b1,b2=6.0e10,1.2e11
SETS={'A':(5.0e11,1.0e12),'B':(1.8e12,3.8e12)}
CASES=[('none',0,None),('mu0 always',0.,-1),('mu0 z0.5',0.,.5),('mu0.95 z0.5',.95,.5),('mu3.5 z0.5',3.5,.5),('mu2 always',2.,-1)]
def lb_on(z):   # lookback (kpc/kms) over which clock is on
    if z is None: return 0.
    if z<0: return 1e9
    return tlook(z)*U
def pair(s):
    Q1,Q2=SETS[s]; M1,M2=b1+Q1,b2+Q2
    return M1+M2, Q1*Q2/(M1*M2)
def light(s,m=40.):
    Q1,Q2=SETS[s]; M=b1+b2+Q1+Q2
    return M,(Q1+Q2)*(m/(1+m))/M
def acc(d,GM,K,mu,L,on):
    a=-GM/d**2+LAM*d+L*L/d**3
    if on: a+=GM*K*(1+mu*d)*np.exp(-mu*d)/d**2
    return a
def back(d0,v0,GM,K,mu,L,lbon,tmax,nper=1):
    """integrate in lookback; return list of lookback times of periapses"""
    out=[]; y=[d0,v0]; t=0.
    segs=[]
    if lbon>0: segs.append((0.,min(lbon,tmax),True))
    if lbon<tmax: segs.append((lbon,tmax,False))
    for a0_,b_,on in segs:
        def f(t,y): return [-y[1],-acc(y[0],GM,K,mu,L,on)]
        def ev(t,y): return y[1]
        ev.direction=-1; ev.terminal=False
        def far(t,y): return y[0]-2e4
        far.terminal=True
        if y[1]==0: y[1]=1e-12
        s=solve_ivp(f,(a0_,b_),y,method='DOP853',rtol=1e-10,atol=1e-9,events=[ev,far])
        out+= [x for x,yy in zip(s.t_events[0],s.y_events[0]) if acc(yy[0],GM,K,mu,L,on)>0]
        y=list(s.y[:,-1])
        if s.t_events[1].size: break
    return out
