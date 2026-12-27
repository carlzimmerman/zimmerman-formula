# Earth-Mars range signal from the Sun's anomalous acceleration: heliocentric planets feel -dA(t). Linear response, 20 yr, fitted for 8 initial values + GM_sun + GM_Jupiter-like indirect amplitude (2 comps free)
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from h_sun_reflex import *
V230=230e3*np.array([.4930,-.1111,.8625])
def orb0(i):
    a,e,w,l0,gm=PL[i]; n=np.sqrt(GMS/(a*AU)**3); M=np.radians(l0-w); E=M
    for _ in range(50): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x,y=a*AU*(np.cos(E)-e),a*AU*np.sqrt(1-e*e)*np.sin(E); r=1-e*np.cos(E)
    vx,vy=-a*AU*n*np.sin(E)/r,a*AU*n*np.sqrt(1-e*e)*np.cos(E)/r; w=np.radians(w); R=np.array([[np.cos(w),-np.sin(w)],[np.sin(w),np.cos(w)]])
    return np.r_[R@[x,y],R@[vx,vy]]
te=np.arange(0,20,.02)*YR
def lin(i,force,d0=np.zeros(4),dg=0.):
    def rhs(t,y):
        x,v,d,u=y[:2],y[2:4],y[4:6],y[6:8]; r=np.hypot(*x)
        return np.r_[v,-GMS*x/r**3,u,-GMS*(d/r**3-3*x*(x@d)/r**5)-dg*GMS*x/r**3+force(t)]
    s=solve_ivp(rhs,(0,te[-1]),np.r_[orb0(i),d0],t_eval=te,rtol=1e-9,atol=[1e2]*2+[1e-4]*2+[1e-4]*2+[1e-10]*2,method='DOP853'); return s.y[:2],s.y[4:6]
zero=lambda t:np.zeros(2)
xe,_=lin(2,zero); xm,_=lin(3,zero); u=(xm-xe)/np.hypot(*(xm-xe))
rng=lambda de,dm:((dm-de)*u).sum(0)
B=[]
for j in range(4):
    d=np.zeros(4); d[j]=1e3 if j<2 else 1e-4
    B+= [rng(lin(2,zero,d)[1],0*xe),rng(0*xe,lin(3,zero,d)[1])]
B.append(rng(lin(2,zero,dg=1e-9)[1],lin(3,zero,dg=1e-9)[1]))
B.append(np.ones(len(te)))
aJ=pull(te,[4]); cs=CubicSpline(te,aJ*1e-7,axis=1); B.append(rng(lin(2,lambda t:-cs(t))[1],lin(3,lambda t:-cs(t))[1]))   # mass of Jupiter, indirect part
B=np.array(B).T; B/=np.linalg.norm(B,axis=0)
def sig(fn,a0,lam,V):
    span,dt=200.,.005; N=int(span/dt); F,_,_=anomaly(fn,a0,lam,V,dt=dt,span=span)
    t=(np.arange(N)-N/2)*dt*YR; t=t[int(.4*N):int(.6*N)]; t=t-t[0]
    c=CubicSpline(t,F,axis=1); s=rng(lin(2,lambda x:-c(x))[1],lin(3,lambda x:-c(x))[1])
    res=s-B@np.linalg.lstsq(B,s,rcond=1e-12)[0]; return s.std(),res.std()
for foot,a0 in (('can',9.3619e-11),('alt',1.1279e-10)):
    for fn,V,l in (('eq14',(0,0,0),1.),('eq14',(0,0,0),10.7),('eq14',(0,0,0),47.),('explaw',(0,0,0),0),('explaw',(0,0,0),1.),('explaw',(0,0,0),10.7),('explaw',(0,0,0),47.),('exp',(0,0,0),0),('exp',V230,0),('exp',V230,1.),('exp',V230,10.7),('exp',V230,47.)):
        print(foot,fn,'rest' if not np.any(V) else '230',l,'Earth-Mars range: rms %.2g m, after fitting orbits, GM_sun, Jupiter mass: %.2g m'%sig(fn,a0,l,V),flush=True)
