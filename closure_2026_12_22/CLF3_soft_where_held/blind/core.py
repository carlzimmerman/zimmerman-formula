import numpy as np
from math import log1p,log,exp,sqrt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
G=6.6743e-11;Ms=1.98892e30;kpc=3.0856776e19
A0={'can':9.3603e-11,'alt':1.1312e-10}
def _ser(v,n0):
    s=0.;
    for n in range(n0,n0+14): s+=(-1)**(n)*v**n/n
    return s
def J(u): return -_ser(u,3) if u<.03 else u*u/2-u+log1p(u)
def L(v): return _ser(v,2) if v<.03 else v-log1p(v)
def Jp(u): return u*u/(1+u)
def Jpp(u): return u*(2+u)/(1+u)**2
def F1(w):
    v=Jp(w); return L(v)+v*(w-v)-(J(w)-J(v))
class Key:
    def __init__(s,th): s.th=th
    def u1(s,S):
        T=S*S/2/s.th; x=(1.5*T)**(1/3) if T<.3 else 1+T
        for i in range(60):
            d=(F1(x)-T)/(Jpp(x)*(x-Jp(x))); xn=x-d
            if xn<=0: xn=x/2
            if abs(xn-x)<1e-14*x: x=xn;break
            x=xn
        return x
    def all(s,u,S):
        """s,su,sS, etaS at (u,S)"""
        w=s.u1(S)
        if u>=w: return 0.,0.,0.,0.,w
        v=Jp(w)
        if u<v: return s.th*u/(1+u), s.th/(1+u)**2,0.,S,w
        return s.th*(Jp(w)-Jp(u)),-s.th*Jpp(u),S/(w-v),S*(w-u)/(w-v),w
def rhs_out(k,mu):
    def f(r,y):
        S=exp(y[0]);u=exp(y[1]);s,su,sS,eS,w=k.all(u,S)
        f_=u/(1+u)-s; fu=1/(1+u)**2-su; fS=-sS
        return [-mu*u/S,(-mu*eS-2*f_/r+fS*mu*u)/fu/u]
    return f
def outer(k,mu,lnA,xs=25.,rtol=1e-10,rmin=.05):
    r0=xs/mu; S0lin=lnA-xs-log(r0); q=log((1+1/xs))  # S=A e^-mur/r, u=S(1+1/x)
    def ev(r,y): return y[1]-log(k.u1(exp(y[0])))
    ev.terminal=True
    return solve_ivp(rhs_out(k,mu),[r0,rmin],[S0lin,S0lin+q],method='DOP853',rtol=rtol,atol=rtol,events=ev,dense_output=True)
def halo(th,mu,M,ft,**kw):
    k=Key(th);a0=A0[ft];x0=G*M*Ms/a0/kpc**2
    def g(lnA):
        s=outer(k,mu,lnA,**kw); r=s.t[-1];u=exp(s.y[1,-1])
        return log(r*r*Jp(u)/x0)
    grid=np.linspace(-9,9,19)  # A in kpc
    p=None;br=None
    for a in grid:
        try:v=g(a)
        except Exception: v=None
        if p and v is not None and p[1]*v<0: br=(p[0],a);break
        p=(a,v) if v is not None else None
    a=brentq(g,*br,xtol=1e-12)
    s=outer(k,mu,a,**kw)
    return dict(k=k,mu=mu,x0=x0,a0=a0,lnA=a,sol=s,R=s.t[-1],uR=exp(s.y[1,-1]),SR=exp(s.y[0,-1]))
def ulaw(x): return (x+sqrt(x*x+4*x))/2
