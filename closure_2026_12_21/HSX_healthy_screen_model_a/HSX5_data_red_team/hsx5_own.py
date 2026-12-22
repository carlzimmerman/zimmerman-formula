"""SHO31 own solver for model A. Written from the Lagrangian in SHO25 RESULT section 2, before sho25.py was opened.
lap Phi = lap phi + div K[(nu-1) grad K phi];  lengths in units of r_M = sqrt(GM/a0), fields in a0."""
import numpy as np
from scipy.special import erf
G=6.6743e-11; MSUN=1.98892e30; GMS=1.32712440018e20; AU=1.495978707e11; PC=3.0856775814913673e16
A0={'can':9.3603e-11,'alt':1.1312e-10}
PARK=5.2e-27; HEES=9.0e-27
PLAN={'Earth':(1.0,8.6e-15),'Mars':(1.5237,1.40e-15),'Saturn':(9.5826,6.9e-15)}
SQ2=np.sqrt(2.0); SQPI=np.sqrt(np.pi)
def nu1(y):                      # nu-1 for nu = 1/2 + sqrt(1/4+1/y), no cancellation
    s=1.0/y; return s/(0.5+np.sqrt(0.25+s))
def newt_of_total(x): return x*x/(1.0+x)   # x = y nu(y)  <=>  mu = x/(1+x)
def msm(t):                      # mass of a unit Gaussian-smoothed point inside t = r/ell
    t=np.asarray(t,float); out=erf(t/SQ2)-np.sqrt(2/np.pi)*t*np.exp(-t*t/2)
    s=t<1e-2; return np.where(s,np.sqrt(2/np.pi)*(t**3/3-t**5/10),out)
def grid(xi,npd,nmu,lo=1e-4,hi=1e4):
    """log r Gauss panels, Gauss mu"""
    a=np.log(lo*min(xi,1)); b=np.log(hi*max(xi,1)); n=max(4,int(np.ceil((b-a)/np.log(10)*npd/8)))
    xg,wg=np.polynomial.legendre.leggauss(8); e=np.linspace(a,b,n+1); h=np.diff(e)/2; c=(e[1:]+e[:-1])/2
    u=(c[:,None]+h[:,None]*xg).ravel(); w=(h[:,None]*wg).ravel(); r=np.exp(u)
    m,wm=np.polynomial.legendre.leggauss(nmu); return r,w*r,m,wm
def P_field(r,m,xi,ye,source_filter=True):
    """P = (nu-1) y, minus its far value; y = grad psi (outward) ; external grad = ye z"""
    g=(msm(r/xi) if source_filter else np.ones_like(r))/r**2
    R=r[:,None]; g=g[:,None]; s=np.sqrt(1-m*m)
    yr=g+ye*m; yt=-ye*s*np.ones_like(R)   # components along r and theta
    y=np.sqrt(yr**2+yt**2); n=nu1(y); ne=nu1(ye) if ye>0 else 0.0
    return n*yr-ne*ye*m, n*yt+ne*ye*s
def GK3(r,xi):
    """radial derivatives of u(r) = -erf(r/(sqrt2 xi))/(4 pi r), response filter K once"""
    # enclosed mass form: u' = msm/(4 pi r^2); u''= -2 msm/(4pi r^3)+ rho ; rho = K(r)
    K=np.exp(-r*r/(2*xi*xi))/((2*np.pi)**1.5*xi**3); M=msm(r/xi); q=4*np.pi
    u1=M/(q*r*r); u2=-2*M/(q*r**3)+K; u3=6*M/(q*r**4)-2*K/r-K*r/xi**2
    # A(r)= u3 - 3 u2/r + 3 u1/r^2 ; B(r) = u2/r - u1/r^2 :  d_ijk u = A n n n + B (delta n sym)
    A=15*M/(q*r**4)-5*K/r-K*r/xi**2; B=-3*M/(q*r**4)+K/r
    # small-r: A ~ K0 r^3/(..), B ~ -K r/(5 xi^2)*... use series to avoid cancellation
    t=r/xi; K0=1/((2*np.pi)**1.5*xi**3); s=t<0.05
    # M/(4pi r^3)=K0(1/3 - t^2/10 + t^4/56 - t^6/432) ; K=K0(1 - t^2/2 + t^4/8 - t^6/48)
    m3=K0*(1/3-t**2/10+t**4/56-t**6/432); k_=K0*(1-t**2/2+t**4/8-t**6/48)
    Bs=K0*(t**2*(-.5+.3)+t**4*(1/8-3/56)+t**6*(-1/48+3/432))/r
    As=K0*(t**4*(15/56-5/8+1/2)+t**6*(-15/432+5/48-1/8))/r   # t^2: -1.5+2.5-1=0
    return np.where(s,As,A),np.where(s,Bs,B)
def sun(xi,ye,npd=64,nmu=96,resp=True,src=True):
    """returns (tr, Tzz) of d_i d_j Phi_extra at the origin, units a0/r_M"""
    r,wr,m,wm=grid(xi,npd,nmu); Pr,Pt=P_field(r,m,xi,ye,src)
    x=xi if resp else xi*1e-3
    A,B=GK3(r,x)
    # d_i d_j Phi(0) = - int d_ijk u(r') P_k  (odd kernel: argument is -r')
    s=np.sqrt(1-m*m); nz=m; Pz=Pr*m-Pt*s
    # d_iik P_k = (A+5B) Pr ; d_zzk P_k = A nz^2 Pr + B (Pr + 2 nz Pz)
    vol=2*np.pi*(wr*r*r)[:,None]*wm
    tr=-np.sum(vol*((A+5*B)[:,None]*Pr)); zz=-np.sum(vol*(A[:,None]*nz**2*Pr+B[:,None]*(Pr+2*nz*Pz)))
    return tr,zz
def solar(foot,ell_kau,gext,reading,a0=None,**k):
    a0=a0 or A0[foot]; rM=np.sqrt(GMS/a0); xi=ell_kau*1e3*AU/rM
    x=gext/a0; ye=newt_of_total(x) if reading=='actual' else x
    tr,zz=sun(xi,ye,**k); q2=1.5*(zz-tr/3)*a0/rM     # Q_zz = (2/3) Q2
    out={'xi':xi,'ye':ye,'Q2':abs(q2)}
    for p,(ra,line) in PLAN.items(): out[p]=tr/3*a0/rM*ra*AU/line
    out['Sat_tot']=max(abs(tr/3+c*(zz-tr/3)) for c in(1,-.5))*a0/rM*PLAN['Saturn'][0]*AU/PLAN['Saturn'][1]
    return out
def boost(x,xi,ye,npd=64,nmu=96,resp=True):
    """angular mean of extra/Newtonian pull at radius x (array): filtered phantom mass / M (rewritten after sho25.py was opened: the first
    version under-resolved the filter at x >> xi; the solar numbers do not use it)"""
    from scipy.interpolate import CubicSpline
    r,wr,m,wm=grid(xi,npd,nmu,hi=1e4/max(1,xi))
    with np.errstate(all='ignore'):
        Pr,_=P_field(r,m,xi,ye); F=r*r*0.5*(Pr@wm)      # phantom mass inside r before the response filter
    assert np.all(np.isfinite(F)); S=CubicSpline(np.log(r),F)
    x=np.atleast_1d(x).astype(float); out=np.empty_like(x)
    if not resp: return S(np.log(x))
    tr=sun(xi,ye,npd,nmu)[0]; g,w=np.polynomial.legendre.leggauss(160)
    for i,b in enumerate(x):              # W(a) = filtered shell mass inside b ; integral of F(a) (-dW/da)
        if b<0.02*xi: out[i]=tr/3*b**3; continue
        lo,hi=max(0.0,b-9*xi),b+9*xi; a=lo+(g+1)/2*(hi-lo); wa=w*(hi-lo)/2
        em=np.exp(-((a-b)/xi)**2/2); ep=np.exp(-((a+b)/xi)**2/2); c=1/(np.sqrt(2*np.pi)*xi)
        dW=c*(ep-em)+(xi/np.sqrt(2*np.pi))*((em-ep)/a**2+((a-b)*em-(a+b)*ep)/(a*xi**2))
        out[i]=np.sum(wa*S(np.log(np.clip(a,r[0],r[-1])))*(-dW))
    return out
