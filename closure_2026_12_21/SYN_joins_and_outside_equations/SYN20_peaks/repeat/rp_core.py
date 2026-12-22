"""Blind repeat, core: the function E(u) by Mellin inversion, the extra pull of an axisymmetric body (central maximum only).
Law: U = -Int ds Sum_p F(rho_s(p), s) D_p^k, F = G rho^2 s^1.5 E(u), u = G rho sqrt(s)/a0."""
import os
for _k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[_k]="1"
import numpy as np
from scipy.special import loggamma
TP=2*np.pi
def law(gN,a0): return gN/2+np.sqrt(gN*gN/4+a0*gN)
def extra(gN,a0): return a0*gN/(gN/2+np.sqrt(gN*gN/4+a0*gN))   # g-gN without cancellation
# E = u^q gives for one point mass  extra/gN = c_q (gN/a0)^q ,  c_q = (2pi)^(-3-1.5q) 2^(q+1.5) Gamma(q+1.5) B_q,
# B_q = 1-q (k=1), 2+q (k=0).  extra/gN = -1/2+sqrt(1/4+1/w): Mellin transform at p=-q is B(1-p,2p-1)/p.
_h=.04; _t=np.arange(-900,901)*_h; _sig=.75; _q=-_sig+1j*_t; _p=-_q
_lH=loggamma(1-_p)+loggamma(2*_p-1)-loggamma(_p)-np.log(_p)
_lc=(-3-1.5*_q)*np.log(TP)+(_q+1.5)*np.log(2)+loggamma(_q+1.5)
_LU=np.arange(-46,46.0001,.02)
def _table(k):
    w=np.exp(_lH-_lc)/((1-_q) if k==1 else (2+_q))*_h/TP
    ph=np.exp(1j*np.outer(_LU,_t)); f=np.exp(-_sig*_LU)
    return (ph@w).real*f,(ph@(w*_q)).real*f,(ph@(w*_q*_q)).real*f      # E, uE', (u d/du)^2 E
from scipy.interpolate import CubicHermiteSpline
_S={}
for _k in (0,1):
    e,e1,e2=_table(_k); _S[_k]=(e,CubicHermiteSpline(_LU,np.log(e),e1/e),CubicHermiteSpline(_LU,e1/e,e2/e-(e1/e)**2))
def E(u,k):
    """E and eps = dlnE/dlnu"""
    l=np.log(u); return np.exp(_S[k][1](l)),_S[k][2](l)
def coeff(s,W,r2,z2,k,G,a0):
    """W = Int rho exp(-r^2/2s) dV, r2 = <R^2>, z2 = <z^2> with that weight. Returns pieces of the pull integrand."""
    rho=W/(TP*s)**1.5; a=1-r2/(2*s); b=1-z2/s; e,eps=E(G*rho*np.sqrt(s)/a0,k)
    f=(TP*s)**-1.5*G*rho*s**1.5*e                                         # K F/rho without exp(-y^2/2s)
    on=(a>0)&(b>0)
    if k==0: return dict(f=f*on,c0=2+eps,cr=0*s,cz=0*s,a=a,b=b)
    # Phi integrand: f exp(..){ c0 - cr R^2/s - cz z^2/s }
    D=a*a*b; Da=a*b; Db=a*a
    return dict(f=f*on,c0=(2+eps)*D+2*Da+Db-3*D,cr=Da,cz=Db,a=a,b=b)
def pull(R,z,s,ls,C):
    """extra pull inward (g_R, g_z) at points R,z; s on an even grid in ln s"""
    R=np.atleast_1d(np.asarray(R,float))[:,None]; z=np.broadcast_to(np.atleast_1d(np.asarray(z,float))[:,None],R.shape)
    w=C["f"]*np.exp(-(R*R+z*z)/2/s)*s*(ls[1]-ls[0]); br=C["c0"]-C["cr"]*R*R/s-C["cz"]*z*z/s
    return (w*(R/s)*(br+2*C["cr"])).sum(1),(w*(z/s)*(br+2*C["cz"])).sum(1)
def pot(R,z,s,ls,C):
    w=C["f"]*np.exp(-(R*R+z*z)/2/s)*s*(ls[1]-ls[0]); return -(w*(C["c0"]-C["cr"]*R*R/s-C["cz"]*z*z/s)).sum()
def sgrid(rmin,rmax,h=.02,top=1e7): ls=np.arange(np.log(rmin**2/90),np.log(rmax**2*top),h); return np.exp(ls),ls
def energy(s,ls,W,r2,z2,k,G,a0):
    rho=W/(TP*s)**1.5; a=1-r2/(2*s); b=1-z2/s; e,_=E(G*rho*np.sqrt(s)/a0,k); return -(G*rho**2*s**1.5*e*(a*a*b if k else 1)*((a>0)&(b>0))*s).sum()*(ls[1]-ls[0])
