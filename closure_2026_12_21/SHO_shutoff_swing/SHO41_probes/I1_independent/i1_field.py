"""I1: Newton's pull in the plane of a thickened disc by Hankel transform (Bessel functions), own code.
surface density Sigma(r) [Msun/pc^2 -> Msun/kpc^2], vertical profile exp(-|z|/h) -> factor 1/(1+k h) in the plane."""
import numpy as np
from scipy.special import j0,j1
G=4.30091e-6
def hankel(r,Sig,R,h,nk=1600,rb=None,fvert='exp'):
    """r fine grid (kpc), Sig Msun/kpc^2; returns inward pull in (km/s)^2/kpc at R"""
    rd=rb; k=np.geomspace(1e-3/rd,60/rd,nk); lk=np.log(k)
    w=np.gradient(r)
    S=(j0(np.outer(k,r))*(r*Sig*w)).sum(1)
    F=1/(1+k*h) if fvert=='exp' else 1/(1+k*h*1.0)
    return 2*np.pi*G*np.trapz(S*F*k*k*j1(np.outer(R,k)),lk,axis=1)
def light(g,nr=900,rmax=14):
    """fine radial grid with the light, colour; exponential continuation outside, flat inside"""
    rd=g['rd']; r=(np.arange(nr)+.5)*rmax*rd/nr
    I=np.exp(np.interp(r,g['r'],np.log(g['I'])))
    out=r>g['r'][-1]; m=g['r']>0.6*g['r'][-1]; s=np.polyfit(g['r'][m],np.log(g['I'][m]),1)[0]
    I[out]=g['I'][-1]*np.exp(min(s,-.3/rd)*(r[out]-g['r'][-1]))
    c=np.interp(r,g['r'],g['m_g']-g['m_r'])
    return r,I,c
