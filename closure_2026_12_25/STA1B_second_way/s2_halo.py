"""Borrowed unchanged from CCT1B_second_way/halo.py. Round halo at rest, slow limit (question 2's body). Lengths in kpc, accelerations in m/s^2, y in units of c^2.
Law used as given: push = pull, a0 E = g, g = G M_b(<r)/r^2 + a0 D, D(E) = max(D0, E/(1+E)) + eps E."""
import numpy as np
from scipy.optimize import brentq
G=6.67430e-11; c=299792458.0; MSUN=1.98847e30; KPC=3.0856775814913673e19; YR=3.15576e7
EPS=0.003; D0=0.08/1.08
FOOT={'canonical':9.3603e-11,'alt':1.1312e-10}
def Dof(E,eps=EPS): return np.maximum(D0,E/(1+E))+eps*E
def dD(E,eps=EPS): return np.where(E>0.08,1/(1+E)**2,0.0)+eps
def Einv(D,eps=EPS):
    """E for a given flux D (zero below D0)"""
    D=np.asarray(D,float)
    # E/(1+E)+eps E = D -> eps E^2 + (1+eps-D)E - D = 0
    b=1+eps-D; q=np.sqrt(b*b+4*eps*D); E=np.where(b>0,2*D/np.maximum(b+q,1e-300),(q-b)/(2*eps))
    E=np.where(D<D0+0.08*eps,(D-D0)/eps,E)
    return np.maximum(E,0.0)
def Fint(E,eps=EPS):
    """Int_0^E D dE"""
    E=np.asarray(E,float); hi=np.maximum(E,0.08)
    return D0*np.minimum(E,0.08)+(hi-np.log1p(hi))-(0.08-np.log1p(0.08))+eps*E*E/2
class Halo:
    def __init__(s,a0,Mb=1e11,rh=6.0,ratio=5.41,eps=EPS,ca=0.0):
        s.kc=1-ca/2      # slow limit with c_a: pull of the same mass is stronger by 1/(1-c_a/2); the push keeps bare G
        s.a0=a0; s.Mb=Mb; s.b=rh/(1+np.sqrt(2)); s.eps=eps; s.ratio=ratio
        s.x0=G*Mb*MSUN/KPC**2/a0          # G Mb/(a0 kpc^2)
        s.acc=a0*KPC/c**2                 # a0 * 1 kpc / c^2
        f=lambda r: s.r2D(r)-ratio*s.x0
        s.re=brentq(f,1.0,1e4*np.sqrt(Mb/1e11),xtol=1e-13,rtol=1e-14)
        s.De=ratio*s.x0/s.re**2
        s.r1=s.re*np.sqrt(s.De/(D0+0.08*eps)) if s.De>D0+0.08*eps else s.re   # stiffness turns to eps
        s.r0=s.re*np.sqrt(s.De/D0)                      # push ends
        assert s.r1>=s.re
    def xb(s,r): return s.x0/(r+s.b)**2
    def Ein(s,r):
        x=s.xb(r); A=s.kc-s.eps; B=x+1-A      # (1-ca/2) E - D(E) = x
        return (B+np.sqrt(B*B+4*A*x))/(2*A)
    def r2D(s,r): return r*r*Dof(s.Ein(r),s.eps)
    def E(s,r):
        r=np.asarray(r,float)
        return np.where(r<=s.re,s.Ein(r),Einv(s.De*(s.re/r)**2,s.eps))
    def D(s,r):
        r=np.asarray(r,float)
        return np.where(r<=s.re,Dof(s.Ein(r),s.eps),s.De*(s.re/r)**2)
    def Dp(s,r):
        r=np.asarray(r,float); E=s.E(r)
        return np.where((r<s.r1),1/(1+E)**2,0.0)+s.eps
    def rho_c(s,r):
        """4 pi G rho_c r^2 / a0 = (r^2 D)' for r<re, analytic; returns that in kpc"""
        r=np.asarray(r,float); E=s.Ein(r); x=s.xb(r); xp=-2*x/(r+s.b)
        Ep=xp/(s.kc-dD(E,s.eps))
        v=2*r*Dof(E,s.eps)+r*r*dD(E,s.eps)*Ep
        return np.where(r<s.re,v,0.0)
    def rho_b(s,r):
        """4 pi G rho_b r^2/a0 in kpc"""
        r=np.asarray(r,float); return s.x0*2*r*s.b/(r+s.b)**3
    def g(s,r):
        r=np.asarray(r,float); return s.a0*np.where(r<=s.re,s.Ein(r),(s.xb(r)+s.De*(s.re/r)**2)/s.kc)
    def grid(s,n,rmin=1e-3,nsh=None):
        """nodes: log to r_e, r_e..r1, thin shell r1..r0; all break points are nodes"""
        nsh=nsh or max(n//8,20)
        a=np.geomspace(rmin,s.re,n); a=np.concatenate([[0.0],a])
        k=max(int(n/np.log(s.re/rmin)*np.log(s.r1/s.re)*4),20)
        b=np.geomspace(s.re,s.r1,k+1)[1:]; cc=np.linspace(s.r1,s.r0,nsh+1)[1:]
        return np.concatenate([a,b,cc])
if __name__=='__main__':
    for n,a0 in FOOT.items():
        h=Halo(a0)
        print(f"\n{n}: a0={a0}  r_e={h.re:.3f} kpc  stiffness eps from {h.r1:.3f}  push ends r0={h.r0:.3f} kpc  D_e={h.De:.4f}  a0 r0/c^2={h.acc*h.r0:.3e}")
        print("  check calm mass at r_e / Mb =",h.r2D(h.re)/h.x0)
        rs=np.geomspace(1e-3,h.re,20001); print("  calm density positive everywhere inside r_e:",bool((h.rho_c(rs[:-1])>0).all()))
        num=np.gradient(h.r2D(rs),rs); print("  analytic rho_c vs numerical derivative, worst:",np.max(np.abs(num[5:-5]/h.rho_c(rs)[5:-5]-1)))
        print("  r/kpc      E        D       dD/dE    D/E    g_N/a0 - [E^2/(1+E)-eps E]")
        for r in [0.01,1,3,10,30,60,h.re*0.999,h.re*1.2,h.r1*0.9999,h.r1*1.0005]:
            E=float(h.E(r));D=float(h.D(r)); print(f"  {r:8.3f} {E:8.4f} {D:8.4f} {float(h.Dp(r)):8.4f} {D/max(E,1e-30):8.4f}  {float(h.xb(r))-(E*E/(1+E)-EPS*E) if r<h.re else float('nan'):.1e}")
