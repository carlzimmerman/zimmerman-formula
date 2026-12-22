"""a_homog.py : long waves in a medium with compact clumps (own quadrature). Law's energy per volume U = 2 W_Q(X) + n e(l^2 + a^2, X),
e = Int dV [2 W_Q(|X z + g|) - 2 W_Q(X) - 2 W_Q'(X) z.g], g = the clump's filtered pull (Gaussian, length sqrt(l^2 + a^2), a = the clump's own size).
lambda along the pull for a wave k: (1/4)[U_XX + 2 C U_Xq q1 + C^2 (U_qq q1^2 + U_q q2)], q = l^2(X), C = exp(-Lc^2 k^2/2).
Zero mode when lambda(k) + 2 k^2/V(z) = 0."""
import numpy as np
from scipy.special import erf
from scipy.interpolate import RectBivariateSpline
PC=3.0856775814913673e16; G=6.6743e-11; MS=1.98892e30; A0={"canonical":9.3603e-11,"alt":1.1312e-10}; KAU=1000/206264.806
LO={"canonical":6.978*KAU,"alt":7.234*KAU}; XI={("canonical",8):1.29e4,("alt",8):1.17e4,("canonical",10):1.05e4,("alt",10):9.5e3}; H=67400/2.99792458e8/1e6
def W(y): return 0.5*(y+2)*np.sqrt(y*y+4*y)-2*np.arccosh(1+y/2)-y*y/2
def Wp(y): return np.sqrt(y*y+4*y)-y
def Wpp(y): return (y+2)/np.sqrt(y*y+4*y)-1
def W3(y): return -4/(y*y+4*y)**1.5
XC=0.12; HI=30.
def key(X,lo): b=HI**2-lo**2; e=b*np.exp(-(X/XC)**2); return lo**2+e, -2*X/XC**2*e, e*(4*X**2/XC**4-2/XC**2)
mu,wm=np.polynomial.legendre.leggauss(64); ur=np.linspace(np.log(1e-3),np.log(1e4),1201); wr=np.full(len(ur),ur[1]-ur[0]); wr[[0,-1]]/=2
def e_clump(l,X,M,foot):
    rM2=G*M*MS/A0[foot]/PC**2; r=np.exp(ur)*l; t=r/l
    m=np.where(t<0.02,np.sqrt(2/np.pi)*(t**3/3-t**5/10),erf(t/np.sqrt(2))-np.sqrt(2/np.pi)*t*np.exp(-t*t/2)); g=(rM2/r**2*m)[:,None]; c=mu[None]
    T2=X*X-2*X*g*c+g*g; T=np.sqrt(np.maximum(T2,1e-300)); d=(g*g-2*X*g*c)/(T+X)                       # T - X without loss of digits
    big=2*(W(np.maximum(T,1e-300))-W(X)+Wp(X)*g*c); lin=Wp(X)*(d+g*c); small=2*(lin+0.5*Wpp(X)*d*d+W3(X)/6*d**3)
    lin2=(g*g*(1-c*c) - 0)/ (T+X)                                                                      # d + g c = (g^2 - g c d)/(T+X)
    small=2*(Wp(X)*(g*g-(-g*c)*(-1)*(-d)*(-1))/(T+X)+0.5*Wpp(X)*d*d+W3(X)/6*d**3) if False else 2*(Wp(X)*(g*g+g*c*d)/(T+X)+0.5*Wpp(X)*d*d+W3(X)/6*d**3)
    f=np.where(np.abs(d)<3e-3*X,small,big); return 2*np.pi*np.sum(wr[:,None]*(r**3)[:,None]*f*wm[None])
def table(M,a,foot,nX=60,nl=60):
    Xs=np.geomspace(0.004,3.,nX); lo=LO[foot]; ls=np.geomspace(np.sqrt(lo**2+a*a)*0.98,np.sqrt(HI**2+a*a)*1.02,nl)
    E=np.array([[e_clump(l,X,M,foot) for l in ls] for X in Xs]); return RectBivariateSpline(np.log(Xs),np.log(ls**2),np.log(E),s=0)
class Med:
    def __init__(s,M,a,foot): s.t=table(M,a,foot); s.a2=a*a; s.lo=LO[foot]; s.foot=foot; s.M=M
    def e(s,X,q): return np.exp(s.t(np.log(X),np.log(q+s.a2),grid=False))
    def lam(s,X,rho,C=1.):
        n=rho/s.M; q,q1,q2=key(X,s.lo); h=2e-3*X; Q=q+s.a2; hq=2e-3*Q; f=s.e
        exx=(f(X+h,q)-2*f(X,q)+f(X-h,q))/h**2; eq=(f(X,q+hq)-f(X,q-hq))/(2*hq); eqq=(f(X,q+hq)-2*f(X,q)+f(X,q-hq))/hq**2; exq=(f(X+h,q+hq)-f(X+h,q-hq)-f(X-h,q+hq)+f(X-h,q-hq))/(4*h*hq)
        return 0.25*(2*Wpp(X)+n*(exx+2*C*exq*q1+C*C*(eqq*q1**2+eq*q2))), 0.25*(2*Wpp(X)+n*exx)
if __name__=="__main__":
    from scipy.optimize import brentq
    E_of=lambda z: np.sqrt(.315*(1+z)**3+9.2e-5*(1+z)**4+.685)
    # check against the lane's row: dwarf 1e9, X 0.3, half of 10/600 Msun/pc^3 in 3e5 Msun point clouds (globular clusters and stars left out here): law's own part along 0.788
    m=Med(3e5,0.,"canonical"); a,b=m.lam(0.3,0.5*10/600); print("check: dwarf 1e9, X 0.3, law's own part live/frozen %.4f (lane, with clusters and stars, 0.7884)"%(a/b))
    a,b=m.lam(0.12,0.5*10/600); print("check: X 0.12: %.4f (lane 1.0767)"%(a/b))
    for M,a in ((3e5,3.),(1e6,3.),(1e7,20.)):
        for foot in ("canonical",):
            m=Med(M,a,foot); print(f"\n[{foot}] clumps of {M:.0e} Msun, own size {a:g} pc: lambda along the pull (key live, k -> 0) at X, for density in clumps rho (Msun/pc^3)")
            Xs=np.array([0.06,0.12,0.18,0.22,0.26,0.3,0.35,0.4,0.5]); print("   rho    "+" ".join(f"X {x:5.2f}" for x in Xs)+"  | lowest; V where a 6 kpc / 10 kpc wave has a zero mode -> z (n 8), z (n 10)")
            for rho in (0.003,0.01,0.03,0.1,0.3):
                L=[float(m.lam(x,rho)[0]) for x in Xs]; o=[]
                for lam_ in (6000.,10000.):
                    k=2*np.pi/lam_; C=np.exp(-0.5*(1000*k)**2); lo_=min(float(m.lam(x,rho,C)[0]) for x in np.linspace(0.1,0.45,36))
                    if lo_<0:
                        V=2*k*k/-lo_; z=[]
                        for n in (8,10):
                            E=(V/(9*XI[foot,n]*H*H))**(1/n); z.append(brentq(lambda z: E_of(z)-E,0,1e4) if E>1 else -1)
                        o.append(f"{lam_/1000:.0f} kpc: lam {lo_:+.2f} V {V:.1e} z {z[0]:.1f}, {z[1]:.1f}")
                    else: o.append(f"{lam_/1000:.0f} kpc: positive")
                print(f"   {rho:5.3f}  "+" ".join(f"{q:+7.2f}" for q in L)+"  | "+"; ".join(o),flush=True)
