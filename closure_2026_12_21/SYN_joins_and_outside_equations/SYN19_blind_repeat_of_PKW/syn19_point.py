"""SYN19: blind repeat for lane PKW (closure_2026_12_22/PKW_peaked_windows; only section 1 of its rules was read). The function e(u) from one point mass, m = 3 and 4.
Extra energy -2 pi G Int ds d3x q^2 e(u) w(c), q = rho_s, u = G q sqrt(s)/a0, c = -s Lap q/(3 q), w = max(c,0)^m. Varying q and Lap q:
   Phi = -2 pi G Int ds S_s[A + Lap B],  A = q w ((2 - m) e + u e'),  B = -(s/3) q e m c^(m-1),  S_s = Gaussian smoothing of variance s.
Linear in e: for e = u^p one mass gives the extra pull h(p) g_N^(1+p). The law's extra over g_N is f(y) = sqrt(1/4 + 1/y) - 1/2, y = g_N/a0, with a closed
Mellin transform for -1 < Re p < -1/2. So e is one inverse integral, no fit.
-> syn19_point.out, e_m3.npz, e_m4.npz. Information only; kappa = 1/2 FITTED."""
import os,sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__))
import numpy as np
from scipy.special import gamma,loggamma
from scipy.interpolate import CubicSpline
Q0=(2*np.pi)**-1.5
f=lambda y:1/y/(np.sqrt(.25+1/y)+.5)                    # = sqrt(1/4 + 1/y) - 1/2 without cancellation
gx,gw=np.polynomial.legendre.leggauss(80); XI=np.sqrt(3)*(gx+1)/2; WI=np.sqrt(3)/2*gw       # w = 0 beyond xi^2 = r^2/s = 3
lx=np.linspace(np.log(1e-5),np.log(14.),1200); X=np.exp(lx); V=4*np.pi*XI**2*WI

def slope_kernels():
    """d/dx of the mean over angles of the unit Gaussian G(x - xi), and of its Laplacian (|x - xi|^2 - 3) G"""
    x=X[:,None]; t=x*XI; N=x*x+XI*XI; small=t<3e-2; tt=np.maximum(t,1e-30); e=np.exp(-(x-XI)**2/2); e0=np.exp(-N/2); sh=e*(1-np.exp(-2*t))/2; ch=e*(1+np.exp(-2*t))/2
    j0=np.where(small,e0*(1+t*t/6),sh/tt); j1=np.where(small,e0*(t/3+t**3/30),ch/tt-sh/tt**2); j2=np.where(small,e0*(1/3+t*t/10),j0-2*j1/tt); j3=np.where(small,e0*(t/5+t**3/42),ch/tt-3*j2/tt)       # means of mu^n
    return Q0*(-x*j0+XI*j1), Q0*(x*(5-N)*j0+(2*t*x-XI*(5-N))*j1-2*t*XI*j2)
KD,KL=slope_kernels()

def h(p,m):
    c=1-XI**2/3; Qp=np.exp((1+p)*np.log(Q0*np.exp(-XI**2/2))); a=Qp*(2-m+p)*c**m; b=-Qp*m*c**(m-1)/3
    g=np.exp((2*p+2)*lx)*(KD@(V*a)+KL@(V*b)); return -4*np.pi*(g.sum()-(g[0]+g[-1])/2)*(lx[1]-lx[0])

if __name__=="__main__":
    O=open(HERE+"/syn19_point.out","w"); BAD=0
    def say(s): print(s,flush=True); print(s,file=O,flush=True)
    def ck(ok,s):
        global BAD; BAD+=not ok; say(("PASS " if ok else "FAIL ")+s)
    F=lambda p:np.exp((p+.5)*np.log(.25)+loggamma(p)+loggamma(-.5-p))/gamma(-.5); dw=.05; P=-.75+1j*np.arange(-26,26.01,dw); FP=np.array([F(q) for q in P])
    ck(max(abs((FP*yy**P).sum().real*dw/2/np.pi/f(yy)-1) for yy in np.geomspace(1e-5,1e5,60))<1e-6,"the transform gives f(y) back")
    lu=np.linspace(np.log(1e-9),np.log(1e5),1400)
    for m in (3,4):
        R=FP/np.array([h(q,m) for q in P]); E=np.array([(R*np.exp(P*a)).sum().real for a in lu])*dw/2/np.pi; tail=abs(R[[0,-1]]).max()/abs(R).max(); a,b=1/h(-.5,m),1/h(-1.,m)
        ck(E.min()>0 and abs(E[0]*np.exp(lu[0]/2)/a-1)<2e-2 and abs(E[-1]*np.exp(lu[-1])/b-1)<2e-2,f"m = {m}: e > 0 everywhere; {a:.4f}/sqrt(u) at small u, {b:.4f}/u at large u; what is left at the end of the integral {tail:.0e}")
        S=CubicSpline(lu,np.log(E)); c=1-XI**2/3; Q=Q0*np.exp(-XI**2/2); w=0; lz=np.linspace(-2*np.log(12.),2*np.log(1e4),700)
        for r in np.geomspace(.03,100,9):                # windows from r/12 to 10^4 r; M = G = a0 = 1; summed again with e itself
            tot=0
            for z in lz+2*np.log(r):
                s=np.exp(z); x=r/np.sqrt(s)
                if not 2e-5<x<12: continue
                u=np.log(Q/s); ee=np.exp(S(u)); q=Q*s**-1.5; A=q*c**m*((2-m)*ee+ee*S(u,1)); B=-s/3*q*ee*m*c**(m-1); i=(np.log(x)-lx[0])/(lx[1]-lx[0]); j=min(int(i),len(lx)-2); t=i-j
                tot-=2*np.pi*s*(((1-t)*KD[j]+t*KD[j+1])@(V*A)+((1-t)*KL[j]+t*KL[j+1])@(V*B)/s)/np.sqrt(s)*(lz[1]-lz[0])
            w=max(w,abs(tot/(f(1/r**2)/r**2)-1))
        ck(w<3e-3,f"m = {m}: summed again in real space, one mass gives g^2/(a0 + g) = g_N; largest error of the extra pull {w:.1e} (g_N/a0 1e-4 to 1e3)")
        np.savez(f"{HERE}/e_m{m}.npz",lu=lu,le=np.log(E)); say(f"     m = {m}: e at u = 1e-6 1e-4 1e-2 1 100: "+" ".join(f"{np.exp(S(np.log(q))):.5g}" for q in (1e-6,1e-4,1e-2,1,100)))
    say("ALL PASS" if not BAD else f"{BAD} FAIL")
