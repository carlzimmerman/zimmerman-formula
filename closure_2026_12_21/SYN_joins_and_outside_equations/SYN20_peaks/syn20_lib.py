"""SYN20: the galaxy law once per peak of the smoothed matter. E(u) from one point mass, and the extra pull of one peak.
Energy -Int ds Sum_p F D^p, F = G rho^2 s^1.5 E(u), u = G rho sqrt(s)/a0, D = det(-s Hess rho_s/rho_s). For E = u^q one mass gives the pull h(q) g_N^(1+q) in closed form;
the law's extra over g_N has a closed Mellin transform, so E is one inverse integral, no fit.
python3 -B syn20_lib.py [MUTATE] -> syn20_point.out (P1). Information only; kappa = 1/2 FITTED."""
import os,sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,*[".."]*3))
import numpy as np
from scipy.special import gamma,loggamma
from scipy.interpolate import CubicSpline
law=lambda y:(y+np.sqrt(y*y+4*y))/2
xlaw=lambda y:2*y/(y+np.sqrt(y*y+4*y))                      # the law's extra pull, no cancellation; units a0
def h(q,p):
    """pull of one mass at g_N = 1 for E = u^q; p = power of D"""
    return (2*np.pi)**(-3-1.5*q)*2**(1.5+q)*np.exp(loggamma(q+1.5))*((2+q) if p==0 else (1-q))
_W=.05; _P=-.75+1j*np.arange(-26,26.01,_W); _F=np.exp((_P+.5)*np.log(.25)+loggamma(_P)+loggamma(-.5-_P))/gamma(-.5); _lu=np.linspace(np.log(1e-16),np.log(1e9),1500); _S={}
def table(p):
    if p not in _S:
        R=_F/h(_P,p); e=np.array([(R*np.exp(_P*a)).sum().real for a in _lu])*_W/2/np.pi; assert e.min()>0; _S[p]=CubicSpline(_lu,np.log(e))
    return _S[p]
MUT=1.
def E_n(u,p):
    """E and d ln F/d ln rho = 2 + d ln E/d ln u; power laws beyond the table"""
    S=table(p); x=np.log(np.maximum(u,1e-300)); q=np.clip(x,_lu[0],_lu[-1]); k=np.where(x<_lu[0],-.5,np.where(x>_lu[-1],-1.,S(q,1))); e=np.exp(S(q)+k*(x-q))
    if MUT!=1.: w=1/(1+u); e=e*(w*MUT+1-w)                  # control: only the deep end changed
    return e,2+k
def weights(s,L):
    """d ln s times s; sizes sqrt(s) below L carry no law (a cell cut by L counts in part)"""
    d=np.log(s[1]/s[0]); return s*d*(np.clip((np.log(s)+d/2-2*np.log(L))/d,0,1) if L>0 else 1.)
def one_peak(R,z,s,rho,cR,cz,G,a0,p=1,L=0.):
    """extra pull toward the axis and toward the plane at (R,z) from the one peak at the centre of an axisymmetric body.
    rho, cR, cz: density at the peak and -s (d2 rho/dx2, d2 rho/dz2)/rho, over s (even in ln s)"""
    R=np.atleast_1d(np.asarray(R,float))[:,None]; z=np.broadcast_to(np.atleast_1d(np.asarray(z,float)),(R.shape[0],))[:,None]
    e,n=E_n(G*rho*np.sqrt(s)/a0,p); Fr=G*rho*s**1.5*e*(2*np.pi*s)**-1.5*np.exp(-(R*R+z*z)/2/s)*weights(s,L)
    if p==0: return (Fr*R/s*n).sum(1),(Fr*z/s*n).sum(1)
    a,c=np.maximum(cR,0),np.maximum(cz,0); k=a*a*c*(n-3)+(2-R*R/s)*a*c+(1-z*z/s)*a*a
    return (Fr*(R/s*k+2*R/s*a*c)).sum(1),(Fr*(z/s*k+2*z/s*a*a)).sum(1)
def round_peak(r,s,rho,c,G,a0,p=1,L=0.): return one_peak(r,0.,s,rho,c,c,G,a0,p,L)[0]
if __name__=="__main__":
    MUTATE="MUTATE" in sys.argv; MUT=2/3 if MUTATE else 1.; O=open(HERE+"/syn20_point"+("_MUTATE" if MUTATE else "")+".out","w"); BAD=0
    def ck(ok,t):
        global BAD; BAD+=not ok; t=("PASS " if ok else "FAIL ")+t; print(t); print(t,file=O)
    r=np.geomspace(1e-2,1e2,41); s=np.exp(np.arange(np.log(1e-8),np.log(1e13),.05)); o=np.ones_like(s); g=1/r**2
    for p in (1,0): x=round_peak(r,s,(2*np.pi*s)**-1.5,o,1.,1.,p); w=abs(x/xlaw(g)-1).max(); ck(w<2e-3,f"P1 power {p}: one mass gives g^2/(a0 + g) = g_N; largest error of the extra pull {w:.1e} for g_N/a0 1e-4 to 1e4; E > 0")
    for p in (1,0): e=[E_n(np.array([u]),p)[0][0] for u in (1e-6,1e-3,1.,1e3)]; t=f"     power {p}: E at u = 1e-6 1e-3 1 1e3: "+" ".join(f"{v:.5g}" for v in e); print(t); print(t,file=O)
    print("ALL PASS" if not BAD else f"{BAD} FAIL",file=O); sys.exit(BAD>0)
