"""ECS1 C7: where shells of cold matter cross the density is infinite on a sheet. Does an even slice, and the clock's rate on it, notice?
Cloud whose outer part was set going so that shell r_f is caught up: take ts(r) with a dip. Slice: dd/dl, dpsi/dl stay finite where R_l = 0.
Rate: N_s = F, F_s = -2 (R_s/R) F + N (K_ij K^ij + 4 pi rho cosh 2 psi); with ds = R_l dl/cosh(psi) the density term is N (m_l/R^2) cosh(2 psi)/cosh(psi) dl: finite."""
import numpy as np
from scipy.integrate import solve_ivp
from ecs1_core import *
class Fold(Cloud):
    def __init__(s,b,amp): s.n=2; s.b=float(b); s.even=False; s.core=None; s.q0=2.5; s.ts0=(2/3)*s.b**1.5/S2/np.sqrt(s.q0); s.amp=amp
    def shell(s,l):
        m,mlp,dts,tsl=Cloud.shell(s,l); x=np.exp(l)/s.b; g=np.exp(-((x-.6)/.08)**2); return m,mlp,dts-s.amp*s.ts0*g,tsl+s.amp*s.ts0*g*2*(x-.6)/.08**2*x
def minRl(cl,dc):
    s=from_centre(cl,dc,dense=True); l=np.linspace(np.log(cl.b*.2),np.log(cl.b),4001); d=s.sol(l)[0]; g=np.array([cl.geo(a,q)[7] for a,q in zip(l,d)]); return s,l,g
from scipy.optimize import brentq
cl=Fold(60,.18); f=lambda dc:minRl(cl,dc)[2].min()
a,b=-.9*cl.ts0,-.3*cl.ts0; print("smallest dR/dl along the slice at the two ends of the search: %.3f, %.3f"%(f(a),f(b))); dc=brentq(f,a,b,xtol=1e-10); s,l,g=minRl(cl,dc); i=g.argmin()
print("first fold touched by the slice whose centre has %.4f of its time left; at r/b = %.4f, dR/dl = %.1e"%(-dc/cl.ts0,np.exp(l[i])/cl.b,g[i]))
def rate(ll,y):
    N,F=y; d,ps=s.sol(ll); m,mlp,dts,tsl,D,R,v,Rl=cl.geo(ll,d); k=(-v*np.cosh(ps)+np.sinh(ps))/R; c=np.cosh(ps); Rs=c-v*np.sinh(ps)
    return [F*Rl/c,(-2*Rs/R*F+6*k*k*N)*Rl/c+N*m*mlp/R**2*np.cosh(2*ps)/c]
q=solve_ivp(rate,(l[0]-6,l[-1]),[1,0],rtol=1e-11,atol=1e-14,dense_output=True,max_step=.01); g0=cl.geo(l[i],s.sol(l[i])[0]); print("density there against its mean: %.1e"%(g0[0]*g0[1]/(3*g0[0])*g0[5]/max(abs(g0[7]),1e-300)))
for h in (1e-2,1e-3,1e-4,1e-5):
    A,B=q.sol(l[i]-h),q.sol(l[i]+h); print("   across the fold, from -%g to +%g in ln r: rate N changes by %.2e of itself, its slope by %.2e of itself"%(h,h,B[0]/A[0]-1,B[1]/A[1]-1))
