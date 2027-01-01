"""ECS1 known answers and C1: even ball b = 10; flat space; with MUT the same numbers must fail."""
import sys, numpy as np
from scipy.integrate import solve_ivp, quad
import ecs1_core as E
if len(sys.argv)>1: E.MUT=sys.argv[1]
print("MUT =",E.MUT)
# flat space: d t/dR = tanh psi, dpsi/dR = -2 tanh(psi)/R  (v = 0) ; held at a point with pull C
c=1.0 if E.MUT=='curv' else 2.0
for C in (1.0,7.0):
    R0=1e-6*np.sqrt(C); f=lambda l,y:[np.exp(l)*np.tanh(y[1]),-c*np.tanh(y[1])]
    s=solve_ivp(f,(np.log(R0),np.log(1e7*np.sqrt(C))),[R0,np.arcsinh(C/R0**2)],rtol=1e-11,atol=1e-13,method='DOP853',max_step=.5)
    print("flat, C = %g: T/sqrt(C) = %.6f  (known 1.854075)"%(C,s.y[0,-1]/np.sqrt(C)))
cl=E.Cloud(None,10.0); rows=[]
for frac in np.concatenate([[0.9],np.linspace(0.8,0.02,27)]):
    dc=-cl.ts0*frac
    sol=E.from_centre(cl,dc); r=E.finish(cl,sol); rows.append((dc,r))
print("even ball b = 10, t_sing = %.5f"%cl.ts0); print("  centre's time left   out?   T        C        R_surface"); last=None
ok=[(d,r) for d,r in rows if r['ok']]; bad=[(d,r) for d,r in rows if not r['ok']]
for d,r in ok[::3]+ok[-1:]: print("  %.6f  yes  %9.4f  %.7f  %.5f"%(-d,r['T'],r['C'],r['Rb']))
if bad: print("  first that does not get out: time left %.6f (%s)"%(-bad[0][0],bad[0][1]['why']))
# close in on the last slice
lo=-bad[0][0] if bad else 0; hi=-ok[-1][0]
for _ in range(46):
    mid=.5*(lo+hi); r=E.finish(cl,E.from_centre(cl,-mid))
    if r['ok']: hi=mid; best=r; 
    else: lo=mid
print("  last slice: centre has %.9f of its time left (%.4f of t_sing); C -> %.7f (known %.7f); T reached %.2f"%(hi,hi/cl.ts0,best['C'],E.CC,best['T']))
tau_inf=hi; ds=10.0**np.arange(-2,-9,-1); Ts=[]
for q in ds:
    r=E.finish(cl,E.from_centre(cl,-(tau_inf+q))); Ts.append(r['T'])
e=np.diff(Ts)/np.log(10); print("  centre's rate falls by e in T =",np.round(e,5)," (known 1.83712)")
# radius where the last slices linger: minimum of f + C^2/R^4
C=best['C']; R=np.linspace(1.2,1.9,700001); g=1-2/R+C*C/R**4; print("  they linger at R = %.5f (known 1.5)"%R[g.argmin()])
