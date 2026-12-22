"""Independent check of MGE1 (own derivation, SI). python3 audit.py ; writes audit.out"""
import numpy as np, math, os
from scipy.optimize import brentq
from scipy.integrate import solve_ivp, quad
L=[]
def P(s): print(s,flush=True); L.append(s)
G=6.6743e-11; c=299792458.; yr=3.15576e7; kpc=3.0856776e19; Ms=1.98841e30
P("1. Numbers, SI")
for n,a,cg in (("canonical",9.3603e-11,1.8721e-10),("alt",1.1312e-10,2.2624e-10)):
    r=(cg/c)**2/G; w=math.sqrt(4*math.pi*G*r); t=1/w
    P(f" {n}: rho {r:.3e} kg/m3; time {t/yr/1e9:.2f} Gyr; s for 1/2 {a/w/c:.4f} c; kappa at c/sqrt3 {c/3**.5*w/cg:.3f}; 50 Myr: x{(t/(5e7*yr))**2:.0f}, {1/(4*math.pi*G*(5e7*yr)**2)/Ms*(kpc/1e3)**3:.5f} Msun/pc3, {a*5e7*yr/1e3:.0f} km/s")
    P(f"   upper bound on the share of the needed answer reached, (t/T)^2/2: 1 Gyr {50*(1e9*yr/t)**2:.2f} per cent, 13.8 Gyr {50*(13.8e9*yr/t)**2:.0f} per cent; full answer needs {2**.5*t/yr/1e9:.1f} Gyr or more")
P("2. Shape from the partition function (quadrature), kT=m=a0=1, L=1")
for x in (.01,.3,3,30):
    Z=lambda q: quad(lambda z: math.exp(-(1+q)*z),0,60/(1+q))[0]
    h=1e-4; F=lambda q: -math.log(Z(q))-q      # free energy counted from the undisturbed mean height
    mu=1+(F(x+h)-F(x-h))/(2*h)/x; P(f" x {x}: mu {mu:.5f}, x/(1+x) {x/(1+x):.5f}")
P(" without the count from the undisturbed height, mu x = b becomes x^2/(1+x) + 1 = b: no solution with x > 0 for b < 1 (Newton pull below a0)")
P(" held evenly in 3D by f r: shift 4x/(1-x^2) (units kT/f), none exists at x >= 1; two-sided line: 2x/(1-x^2)")
P(" no heat bath (fixed entropy, 3 speeds): height ~ (1+x)^(-3/5), edge at L = 5/3; mu against x/(1+x):")
for x in (.1,1,10): P(f"  x {x}: {1-5/3*(1-(1+x)**-.6)/x:.4f} against {x/(1+x):.4f}")
P("3. Edge: 1-L that moves the total pull by 10 per cent near x = 0.01")
b=.01**2/1.01; sol=lambda q: brentq(lambda x:x*(1-q/(1+x))-b,max(q-1,0)+1e-12,1)
for q in (.999,1.001,.998,1.002): P(f" L {q}: pull {sol(q)/.01:.4f} of the law's (Newton pull held fixed); coefficient mu at fixed x {(1-q/1.01)/(1-1/1.01):.3f}")
for tgt in (.9,1.1): P(f" pull {tgt}: L = {brentq(lambda q: sol(q)-.01*tgt,.99,1.0095):.5f}")
P(f" L = 1.01 and no matter: least-energy field x = L-1 = {minx if (minx:=min(np.linspace(0,.05,50001),key=lambda x:x*x-2.02*(x-math.log1p(x)))) else 0:.4f}: the leaning stops there, no runaway in this model")
P("4. Halo: scale s sqrt(4 pi G rho) and pull over scale")
f=lambda t,y:[y[1],math.exp(-y[0])-2*y[1]/t]
S=solve_ivp(f,(1e-4,1e4),[1e-8/6,1e-4/3],rtol=1e-9,atol=1e-12,dense_output=True)
for t in (.1,.3,1,3,10,100,1000): y=S.sol(t); P(f" cored isothermal, r/r0 {t}: scale {math.exp(-y[0]/2):.4f}, pull/scale {y[1]*math.exp(y[0]/2):.3f}")
m=lambda x: math.log1p(x)-x/(1+x)
def nfw(x):
    p=quad(lambda u: m(math.exp(u))/(math.exp(u)*(1+math.exp(u))**2)/math.exp(u),math.log(x),math.log(1e5),limit=300)[0]   # rho s^2 in 4 pi G rho_s^2 rs^2
    return math.sqrt(p), m(x)/x**2/math.sqrt(p)
for x in (.01,.03,.1,.3,1,3,10): P(f" cusped (NFW, even speeds in all directions), r/rs {x}: scale {nfw(x)[0]:.4f}, pull/scale {nfw(x)[1]:.3f}")
P("5. Settling, pieces with inertia, floor, friction gam (units s=a0=1, so T=1); same random numbers with and without pull")
def run(gam,x,selfg,T=60,dt=.02,N=100000):
    r=np.random.default_rng(3); z=r.exponential(size=N); v=r.normal(size=N); Z=z.copy(); V=v.copy(); b=x*x/(1+x); g=b if selfg else x; H=[]; e=math.exp(-gam*dt); q=math.sqrt(1-e*e)
    for k in range(int(T/dt)):
        n=r.normal(size=N)
        for A,B,a in ((z,v,1.),(Z,V,1.+g)):
            B-=a*dt/2; A+=B*dt; i=A<0; A[i]*=-1; B[i]*=-1; B-=a*dt/2; B*=e; B+=q*n
        d=z.mean()-Z.mean(); H.append(d)
        if selfg: g=b+d
    H=np.array(H); end=x/(1+x); i=np.argmax(H>=.632*end); return ((i+1)*dt if H.max()>=.632*end else float('nan')),H[int(1/dt)-1]/end
for gam in (.1,.5,1,2,5): t,h=run(gam,.1,False); P(f" fixed total pull x .1, gam {gam}: 63 per cent of the answer at {t:.2f} T; at 1 T {100*h:.0f} per cent")
for x in (.1,.3,1): t,h=run(1.,x,True); P(f" its own weight included, final x {x}, gam 1: 63 per cent at {t:.1f} T; slow-down 1/(1-1/(1+x)^2) = {1/(1-1/(1+x)**2):.1f}; at 1 T {100*h:.0f} per cent")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"audit.out"),"w").write("\n".join(L)+"\n")
