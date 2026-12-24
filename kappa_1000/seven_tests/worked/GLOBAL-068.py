# GLOBAL-068: isothermal cloud (speed spread s) with the vacuum's repulsion H^2 r.
# Lengths in s/H. u = pull*r/s^2, y = (H r/s)^2, N = 4 pi r^3 rho * a0 G/s^4 , A = a0/(cH)
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
K=np.sqrt(8*np.pi/3)
print("A. Weak-pull cloud WITHOUT vacuum: closed form u = 4.5/(1+x^-1.5), rho = rho0/(1+x^1.5)^3")
def f(t,z): u,N=z; return [N/(2*u), N*(3-u)]   # u^2 = G M a0/s^4
t0=np.log(1e-4); x=np.exp(t0); u0=4.5/(1+x**-1.5); N0=3*u0**2/(1+x**1.5)
S=solve_ivp(f,[t0,np.log(1e3)],[u0,N0],rtol=1e-10,atol=1e-30,dense_output=True)
for X in (1,10,100,1000):
    u,N=S.sol(np.log(X)); print(f"  x={X:5d}  u^2 stepped {u*u:8.4f}  closed form {(4.5/(1+X**-1.5))**2:8.4f}")
print("  G M a0/s^4 only rises towards 20.25 = 81/4: no greatest value at finite contrast, so no loss of balance without the vacuum.")
print("\nB. Weak-pull cloud WITH vacuum; edge where pull = repulsion (u=y)")
def run(n0,law):
    # law 'weak': g^2 = a0 gN. returns contrast, mean/edge density, y_edge, dlnM/dln n0 at fixed edge radius
    def sol(n0,yend=None):
        r0=1e-4*min(1,n0**(-1/3))
        def g(t,z):
            m,l=z; r=np.exp(t); return [3*n0*r**3*np.exp(l-m)/3, -np.sqrt(np.exp(m))+r*r]  # m=ln u^2
        ev=lambda t,z: np.exp(z[0]/2)-np.exp(2*t)
        ev.terminal=yend is None; ev.direction=-1
        r=r0; m0=np.log(n0*r**3/3)
        return solve_ivp(g,[np.log(r0),12 if yend is None else yend],[m0,0.],rtol=1e-10,atol=1e-12,events=ev)
    s=sol(n0); te=s.t[-1]; m,l=s.y[:,-1]; r=np.exp(te)
    ratio=(n0*np.exp(l))/(3*np.exp(m)/r**3)
    d=1e-4; a=sol(n0*(1+d),te).y[0,-1]; b=sol(n0*(1-d),te).y[0,-1]
    return np.exp(-l),ratio,r*r,(a-b)/(2*d)
print("  contrast   edge/mean density   y_edge   (c/s)^2=y   A=edge/mean   kappa   dlnM/dlnrho0 at fixed wall")
for n0 in 10.**np.arange(1,9.1,1):
    c,q,y,dm=run(n0,'weak'); print(f"  {c:9.3g}  {q:10.4f}  {y:9.3f}  {y:9.3f}  {q:10.4f}  {q*K:8.3f}  {dm:10.4f}")
lo,hi=2.,3.
f1=lambda l: run(10**l,'weak')[3]
l1=brentq(f1,lo,hi,xtol=1e-5); c1,q1,y1,_=run(10**l1,'weak')
from scipy.optimize import minimize_scalar
m=minimize_scalar(lambda l:-run(10**l,'weak')[2],bounds=(1.5,3.5),method='bounded',options=dict(xatol=1e-5)); c2,q2,y2,_=run(10**m.x,'weak')
print(f"  Balance is lost (speed spread held) where the last column is 0: contrast {c1:.1f}, a0/(cH) {q1:.4f}, kappa {q1*K:.3f}")
print(f"  second way, greatest (c/s)^2 at fixed mass and wall:            contrast {c2:.1f}, a0/(cH) {q2:.4f}, kappa {q2*K:.3f}")
# energy held instead (Antonov's own case): turning point of E at fixed M and wall
def en(l):
    n0=10**l; c,q,y,_=run(n0,'weak'); R=np.sqrt(y); r0=1e-4*min(1,n0**(-1/3))
    def g(t,z):
        M=np.exp(z[0]); r=np.exp(t); dM=n0*r**3*np.exp(z[1]); u=np.sqrt(M)
        return [dM/M,-u+r*r,dM*(u*np.log(r/R)-r*r/2)]
    s=solve_ivp(g,[np.log(r0),np.log(R)],[np.log(n0*r0**3/3),0,0],rtol=1e-10,atol=1e-13)
    return (1.5+s.y[2,-1]/np.exp(s.y[0,-1]))/y
gl=np.linspace(1,12,111); e=np.array([en(l) for l in gl]); k=[i for i in range(1,110) if (e[i]-e[i-1])*(e[i+1]-e[i])<0]
if not k: print("  Energy held: no turning point for contrasts up to 1e12 or so: never loses balance.")
for i in k[:3]:
    sg=1 if e[i]<e[i-1] else -1
    m=minimize_scalar(lambda l:sg*en(l),bounds=(gl[i-1],gl[i+1]),method='bounded'); c,q,y,_=run(10**m.x,'weak')
    print(f"  Energy held: turning point at contrast {c:.4g}, a0/(cH) {q:.4f}, kappa {q*K:.3f}")
print("  With edge density rho_L instead of 2 rho_L each a0/(cH) is halved.")
print("  Pull at the edge is cH = a0 x (cH/a0) > a0: never weak.")
print("\nC. Whole law g_N = g^2/(a0+g) at the edge g = cH, R = c/H:")
print("   mean density/(2 rho_L) = cH/(a0+cH) < 1; edge density/(2 rho_L) = 1. Density falls outward, so mean >= edge: only a0 = 0.")
print("   Second reading, edge density = rho_L (not 2 rho_L): mean/edge = 2/(1+A), allowed for any A in 0..1:")
for k in (0.3,0.5,0.8,2.0): A=k/K; print(f"     kappa {k}: mean/edge = {2/(1+A):.3f}")
print("\nD. Clouds stepped with the whole law, wall at R = c/H, edge density rho_L (units c=H=1)")
from scipy.optimize import fsolve
METH='RK45'
def cloud(A,s2,l0,net):
    def g(t,z):
        r=np.exp(t); gN=z[0]/r**2
        x=gN-r if net else gN
        a=abs(x)/2+np.sqrt(x*x/4+A*abs(x)); a=np.copysign(a,x)-(0 if net else r)
        return [r**3*np.exp(z[1]),-r*a/s2]
    r0=1e-4; s=solve_ivp(g,[np.log(r0),0],[np.exp(l0)*r0**3/3,l0],rtol=1e-9,atol=1e-15,method=METH)
    return s.y[0,-1],np.exp(s.y[1,-1])
def solve(F,x):
    x,info,ok,_=fsolve(lambda v:F(np.clip(v,-12,12)),x,full_output=True,xtol=1e-9)
    return x,ok==1 and max(map(abs,info['fvec']))<1e-6
def slope(A,s2,l,net):
    d=1e-3; return (np.log(cloud(A,s2,l+d,net)[0])-np.log(cloud(A,s2,l-d,net)[0]))/(2*d)
print("  vacuum's repulsion BESIDE the law (added to the law's pull): sweep of centre/edge")
x=np.log([0.9,1.0]); C=1.1; rows=[]
while C<3e5:
    l=np.log(1.5*C)
    def F(v):
        m,e=cloud(np.exp(v[0]),np.exp(v[1]),l,False); return [m*(1+np.exp(v[0]))-1,np.log(max(e,1e-300)/1.5)]
    x,ok=solve(F,x)
    if not ok: print(f"    not followed past centre/edge {C:.3g}"); break
    A,s2=np.exp(x); rows.append((C,A,np.sqrt(s2),slope(A,s2,l,False))); C*=1.25
for k,r in enumerate(rows):
    if k%4==0 or k==len(rows)-1 or (k and rows[k-1][3]*r[3]<0): print(f"    centre/edge {r[0]:10.3f}: kappa {r[1]*K:7.4f}, s/c {r[2]:.4f}, dlnM/dlnrho0 {r[3]:7.4f}")
from math import log
def crit():
    def h(lc):
        l=np.log(1.5)+lc
        def F(v):
            m,e=cloud(np.exp(v[0]),np.exp(v[1]),l,False); return [m*(1+np.exp(v[0]))-1,np.log(max(e,1e-300)/1.5)]
        v,_=solve(F,np.log([0.49,0.203])); return slope(*np.exp(v),l,False),np.exp(v[0])
    z=brentq(lambda q:h(q)[0],log(5),log(8),xtol=1e-4); return np.exp(z),h(z)[1]*K
for METH in ('RK45','LSODA'): print("    first loss of balance, solved with %s: centre/edge %.2f, kappa %.3f"%((METH,)+crit()))
METH='RK45'
L=[r for r in rows]
for p,q in zip(L,L[1:]):
    if p[3]*q[3]<0:
        t=p[3]/(p[3]-q[3]); print(f"    balance changes at centre/edge {np.exp(log(p[0])+t*log(q[0]/p[0])):.4g}, kappa {(p[1]+t*(q[1]-p[1]))*K:.3f} (between steps)")
print("  vacuum's repulsion INSIDE the law (law acts on pull minus repulsion; then mean = 2 rho_L exactly): sweep of a0")
rows=[]
for fac in (0.7,1/0.7):
    A=1.; x=np.array([np.log(0.45),np.log(1.5*40)])
    while 5e-3<A<200:
        def F(v):
            m,e=cloud(A,np.exp(v[0]),v[1],True); return [np.log(m),np.log(max(e,1e-300)/1.5)]
        x,ok=solve(F,x)
        if not ok: print(f"    not followed past kappa {A*K:.3g}"); break
        rows.append((A,np.exp(x[0]/2),np.exp(x[1])/1.5,slope(A,np.exp(x[0]),x[1],True))); A*=fac
rows=sorted(set(rows))
for r in rows[::3]: print(f"    kappa {r[0]*K:8.4f}: s/c {r[1]:.4f}, centre/edge {r[2]:8.3f}, dlnM/dlnrho0 {r[3]:7.4f}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
