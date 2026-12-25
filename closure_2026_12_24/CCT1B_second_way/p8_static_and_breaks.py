"""Question 5 (static law with c_a) and attempts to break the action with the new term."""
import sympy as sp
from modes import *
from p3_least import least_lam
import p4_growth as P4
print("STATIC LAW. round static action x 4G: 2N(A+1/A)+4rN'/A + c_a r^2 N'^2/(N A) + matter; weak field N=1+Phi, A=1+Psi")
r,ca,q=sp.symbols('r c_a q',positive=True); Ph,Ps=sp.Function('Phi')(r),sp.Function('Psi')(r); M=sp.Function('M')(r)
N,A=1+q*Ph,1+q*Ps
L=2*N*(A+1/A)+4*r*sp.diff(N,r)/A+ca*r**2*sp.diff(N,r)**2/(N*A)
L2=sp.expand(sp.series(L,q,0,3).removeO().coeff(q,2))-4*Ph*sp.diff(M,r)       # M = G m(<r), all weight
eA=sp.simplify(sp.diff(L2,Ps)); eN=sp.simplify(sp.diff(L2,Ph)-sp.diff(sp.diff(L2,sp.diff(Ph,r)),r))
Psi=sp.solve(eA,Ps)[0]; g=sp.Function('g')(r)
e=sp.simplify(eN.subs(Ps,Psi).doit()); W=sp.Function('W')(r)   # W = r^2 Phi'
e2=sp.simplify(e.subs(sp.diff(Ph,r),W/r**2).doit()); print("   space equation: Psi =",Psi,";  time equation:",sp.factor(sp.expand(e2)),"= 0  ->  r^2 Phi' (1-c_a/2) = G m(<r)")
print("   push keeps bare G, so with G_N = G/(1-c_a/2):  g_N = g - a0 D(g/a0)/(1-c_a/2) = g^2/(a0+g) - eps g - [c_a/(2-c_a)] a0 D")
for foot,a0 in FOOT.items():
    print(f"   {foot}: change of g_N / g_N at c_a = 1e-9, 1e-3, 1e-2 :", end=' ')
    for E in (0.177,1.0,20.0):
        D=float(Dof(E)); gn=E-D; print(f" g={E}a0: "+", ".join(f"{-c_/(2-c_)*D/gn:.2e}" for c_ in (1e-9,1e-3,1e-2)),end=';')
    print()
print("   same as eps -> eps + c_a/2 at small g; it equals eps's own effect at c_a = 2 eps/(1+eps) ~ 0.006")
print("\nOTHER BODIES, least c_a (l=0) and least lam (l=0)")
for foot,a0 in FOOT.items():
    base=None
    for Mb,rh,ratio,eps,t in ((1e11,6,5.41,EPS,'the halo asked for'),(1e9,0.6,5.41,EPS,'same shape, 1e9'),(1e13,60,5.41,EPS,'same shape, 1e13'),(1e14,6*10**1.5,5.41,EPS,'same shape, 1e14'),(1e14,600,5.41,EPS,'1e14, half-mass radius 600 kpc'),(1e15,900,5.41,EPS,'1e15, half-mass radius 900 kpc'),
                      (1e11,1,5.41,EPS,'half-mass radius 1 kpc'),(1e11,30,5.41,EPS,'half-mass radius 30 kpc'),(1e11,6,2.0,EPS,'calm mass 2 Mb'),(1e11,6,10.,EPS,'calm mass 10 Mb'),
                      (1e11,6,5.41,1e-3,'eps=1e-3'),(1e11,6,5.41,1e-4,'eps=1e-4'),(1e11,6,5.41,1e-6,'eps=1e-6'),(1e11,6,5.41,1e-2,'eps=1e-2')):
        import halo as HH
        D0k=HH.D0
        old=HH.Dof.__defaults__,HH.dD.__defaults__
        h=Halo(a0,Mb,rh,ratio,eps); sc=np.sqrt(Mb/1e11)
        c0=least_ca_nodes(h,0,400,rmin=1e-3*sc)[0][0]
        l0=least_lam(h,0,300)[0] if sc<=100 else float('nan')
        print(f"   {foot:9s} {t:32s} Mb={Mb:.0e}: r0={h.r0:9.1f} kpc  least c_a {c0:.3e}  least lam {l0:.3e}")
print("   -> both grow like Mb for the same shape; c_a = 1e-9 covers bodies up to about Mb = 2.6e14 (canonical), 2.2e14 (alt) Msun of ordinary matter of that shape")
print("\nWHERE E IS LARGE: calm charge at rest down to the surface of a star or remnant (D = 1 + eps E, D' = eps).")
print("   (r^2 G')' + mu G/r^2 = 0 outside R gives least c_a = (8/pi^2) eps (GM/Rc^2)^2 for flux and calm charge outside R only:")
for t,ph in (('Sun',2.12e-6),('white dwarf',2.5e-4),('neutron star',0.2)):
    print(f"      {t:13s} GM/Rc^2={ph:.2e}: least c_a ~ {8/np.pi**2*EPS*ph**2:.2e}")
print(f"      c_a = 1e-9 is enough up to GM/Rc^2 ~ {np.sqrt(1e-9*np.pi**2/8/EPS):.1e}. (weak-field formula; asks for calm mass 0.003 of the star's around it, which nothing here shows to exist)")
# numerical check of that formula with the general program: a point-like body, inner wall
def wall(R,Rm,n=1500):
    r=np.geomspace(R,Rm,n+1); m=np.sqrt(r[1:]*r[:-1]); d=np.diff(r)     # G on nodes, G(R)=0 : max Int G^2/r^2 / Int r^2 G'^2
    K=np.zeros((n+1,n+1)); W=K.copy(); i=np.arange(n)
    for a,sa in ((0,-1),(1,1)):
        for b,sb in ((0,-1),(1,1)):
            np.add.at(K,(i+a,i+b),r[1:]*r[:-1]/d*sa*sb); np.add.at(W,(i+a,i+b),(1/r[:-1]-1/r[1:])*(1/3 if a==b else 1/6))
    return sl.eigh(W[1:,1:],K[1:,1:],eigvals_only=True)[-1]
print(f"      number 4/pi^2 = {4/np.pi**2:.5f} against program {wall(1.,1e6):.5f}")
print("\nTINY lam, c_a = 1e-9, real halo, everything moves (l=0). V is positive, T has negative directions below the least lam; each is a growing ripple.")
print("   negative directions of V + Gam^2 T jump by one where Gam passes a growth rate:")
for foot,a0 in FOOT.items():
    h=Halo(a0)
    for lam in (1e-13,3.2e-14 if foot=='canonical' else 3.8e-14,2e-14,1e-14,1e-15):
        P4.LAM=lam; C=P4.Count(h,1e-9,1.,240,80); n0,n1=C(1e-11),C(1e-1); g=None
        if n1>0:
            lo,hi=1e-11,1e-1          # slowest rate: first jump away from n0
            for _ in range(24):
                m=np.sqrt(lo*hi)
                if C(m)==n0: lo=m
                else: hi=m
            g=hi
        print(f"   {foot:9s} lam={lam:.1e}: at Gam -> 0: {n0}, at 0.1/yr: {n1}; slowest growth {'none' if g is None else f'{g:.2e}/yr'}")
print("\nLARGE c_a: khronometric gravity itself asks 0 < c_a < 2 (w^2 changes sign at 2). Slow ripples with the background re-solved: p5_slow.out, c_a 0.5 and 1.5: nothing grows.")
print("   speed of the extra wave: sqrt(lam(2-c_a)/(c_a(2+3lam))) c =",[f"c_a={x:.0e}: {np.sqrt(1e-3*(2-x)/(x*2.003)):.3g} c" for x in (1e-9,1e-6,1e-4,1e-3,1e-2)],"; slower than light once c_a > lam: then fast matter radiates it")
