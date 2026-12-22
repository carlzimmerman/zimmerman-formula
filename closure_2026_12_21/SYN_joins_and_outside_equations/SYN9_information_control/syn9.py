"""SYN9 checks. Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled.  python3 syn9.py > syn9.out ; SYN9_MUTATE=1 freezes the book (no diffusion, no refill) and must exit 1."""
import os, math, sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve_banded
MUT=os.environ.get("SYN9_MUTATE")=="1"; bad=[]
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,"..","..",".."))
def ck(n,ok,s): print(("  ok   " if ok else "  FAIL ")+n+": "+s); bad.append(n) if not ok else None
A0={"canonical":9.3603e-11,"alt":1.1312e-10}
slope=lambda f,x: math.log(f(x*1.001)/f(x/1.001))/math.log(1.001**2)
print("A. Which side is the root on? local exponent d ln g / d ln g_N at source 1e-6 and 1e6 (units of each law's own scale); the law needs 1/2 then 1")
law=lambda x: x/2+math.sqrt(x*x/4+x)
book=lambda x: brentq(lambda g: g+math.expm1(-g)-x,1e-12,x+2+2*math.sqrt(2*x),xtol=1e-18,rtol=1e-13) if x>1e-4 else math.sqrt(2*x)*(1+math.sqrt(2*x)/6)
R={"law":law,"I1 fresh book, swept once":book,
 "I1 published crossover F(eta)":lambda x: x/math.pi if x<1e-3 else (math.sqrt(2*x) if x>1e3 else x),
 "I3 integral feedback":lambda x:1.0,"I4 leaky log loop, gain 1":lambda x:math.sqrt(x),"I4 leaky linear loop, gain 1":lambda x:x/2,
 "I6 dark light + photon noise":lambda x:2*(math.sqrt(x+1)-1) if x>1e-3 else x,"I6 Weber-Fechner":lambda x:math.log1p(x),
 "I8 Anscombe with read noise":lambda x:2*(math.sqrt(x+1)-1) if x>1e-3 else x,"I9 dithered threshold":lambda x:math.erf(x),
 "I12 returns to origin (n steps)":lambda x:math.sqrt(1+x)-1 if x>1e-3 else x/2}
S={}
for n,f in R.items(): S[n]=(slope(f,1e-6),slope(f,1e6) if n!="I9 dithered threshold" else 0.0); print(f"  {n:36s} weak {S[n][0]:.3f}  strong {S[n][1]:.3f}")
ck("A1 law",abs(S["law"][0]-.5)<.01 and abs(S["law"][1]-1)<.01,"1/2 then 1")
print("B. The fresh book: rho(u) = 1 - exp(-u/xi), g_N = g - xi (1 - exp(-g/xi)); weak g_N = g^2/(2 xi), so a0 = 2 xi; strong g = g_N + a0/2")
ck("B1",abs(book(1e4)-1e4-1)<1e-6 and abs(book(1e-6)**2/2e-6-1)<2e-3,f"strong excess {book(1e4)-1e4:.6f} xi; weak g^2/(2 xi g_N) {book(1e-6)**2/2e-6:.4f}")
xs=np.logspace(-4,4,801); d=np.array([math.log10(law(x)) for x in xs]); b=np.array([math.log10(book(2*x)/2) for x in xs])
print(f"  against the law at the same a0: largest gap {np.abs(b-d).max():.3f} dex at g_N/a0 = {xs[np.abs(b-d).argmax()]:.2f}")
P=[l.split() for l in open(os.path.join(ROOT,"sol61_push/cold_production_2026_10_11/empirical_2026_10_12/RAR.mrt")) if l.startswith("-")]
P=np.array([[float(v) for v in p[:4]] for p in P if len(p)==4]); gb=10**P[:,0]; go=P[:,2]
def rms(kind,a): 
    y=gb/a; g=np.array([law(v) if kind=="law" else book(2*v)/2 for v in y])*a; r=go-np.log10(g); return r.std(),r.mean()
la=np.linspace(-10.3,-9.6,71)
for k in ("law","book"):
    t=[rms(k,10**l)[0]**2+rms(k,10**l)[1]**2 for l in la]; i=int(np.argmin(t)); print(f"  published SPARC points ({len(gb)}): {k:4s} best a0 {10**la[i]:.3e}, rms {math.sqrt(t[i]):.4f} dex; at canonical {math.hypot(*rms(k,A0['canonical'])):.4f}, alt {math.hypot(*rms(k,A0['alt'])):.4f}")
for f,a in A0.items(): print(f"  Earth's orbit, {f}: leftover pull a0/2 = {a/2:.2e} m/s^2 = {a/2/3.66e-14:.0f} times the record's bound 3.66e-14")
print("C. The same book left alone with a static source. D = nu = rho_inf = 1, xi = 1. Q swept in at t = 0.")
Dif=0.0 if MUT else 1.0; nu=0.0 if MUT else 1.0
def run(Q,recentre,T=4.0,h=0.01,X=15.0):
    y=np.arange(-X,X+h/2,h); s=lambda p:np.clip((p-y)/h,-1,1)
    phi=np.sign(-y)*(-np.expm1(-np.abs(y))); p0=book(Q); 
    c=np.where(y>0)[0]; rem=np.minimum(np.clip(Q/h-np.concatenate([[0],np.cumsum(-phi[c])[:-1]]),0,None),-phi[c]); phi[c]+=rem  # remove exactly Q from the grid
    dt=0.001; n=len(y); r=Dif*dt/h**2; ab=np.zeros((3,n)); ab[1]=1+2*r+nu*dt; ab[0,1:]=-r; ab[2,:-1]=-r; ab[1,0]=ab[1,-1]=1+nu*dt; ab[0,1]=ab[2,-2]=0
    out={}; p=p0; t=0
    def zero(f): # middle of the crossing or of the emptied stretch
        i=np.where(f>1e-9)[0]; j=np.where(f<-1e-9)[0]
        if MUT: return y[j[0]]-h/2
        a=i[-1]; c=j[0]; return y[a]+(y[c]-y[a])*f[a]/(f[a]-f[c])
    while t<T-1e-9:
        rhs=phi+nu*dt*s(p if recentre else 0.0); phi=solve_banded((1,1),ab,rhs); p=zero(phi); t+=dt
        for tt in (0.1,1.0,4.0):
            if abs(t-tt)<dt/2: out[tt]=p
    return p0,out
for rc,nm in ((True,"book re-centres on the present field"),(False,"book pinned at zero field")):
    qs=(0.005,0.01,0.02,0.08,0.3,1.0,3.0); o=[run(q,rc) for q in qs]; print("  "+nm)
    e0=math.log(o[2][0]/o[0][0])/math.log(4); print(f"    just swept: g = {[round(v[0],4) for v in o]}, exponent of the first three {e0:.3f}")
    for tt in (0.1,1.0,4.0):
        v=[x[1][tt] for x in o]; e=math.log(abs(v[2]/v[0]))/math.log(4); print(f"    after {tt:4} refill times: g = {[float('%.3g'%k) for k in v]}, g/g_N = {[float('%.3g'%(k/q)) for k,q in zip(v,qs)]}, exponent of the first three {e:.3f}")
        if tt==4.0 and rc: ck("C1 an old static source gives a pull close to g_N, no root",abs(e-1)<.05 and all(.75<k/q<1.05 for k,q in zip(v,qs)),f"weak exponent {e:.3f}, g/g_N from {min(k/q for k,q in zip(v,qs)):.2f} to {max(k/q for k,q in zip(v,qs)):.2f}; a root would give {book(qs[0])/qs[0]:.0f} at the weakest")
        if tt==4.0 and not rc: ck("C2 pinned book: field dies",v[2]<0.1*o[2][0],f"g(4)/g(0) = {v[2]/o[2][0]:.3f}")
print("  closed form, small Q, re-centring book: Laplace transform of g is Q/(2(sqrt(1+s)-1)), residue Q at s = 0, so g -> g_N as Q -> 0 with G unchanged")
print("  life of the root at field g is (g/xi)^2 = (2 g/a0)^2 of the time 1/nu that made the book. If the book was ready by z = 2.5 (2.6 Gyr):")
for g in (0.3,0.1,0.05): print(f"    g = {g} a0: {(2*g)**2*2.6:.3f} Gyr")
print("D. Three-component field. No isotropic odd scalar exists, so the two sides of the price become a vector imbalance phi_i: phi''+2phi'/u-2phi/u^2 = phi-1")
h=0.005; u=np.arange(1,8001)*h; n=len(u); ab=np.zeros((3,n)); ab[1]=-2/h**2-2/u**2-1; ab[0,1:]=(1/h**2+1/(u*h))[:-1]; ab[2,:-1]=(1/h**2-1/(u*h))[1:]; rhs=-np.ones(n); rhs[-1]-=(1/h**2+1/(u[-1]*h))*(1-2/u[-1]**2)
f=solve_banded((1,1),ab,rhs); I=np.cumsum(f)*h; ck("D1 linear at zero field",abs(math.log(f[19]/f[9])/math.log(2)-1)<.05,f"exponent {math.log(f[19]/f[9])/math.log(2):.3f}, slope {f[9]/u[9]:.4f}, so a0 = {2/(f[9]/u[9]):.3f} xi; strong excess {u[-1]-I[-1]:.3f} xi")
print("E. Loop gain hidden in the law: d ln g/d ln g_N = 1/(1+K), K = a0/(a0+g) = 1 - mu")
ck("E1",all(abs(slope(law,x)-1/(1+1/(1+law(x))))<1e-5 for x in (1e-3,.1,1,10)),"exact at four points")
print("F. Efficient coding, prior p ~ 1/g_N (scale free), Fisher information J ~ p^alpha, g = int sqrt J:")
for al,nm in ((2,"information, budget on int sqrt J"),(1,"information, budget on int J"),(2/3,"squared error, budget on int sqrt J"),(.5,"squared error, budget on int J")): print(f"    alpha {al:.3f} ({nm}): exponent {1-al/2:.3f}"+(" (logarithm)" if al==2 else ""))
print("   with the prior of fields round isolated masses, p ~ g_N^(-5/2): exponents",[round(1-1.25*a,3) for a in (2,1,2/3,.5)],"(one half needs alpha = 0.4)")
print("G. Wiener gain S/(S+N): with S/N = (g/a0)^2 the weak limit is g^3 = a0^2 g_N, exponent %.3f; the law needs S/N = g/a0"%(1/3))
print("H. Networks. Channel of conductance k and upkeep k^s, load D: k ~ D^(2/(s+1)), force D/k ~ D^((s-1)/(s+1)):")
for s,nm in ((.5,"Murray / Poiseuille"),(1,"plain volume"),(3,"what the law needs")): print(f"    s = {s}: force exponent {(s-1)/(s+1):+.3f}, cost exponent {2*s/(s+1):.3f}  {nm}")
print("    river slope against area: -0.5 (force falls with load)")
print("I. Quarter powers: volume filling 1/(d+1); law 1/(2(d-1)) from the d-Laplacian:",[(d,round(1/(d+1),3),round(1/(2*(d-1)),3)) for d in (2,3,4,5)])
ck("I1 meet only at d = 3",[d for d in range(2,50) if d+1==2*(d-1)]==[3],"d + 1 = 2(d - 1)")
print("J. Set point from the expansion: a0(z=2.5)/a0(0) for a loop that reads all of H, Omega_m 0.315: %.2f; vacuum part only: 1"%math.sqrt(.315*3.5**3+.685))
print("SCORE",("FAIL "+", ".join(bad)) if bad else "all checks pass"); sys.exit(1 if bad else 0)
