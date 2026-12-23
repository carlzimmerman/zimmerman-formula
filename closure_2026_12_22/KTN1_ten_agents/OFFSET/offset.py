"""OFFSET (KTN1): what each principle does to the energy s a0^2/K of the law at zero pull. SI units.
Control: OFFSET_MUTATE=1 uses a law whose dual is not its mirror; the program must exit 1."""
import os, sys
from math import log, log1p, sqrt, pi, exp
MUT = os.environ.get("OFFSET_MUTATE") == "1"
c, G, hbar = 2.99792458e8, 6.67430e-11, 1.054571817e-34
K = 4*pi*G
A = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
WIN = {"canonical": (0.456, 0.053), "alt": (0.377, 0.044)}
bad = []
def chk(name, ok, info=""):
    print(("PASS " if ok else "FAIL ")+name, info)
    if not ok: bad.append(name)
# densities from the record's a0 at kappa = 1/2 (bookkeeping only, gives rho in SI)
rho_de = (A["canonical"]/(0.5*c))**2/G; rho_cr = (A["alt"]/(0.5*c))**2/G; f = rho_de/rho_cr
print(f"rho_DE {rho_de:.4e} rho_crit {rho_cr:.4e} kg/m^3, dark share f {f:.4f}")
def kap(s, foot): return sqrt(4*pi*(1 if foot=="canonical" else f)/s)
# 1 the relation, in SI: energy density s a0^2/(4 pi G) set equal to rho_DE c^2
for ft in A:
    s = rho_de*c**2*K/A[ft]**2
    chk("relation "+ft, abs(kap(s,ft)-0.5) < 1e-12, f"s needed for 1/2 = {s:.3f}; J/m^3 {rho_de*c**2:.3e}; a0^2/K {A[ft]**2/K:.3e}")
    m,e = WIN[ft]; ff = 1 if ft=="canonical" else f
    print("   s inside 2 errors:", f"{4*pi*ff/(m+2*e)**2:.1f} to {4*pi*ff/(m-2*e)**2:.1f}, centre {4*pi*ff/m**2:.1f}")
# 2 the law's four energies in units a0^2/K at pull y = g/a0
w  = (lambda x: x*x/2) if MUT else (lambda x: -x-log1p(-x))
ws = lambda y: y-log1p(y)
aq = lambda y: y*y/2-ws(y)
qu = lambda y: y*y/2-(log1p(y)-y/(1+y))
def simpson(fn,a,b,n=4000):
    h=(b-a)/n; return h/3*sum((1 if i in(0,n) else 4 if i%2 else 2)*fn(a+i*h) for i in range(n+1))
for y in (0.01,0.3,1.0,5.79,40.):
    x = y/(1+y)
    chk(f"Legendre y={y}", abs(x*y-w(x)-ws(y)) < 1e-9*max(1,y))
    chk(f"dual = mirror y={y}", abs(ws(y)-w(-y)) < 1e-9*max(1,y))
    I = simpson(lambda t: t*(t*t+2*t)/(1+t)**2, 0, y)   # int y d(yN), yN = y^2/(1+y)
    chk(f"QUMOND energy y={y}", abs(I-qu(y)) < 1e-6*max(1,y*y))
    chk(f"all <= y^2/2 y={y}", max(ws(y),aq(y),qu(y),w(x)) <= y*y/2)
# 3 horizon: vacuum energy = (3/2)(cH)^2/K, so with pull q c H one needs (3/2)(y/q)^2 = energy(y) <= y^2/2 -> none for q < sqrt 3
H = sqrt(8*pi*G*rho_de/3)
chk("vacuum energy is 3/2 (cH)^2/K", abs(rho_de*c*c-1.5*(c*H)**2/K) < 1e-12*rho_de*c*c)
# polarization read as c H: (3/2) x^2 = w(x), x < 1
vals = {}
if not MUT:
    a,b = 0.5,0.999
    for _ in range(100):
        m=(a+b)/2
        if w(m)<1.5*m*m: a=m
        else: b=m
    vals["K P = c H, W"] = w(a)
# 4 other fixed values of s
vals.update({"root, pull bounded; piece e^th or e^-th; heat pressure": 1.0, "completed square of the AQUAL energy": 0.5, "both pieces 2 cosh": 2.0, "root form of the QUMOND energy": 1.5})
print("\nvalue of s -> kappa (canonical / alt), errors from LCK3")
def row(n, sc, sa):
    kc,ka = kap(sc,"canonical"),kap(sa,"alt")
    print(f"  {n:55s} s {sc:.4g}/{sa:.4g}  kappa {kc:.4g}/{ka:.4g}  off {(kc-.456)/.053:+.1f}/{(ka-.377)/.044:+.1f}")
for n,s in vals.items(): row(n,s,s)
# 5 Planck pull
gP = c**3.5/sqrt(hbar*G); yP = {t:gP/A[t] for t in A}
print(f"Planck pull {gP:.3e} m/s^2, y {yP['canonical']:.3e}/{yP['alt']:.3e}")
row("Planck pull, W (log)", *(log1p(yP[t])-1 for t in A))
row("Planck pull, dual (linear)", *(ws(yP[t]) for t in A))
row("Planck pull, AQUAL or QUMOND (square)", *(yP[t]**2/2 for t in A))
for t in A:   # width of the log route's landing zone, and the pull that would give the needed s
    m,e = WIN[t]; ff = 1 if t=="canonical" else f
    lo,hi = 4*pi*ff/(m+2*e)**2+1, 4*pi*ff/(m-2*e)**2+1
    sn = 16*pi*ff
    print(f"  {t}: cut-offs landing within 2 errors, W: g from {A[t]*exp(lo):.1e} to {A[t]*exp(hi):.1e} m/s^2 = {(hi-lo)/log(10):.0f} decades; for 1/2: W g = {A[t]*exp(sn+1):.1e}")
# 6 a root in the pull with tension = dark energy bounds every pull
print(f"\nroot with tension rho_DE c^2: largest pull {sqrt(K*rho_de)*c:.3e} m/s^2; Earth's orbit 5.9e-3, so excluded")
chk("root bound below planets' pull", sqrt(K*rho_de)*c < 5.9e-3)
# 7 a0 varied as one number: 2 s = <x y - 2 w> <= <y>
for y in (1e-3,0.1,1,10,1e3):
    x=y/(1+y); d=x*y-2*w(x); chk(f"global a0 y={y}", -1e-12<=d<=y, f"{d:.3e}, x^3/3 = {x**3/3:.3e}")
row("global a0, mean pull 0.013 a0 (upper limit of s)", 0.0065, 0.0065)
# 8 after BREAKER 1 and 4: pulls q c H with q above sqrt 3, and an ordinary flux
def root(en, r):   # r y^2 = energy(y), nonzero root
    lo,hi = 1e-3,1e4; s0 = en(lo)-r*lo*lo
    if (en(hi)-r*hi*hi)*s0 > 0: return None
    for _ in range(200):
        m=sqrt(lo*hi)
        if (en(m)-r*m*m)*s0 > 0: lo=m
        else: hi=m
    return lo
forms = {"W": lambda y: log1p(y)-y/(1+y), "dual": ws, "QUMOND": qu, "AQUAL": aq}
for q in (1.0, 2.0):
    for n,en in forms.items():
        y = root(en, 1.5/q**2)
        if y is None: print(f"  pull {q} cH, {n}: no solution"); continue
        row(f"pull {q} cH, {n}", en(y), en(y)) if q > 1 else chk("unexpected root", False)
for ft in A:
    for n in ("AQUAL","QUMOND"):
        ff = 1 if ft=="canonical" else f; m,e = WIN[ft]; qs=[]
        for k in (m-2*e, m+2*e):
            s = 4*pi*ff/k**2; lo,hi = 1e-6,1e6
            for _ in range(200):
                mid=sqrt(lo*hi)
                if forms[n](mid) < s: lo=mid
                else: hi=mid
            qs.append(lo*sqrt(1.5/s))
        print(f"  {ft} {n}: lands inside 2 errors for q = {qs[0]:.3f} to {qs[1]:.3f} (a tuning)")
brk = lambda y: 2*50.265+2*w(y/(1+y))-y*y/(1+y)
print(f"ordinary flux, s = 16 pi: bracket at y = 0, 1, 1000: {brk(0):.3f}, {brk(1):.3f}, {brk(1000.):.1f}; a0 shifts by {1-brk(1)/brk(0):.2e} at g = a0")
chk("ordinary flux: bracket changes sign at strong pull", MUT or brk(1000.)<0)
print("\nFAILED: "+", ".join(bad) if bad else "\nALL PASS"); sys.exit(1 if bad else 0)
