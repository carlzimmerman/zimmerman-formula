"""TURN (SXP2). Energies in a0^2/K, K = 4 pi G; pulls y = g/a0. Information only; kappa = 1/2 stays FITTED.
Usage: turn.py [MUTATE]  (MUTATE uses a wrong energy function; checks must fail, exit 1)"""
import sys, math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
bad = []
def chk(n, ok, *v):
    print(("PASS " if ok else "FAIL ") + n, *v)
    if not ok: bad.append(n)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, c, hbar, AU, pc = 6.6743e-11, 2.99792458e8, 1.054572e-34, 1.495979e11, 3.085678e16
GMs = 1.32712e20; K = 4*math.pi*G
w  = (lambda x: -x - math.log(1-x)) if not MUT else (lambda x: -x - 1.1*math.log(1-x))
ws = lambda y: y - math.log(1+y)
p  = lambda y: y/(1+y)
print("== 1 height")
for y in (19, 30):
    x = p(y); num = quad(lambda t: t/(1-t), 0, x)[0]
    chk(f"w at y={y}", abs(w(x)-num) < 1e-8, f"w={w(x):.4f} integral={num:.4f} dual={ws(y):.4f}")
    chk(f"Fenchel y={y}", abs(w(x)+ws(y)-x*y) < 1e-9)
print("extra/total at y=19, 30:", 1/20, 1/31)
gN = lambda y: y*y/(1+y)
lo = lambda y: y - gN(y/0.95); hi = lambda y: y - gN(y/1.05)   # total pull off by +-5 per cent at fixed g_N
for y in (1, 5, 10, 17, 19, 30): print(f"  y={y}: extra pull allowed {lo(y):.3f} .. {p(y):.3f} .. {hi(y):.3f}")
y0 = brentq(lo, 2, 40); print("extra pull may be zero from y =", round(y0, 2))
Alo = quad(lambda y: max(lo(y), 0), 0, 30, limit=200, points=[y0])[0]; Ahi = quad(hi, 0, 30)[0]
print(f"area to 30: {Alo:.2f} .. {ws(30):.2f} .. {Ahi:.2f}")
print("== 2 strong pulls outside L* (canonical/alt)")
for n, M, r in (("M87 hole 6.5e9 at 22 pc", 6.5e9, 22), ("same at 100 pc", 6.5e9, 100), ("MW inner 100 pc 3.9e8", 3.9e8, 100)):
    print(" ", n, [f"{GMs*M/(r*pc)**2/a:.3g}" for a in FOOT.values()])
print("== 3 lifetime IF P is given a kinetic term with length l (triangle barrier, Duncan and Jensen), top 2.5, x: 0,1,2")
for f, a in FOOT.items():
    e0 = a*a/K
    for s in (40, 50.27, 103):
        h = 2.5; cc = (h+s)/h; B1 = 32*math.pi**2/3*(1+cc)/(math.sqrt(1+cc)-1)**4/h
        u = lambda l: B1*e0*l**4/(hbar*c)
        lc = brentq(lambda q: u(10**q) - 4*math.log(1.4e26/10**q), -6, 2)
        print(f"  {f} s={s}: B={B1:.2f} e0 l^4/(hbar c); at l=21.7 pc {u(21.7*pc):.1e}; long-lived for l > {10**lc*1e3:.2f} mm")
print("== AREA row")
for s in (40, 16*math.pi, 103):
    X = brentq(lambda X: ws(X)-s, 1, 1e4)
    n = 1 + p(30)*30/(s-ws(30))
    soft = []
    for m in (2, 3, 4):
        A = lambda Y: quad(lambda q: p(math.exp(q))/(1+(math.exp(q)/Y)**m)*math.exp(q), -20, math.log(Y)+12, limit=300)[0]
        soft.append(brentq(lambda Y: A(Y)-s, 3, 1e4))
    print(f" s={s:.2f}: sharp end X={X:.1f}; tail from 30 as y^-n, n={n:.2f}; soft p/(1+(y/Y)^m) m=2,3,4: Y=" + ", ".join(f"{Y:.1f}" for Y in soft))
    for f, a in FOOT.items(): print(f"   {f}: Sun, sharp end at r={math.sqrt(GMs/(X*a))/AU:.0f} AU; kappa={math.sqrt(4*math.pi*(1 if f=='canonical' else .685)/s):.3f}")
    if abs(s-16*math.pi) < 1e-9: chk("SHO1 X=54.278", abs(X-54.278) < 1e-3)
for n in (2, 3): print(f" tail n={n}: s={ws(30)+p(30)*30/(n-1):.2f}")
s1 = quad(lambda y: y*math.exp(-y), 0, 60)[0]; print(" shape 1-e^-y: s =", round(s1, 4), "; RAR kernel s =", round(2*math.pi**4/15, 3))
sat = 1.4335e12
for f, a in FOOT.items():
    y = GMs/sat**2/a
    print(f" {f}: Saturn y={y:.3g}; extra pull there in a0 for n=1.38,2,3:", [f"{p(30)*(30/y)**n:.1e}" for n in (1.38, 2, 3)], "allowed about", f"{1/6300:.1e}")
print("== Cassini tide, QUMOND estimate (Milgrom 2009 integral), field 2.32e-10")
def Q2(a, X, m=None):
    ge = 2.32e-10/a; eN = gN(ge)
    v = np.linspace(1e-4, 40, 8001); z, wt = np.polynomial.legendre.leggauss(48)
    V, Z = np.meshgrid(v, z, indexing="ij")
    yN = np.sqrt(eN**2 + V**4 + 2*eN*V**2*Z)
    y = (yN + np.sqrt(yN**2 + 4*yN))/2
    ex = np.where(y < X, y - yN, 0.0)
    I = (ex/yN)*(eN*(3*Z - 5*Z**3) + V**2*(1 - 3*Z**2))
    q = 1.5*float(np.sum((lambda f: (f[1:]+f[:-1])/2)((I*wt).sum(1))*np.diff(v)))
    return -1.5*q*a**1.5/math.sqrt(GMs)
for f, a in FOOT.items():
    r = [Q2(a, X) for X in (1e9, 108, 54.3, 44)]
    print(f" {f}: Q2 [1/s^2] no end, X=108, 54.3, 44:", [f"{q:.2e}" for q in r], "line 5.2e-27")
    chk(f"end does not cure Cassini {f}", all(abs(q) > 5.2e-27 for q in r))
print("luck above the floor:", round(math.log(103/40)/math.log(1000/ws(30)), 2))
print("FAILED" if bad else "ALL PASS", bad); sys.exit(1 if bad else 0)
