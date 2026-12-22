#!/usr/bin/env python3
"""NWT25 numbers: planets and shape of the members (target b), and the least order of a switch (target c).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Run: python3 nwt25_num.py [MUTATE]"""
import sys, math, warnings
import numpy as np
from scipy.optimize import linprog, brentq
warnings.filterwarnings('ignore')
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; GM = 1.32712440018e20; AU = 1.495978707e11
GEXT = 1.778e-10; PARK = 5.2e-27; SAT = 7.0e-15; gSat = GM/(9.5826*AU)**2
bad = []
def chk(n, ok, i=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {n}  {i}")
    if not ok: bad.append(n)
# 1 - mu, x = g/a0
def m1(x): e = (1.5/x)**2; return np.where(e < 1e-4, e*e*(.375 - .0625*e), (1 + e)**1.5 - 1 - 1.5*e)/(1 + e)**1.5
def m2(x): k = .75; s = np.sqrt(x*x + k*k); return 1 - ((2*x*x + k*k)/s - k)/(2*x)
def m3(x): k = 1.5; return 1 - x*(2*x + 3*k)/(2*(x + k)**2)
def mL(x): return 1/(1 + x)
def mL3(x): w = .5*(1 + np.sqrt(1 + 4*x**3)); m = np.cbrt(x**3/(x**3 + w)); return (w/(x**3 + w))/(1 + m + m*m)
def mT(x):          # L3K1's twin: s^3 - s^2 = x^3, mu = x/s
    t = np.maximum(1., x + 1/3)
    for _ in range(80): t = t - (t**3 - t*t - x**3)/(3*t*t - 2*t)
    return (t*t)/(t*t + t*x + x*x)/t        # (t - x)/t with t^3 - x^3 = t^2
def mN1(b):         # F = (C x^3 + b)^2/(4 (b + C^2 x^4/4)) - b/4, C = 4/3; cancellations done by hand
    C = 4/3
    return lambda x: (.5*C**3*b*x**5 - 2*C*C*b*x**4 + C*C*b*b*x*x - 6*C*b*b*x + 8*b*b)/(8*(b + C*C*x**4/4)**2)
lx = np.linspace(-14, 25, 200001); xs = np.exp(lx)
class Kern:
    def __init__(s, om): s.om = om; s.ly = lx + np.log1p(-np.minimum(om(xs), 1 - 1e-300)); s.conv = bool(np.all(np.diff(s.ly) > -1e-12))
    def x(s, y): return np.exp(np.interp(np.log(y), s.ly, lx))
    def nm1(s, y): X = s.x(y); o = s.om(X); return o/(1 - o)
class RAR:
    def nm1(s, y): return 1/np.expm1(np.sqrt(y))
def tide(K, a0):
    eta = GEXT/a0; eN = brentq(lambda y: y*(1 + float(K.nm1(np.array([y]))[0])) - eta, 1e-9, eta + 1)
    v = np.exp(np.linspace(math.log(1e-5), math.log(3e3), 6001)); xi, w = np.polynomial.legendre.leggauss(200); q = np.zeros_like(v)
    for X, W in zip(xi, w):
        y = np.sqrt(eN**2 + v**4 + 2*eN*v*v*X); q += W*K.nm1(y)*(eN*(3*X - 5*X**3) + v*v*(1 - 3*X*X))
    return abs(1.5*np.trapz(q*v, np.log(v))*1.5*a0**1.5/math.sqrt(GM))
print("== 1. members with the deep limit (k set by g^2 = a0 g_N at low field)")
t = tide(RAR(), A0["canonical"]); chk("control 2: tide of nu_RAR, canonical", abs(t/2.4645e-26 - 1) < .03, f"{t:.4e} against 2.4645e-26")
law = Kern(mL); mem = {"law itself": mL, "A1": m1, "A2": m2, "A3": m3, "L3": mL3, "T1m": mT}
bs = np.exp(np.linspace(math.log(1e-3), math.log(1e3), 121)); okb = [b for b in bs if Kern(mN1(b)).conv]
print("  N1: free shape number b with a well-posed (rising) static flux:", f"{min(okb):.3g} to {max(okb):.3g}" if okb else "NONE")
yy = np.exp(np.linspace(math.log(1e-3), math.log(1e3), 4001)); gap = lambda K: np.max(np.abs(np.log10(K.x(yy)/law.x(yy))))
if okb: bb = min(okb, key=lambda b: gap(Kern(mN1(b)))); mem[f"N1"] = mN1(bb); print(f"  N1 graded at the b closest to the law: {bb:.3g}")
surv = {f: [] for f in A0}
for n, f in mem.items():
    K = Kern(f)
    for foot, a0 in A0.items():
        X = gSat/a0; dg = a0*X*abs(float(f(np.array([X]))[0]))
        q = tide(K, a0); ok = dg <= SAT and q <= PARK and K.conv
        if ok and n != "law itself": surv[foot].append(n)
        print(f"  {n:10s} {foot:9s} flux rises {str(K.conv):5s} Saturn {dg/SAT:9.3g} x line; tide {q/PARK:6.2f} x line; largest gap from the law {gap(K):.3f} dex -> {'passes both' if ok else 'fails'}")
for foot, a0 in A0.items():
    tb = [(tide(Kern(mN1(b)), a0)/PARK, b) for b in okb[::4]]; print(f"  N1 {foot}: tide over the free number b runs from {min(tb)[0]:.2f} (b = {min(tb)[1]:.3g}) to {max(tb)[0]:.2f} x line")
for foot, a0 in A0.items():
    g = math.sqrt(a0*GM/AU**2); print(f"  A0 {foot}: pull on the Earth {g/(GM/AU**2):.2e} of Newton's -> fails (no Newton limit at all)")
print("== 2. the least order of a switch built from finite sums")
need = {"canonical": (17.0/1.00)**2, "alt": (17.0/0.765)**2}
if MUT: need = {f: 1.2 for f in need}
def z(r1, r2): return (r2 + r1)/(r2 - r1)       # 1/r = 0 seen from the interval [1/r2, 1/r1] mapped to [-1, 1]
def lp(P, r1, r2):
    s = np.cos(np.linspace(0, np.pi, 40*P + 1)); V = np.polynomial.chebyshev.chebvander(s, P); c = np.polynomial.chebyshev.chebvander(np.array([-z(r1, r2)]), P)[0]
    o = linprog(-c, A_ub=np.vstack([V, -V]), b_ub=np.ones(2*len(s)), bounds=[(None, None)]*(P + 1), method="highs"); return -o.fun
for P in (2, 4, 6):
    v = lp(P, 2, 200); th = math.cosh(P*math.acosh(z(2, 200))); chk(f"control 4, order {P}: linear program against Chebyshev", abs(v/th - 1) < 5e-3, f"{v:.4f} / {th:.4f}")
Pm = {}
for foot in A0:
    for lab, r1, r2 in (("2 to 200 kpc", 2, 200), ("1 kpc to 3 Mpc", 1, 3000), ("5 to 50 kpc", 5, 50)):
        c = math.acosh(z(r1, r2)); P = math.ceil(math.acosh(need[foot])/c - 1e-12); Pm[foot, lab] = P
        print(f"  {foot:9s} {lab:15s}: need a drop of {need[foot]:6.1f}; order 6 reaches at most {math.cosh(6*c):7.2f}; least order {P}")
word_c = {f: "NONE IN THE CLASS" if all(P > 6 for (g, _), P in Pm.items() if g == f) else "ONE FOUND" for f in A0}
print("\nmembers passing both planet lines:", surv); print("word (c), sums at rest (expansion keys closed by FLK1, TK1):", word_c)
if bad: print("FAILED CHECKS:", bad)
sys.exit(1 if (bad or any(w != "NONE IN THE CLASS" for w in word_c.values())) else 0)
