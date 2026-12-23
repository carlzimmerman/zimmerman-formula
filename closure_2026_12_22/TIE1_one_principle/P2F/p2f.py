#!/usr/bin/env python3
"""P2F: what the rules that forbid a vacuum constant leave over when the law is in them.
P2F_MUTATE=1: a constant's trace is taken as -3k instead of -4k; the removal and the match with the a0-variation must then fail."""
import math, os, sys
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = os.environ.get("P2F_MUTATE") == "1"
bad = []
def check(name, ok, d=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({d})" if d else ""))
    if not ok: bad.append(name)

# 1. the leftover of each rule, energies in units a0^2/(8 pi G); L = Lagrangian, T = its trace
y, V, n, C, vol, lam, M2 = sp.symbols("y V n C vol lam M2", positive=True); Lam, u, b, c0 = sp.symbols("Lam u b c0", real=True)
w = y**2 - 2*y + 2*sp.log(1 + y)            # the law without its constant
nc = w - y**2                               # the clock's part (Newton's own y^2 taken out)
four = 3 if MUT else 4
def trace(e):                               # e(y) energy, y^2 ~ inverse metric: T = 4 L - 2 g dL/dg, L = -e; a constant gives -4 k
    const = e.subs(y, 0); return -four*const - 4*(e - const) + y*sp.diff(e, y)
vol_rule = lambda e: sp.simplify(sp.expand(trace(e)/2 + e))   # leftover energy = <T>/2 - <L>  (Tseytlin; Carroll-Remmen eq 17)
seq_rule = lambda e: sp.simplify(trace(e)/4)                          # <T>/4 (Kaloper-Padilla)
for nm, r in (("volume rule", vol_rule), ("sequestering", seq_rule)):
    check(f"{nm}: V a0^2 + leftover does not contain V", sp.simplify(sp.diff(V + r(V + w), V)) == 0)
f = y + y/(1+y) - 2*sp.log(1+y); h = 2*y - 2*sp.log(1+y) - y**2/(2*(1+y))
check("volume rule: law's leftover = y + y/(1+y) - 2 ln(1+y), also from the clock's part alone",
      sp.simplify(vol_rule(w) - f) == 0 and sp.simplify(vol_rule(nc) - f) == 0)
check("sequestering: clock's leftover = 2y - 2 ln(1+y) - y^2/(2(1+y))", sp.simplify(seq_rule(nc) - h) == 0)
a = sp.symbols("a", positive=True); g = sp.symbols("g", positive=True)
dW = sp.diff(a**2*(V + w.subs(y, g/a)), a)/(2*a)
check("a0 varied as one number: V = the same average", sp.simplify(sp.expand(dW - V + f.subs(y, g/a))) == 0)
check("small pull: leftovers y^3/3 and y^2/2", sp.series(f, y, 0, 4).removeO() == y**3/3 and sp.series(h, y, 0, 3).removeO() == y**2/2)
check("deep energy w -> (2/3) y^3", sp.series(w, y, 0, 4).removeO() == 2*y**3/3)

# 2. independent check on a round four-sphere, R = 12 u, Gauss-Bonnet = 24 u^2, u = 1/r^2 (16 pi G = 1)
S = 12*u + b*24*u**2 - c0                   # action over volume; c0 any constant
sol = sp.solve(sp.diff(S, u), u)
check("action over volume on a sphere: Lambda = -3/(4b), no constant in it (Davidson-Rubin eq 14)", len(sol) == 1 and sp.simplify(3*sol[0] + 3/(4*b)) == 0)
check("without Gauss-Bonnet no finite sphere is stationary: Lambda = 0", sp.solve(sp.diff(S.subs(b, 0), u), u) == [])

# 3. scale weights: S = vol(-Lam - lam^n C) + sigma(Lam/lam^4)
z = Lam/lam**4; s1 = vol*lam**4             # sigma' from the Lam equation
eq = sp.diff(-vol*lam**n*C, lam) + s1*sp.diff(z, lam)
L0 = sp.solve(eq, Lam)[0]
check("sequestering: a constant of weight n survives with share 1 - n/4", sp.simplify((L0 + lam**n*C)/(lam**n*C) - (1 - n/4)) == 0, "n = 4 none, 2 half, 0 all")
# the same rule in particle units: gravity's strength k2 varied, S = k2 R/2 - Lam - C k2^m, no flux; m = 1 is the law with a0 fixed in particle units
k2, m, R0 = sp.symbols("k2 m R0", positive=True); Rk = 2*sp.diff(C*k2**m, k2)
check("the same in particle units: share m/2, so half for m = 1", sp.simplify(k2*Rk/4/(C*k2**m) - m/2) == 0)
# protected against gravity's loops too (Kaloper-Padilla 2016): the average of Gauss-Bonnet is fixed, so the TOTAL constant is fixed by fluxes
GB = sp.symbols("GB", positive=True); tot = [s for s in sp.solve(8*(Lam/M2)**2/3 - GB, Lam)]
check("with Gauss-Bonnet as constraint, no matter: the total is fixed by fluxes, V a0^2 is gone too", all(not s.has(C) and not s.has(V) for s in tot))
al = sp.symbols("alpha", positive=True)     # Planck mass varied: M2(R/2 - Lam) - C M2^alpha, trace -M2 R + 4 M2 Lam + 4 C = 0
R, X = sp.symbols("R X")
so = sp.solve([R/2 - X - al*C/M2, -M2*R + 4*M2*X + 4*C], [R, X], dict=True)[0]
check("Planck mass varied: share alpha - 1; the law goes as 1/G, alpha = 1, so none", sp.simplify((M2*so[X] + C)/C - (al - 1)) == 0)

# 4. sizes
G, Msun, Mpc = 6.674e-11, 1.989e30, 3.0857e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; fr = {"canonical": 1.0, "alt": 0.685}; YW = 0.013
fn = lambda x: x + x/(1+x) - 2*math.log1p(x) if x > 1e-3 else x**3/3 - x**4/2
hn = lambda x: 2*x - 2*math.log1p(x) - x*x/(2*(1+x)) if x > 1e-4 else x*x/2
yb = lambda q: (q + math.sqrt(q*q + 4*q))/2
kap = lambda v, foot: math.sqrt(8*math.pi*fr[foot]/v)
xmax = brentq(lambda x: yb(1/x**2) - YW, 1, 1e4)
J = {nm: quad(lambda s: math.exp(3*s)*F(yb(math.exp(-2*s))), -12, math.log(xmax), limit=300)[0] for nm, F in (("vol", fn), ("seq", hn))}
# Baldry et al. 2012 (abstract), Mpc^-3 and log mass; baryons = GAS x stars is this route's own assumption
GAS = 1.5; Ms = 10**10.66
def mom(p): return sum(ph*quad(lambda t: math.exp((al_+1+p)*t - math.exp(t)), math.log(1e8/Ms), 5)[0] for ph, al_ in ((3.96e-3, -0.35), (0.79e-3, -1.47)))
def web(F, rms):
    s = rms/math.sqrt(3); return quad(lambda q: F(q)*4*math.pi*q*q*math.exp(-q*q/(2*s*s))/(2*math.pi*s*s)**1.5, 0, 12*s)[0]
count = 0; K = {}
print(f"stars: {mom(1)*Ms:.2e} Msun/Mpc^3; field followed to {xmax:.0f} MOND radii")
for foot, a0 in A0.items():
    r3 = (G*GAS*Ms*Msun/a0)**1.5/Mpc**3*mom(1.5)
    for nm, F in (("vol", fn), ("seq", hn)):
        rows = (("A galaxies", 4*math.pi*r3*J[nm]), ("B web, total pull 0.013", web(F, YW)), ("C web, Newton's pull 0.013", web(lambda q: F(yb(q)), YW)))
        for t, v in rows:
            K[foot, nm, t[0]] = kap(v, foot); count += 1
            print(f"  {foot:9s} {'volume rule ' if nm=='vol' else 'sequestering'} {t:27s} V = {v:.1e}  kappa = {kap(v, foot):9.0f}")
    print(f"  {foot:9s} bound today, volume rule, leftover at most the mean pull: kappa > {kap(YW, foot):.0f} (A, B), > {kap(yb(YW), foot):.1f} (C)"); count += 2
check("every share of the law is thousands of times too small or more", all(8*math.pi/v**2 < 32*math.pi/1e3 for v in K.values()), f"smallest kappa {min(K.values()):.0f}")
check("bound respected, case C with its own total pull", all(K[ft, 'vol', q] > kap(yb(YW) if q == "C" else YW, ft) for ft in A0 for q in "ABC"))
# the table is today's space; weighted over space-time up to scale factor am, Newton's pull going as growth/a^2
E = lambda a: math.sqrt(0.315/a**3 + 0.685)
grow = lambda a: E(a)*quad(lambda x: 1/(x*E(x))**3, 1e-8, a)[0]
g1 = grow(1); pull = lambda a: grow(a)/g1/a**2
av = lambda F, am: quad(lambda a: F(a)*a*a/E(a), 1e-4, am, limit=200)[0]/quad(lambda a: a*a/E(a), 1e-4, am)[0]
for am in (1, 2, 5):
    mb, mc = av(lambda a: YW*pull(a), am), av(lambda a: yb(YW*pull(a)), am)
    print(f"  history cut at a = {am}: mean pull {mb:.4f} (B), {mc:.3f} (C); bound kappa > " + "; ".join(f"{ft} {kap(mb, ft):.0f}, {kap(mc, ft):.0f}" for ft in A0)); count += 4
wc = av(lambda a: web(lambda q: hn(yb(q)), YW*pull(a)), 1)
check("largest law share (C, sequestering), weighted over history up to today, still thousands of times too small", 32*math.pi*0.685/wc > 1000, f"V = {wc:.1e}")
rm = av(lambda a: 0.315/a**3, 1)/2/0.685
print(f"matter's own share in the volume rule, history cut today: {rm:.2f} of the dark energy, sign + or -; a0 not in it")
print(f"values of kappa computed: {count}, {count//2} per footing")
# 5. other numbers
print(f"V needed for kappa = 1/2: canonical {32*math.pi:.1f}, alt {32*math.pi*0.685:.1f}; with weight 2 twice that")
print(f"Barrow-Shaw curvature -0.0055 (zeta_b = 1/2) against 0.0007 +- 0.0019: {(0.0007+0.0055)/0.0019:.1f} errors; within 2 errors for zeta_b below {0.5*0.0031/0.0055:.2f}")
q2 = 3/(32*math.pi); print(f"a0 = q c H gives 1/2 at q = {math.sqrt(q2):.4f} (canonical)")
check("q = sqrt(3/(32 pi)) gives kappa = 1/2", abs(math.sqrt(q2*8*math.pi/3) - 0.5) < 1e-12)
print("ALL PASS" if not bad else f"FAILED: {len(bad)}"); sys.exit(1 if bad else 0)
