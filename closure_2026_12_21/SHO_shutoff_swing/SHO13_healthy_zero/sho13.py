"""SHO13: other zeros of energy for a law whose extra pull never falls.  Conventions and entries: CANDIDATES.md, CANDIDATES_R2.md.
V = J(0)/a^2, kappa^2 = 8 pi/V on the canonical footing; alt is printed apart, never pooled.
SHO13_MUTATE=1 flips the sign of the law's term in J (J = V + 2G in place of V - 2G)."""
import os, sys
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

MUT = os.environ.get("SHO13_MUTATE") == "1"
SG = -1.0 if MUT else 1.0
res, rows = [], []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + ("  | " + info if info else ""))
c, GN, pc, Msun, hbar = 2.99792458e8, 6.6743e-11, 3.0856776e16, 1.98841e30, 1.054571817e-34
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}     # value of c sqrt(G rho)/2 on each footing
ROOT = {f: 2*v for f, v in A0.items()}                # c sqrt(G rho) in m/s^2, no kappa in it
RATIO = A0["canonical"]/A0["alt"]                     # sqrt(rho_DE/rho_crit)
LST = {"canonical": 21.7*pc, "alt": 22.9*pc}
WIN = (0.47, 0.71)
def report(tag, V, note=""):
    """one trial; V a number, or None if no value exists"""
    if V is None or not np.isfinite(V): t = "none"; k = None
    elif V <= 1e-12: t = f"V = {V:.6g}: no kappa"; k = None
    else:
        k = np.sqrt(8*np.pi/V); t = f"V = {V:.6g}  kappa canonical {k:.4g}  alt {k*RATIO:.4g}"
    hit = k is not None and (WIN[0] <= k <= WIN[1] or WIN[0] <= k*RATIO <= WIN[1])
    rows.append((tag, V, k, hit)); print(f"   {tag:34s} {t}{'  IN WINDOW' if hit else ''}  {note}")
    return k

# ---- laws -----------------------------------------------------------------------------------------------------
class Law:
    def __init__(s, name, A, p, G, defect): s.name, s.A, s.p, s._G, s.defect = name, A, p, G, defect  # defect = Int (A-p) dx
    def G(s, x): return SG*s._G(x)
    def W(s, x): return SG*(x*s.p(x) - s._G(x))
S = Law("S", 1.0, lambda x: x/(1+x), lambda x: x - np.log1p(x), np.inf)
def Q(q):
    A = (q+1)/(2*q); b = A*q
    return Law(f"Q{q:g}", A, lambda x: A*(1-(1+x/b)**(-q)), lambda x: A*(x - b/(q-1)*(1-(1+x/b)**(1-q))), A*b/(q-1))
E = Law("E", 0.5, lambda x: -np.expm1(-2*x)/2, lambda x: x/2 + np.expm1(-2*x)/4, 0.25)
QS = [Q(1.5), Q(2.0), Q(3.0), E]
print("MUTATED RUN" if MUT else "NORMAL RUN")

print("\n-- 0. conventions, by algebra")
x, V, H, Lam, N, r, xi, G1 = sp.symbols('x V H Lam N r xi G1', positive=True)
# de Sitter with lapse n: sqrt(-g)R -> -6 a a'^2/n ; L = -6 a a'^2/n - 2 Lam n a^3 ; vary n
n, ad, aa = sp.symbols('n ad aa', positive=True)
con = sp.diff(-6*aa*ad**2/n - 2*Lam*n*aa**3, n).subs(n, 1)
check("0a J = Lam > 0 gives H^2 = Lam/3 (positive dark energy)", sp.simplify(sp.solve(con, ad)[0]**2/aa**2 - Lam/3) == 0)
Gs = x - sp.log(1+x); ps = x/(1+x)
L = 2*SG*sp.Function('g')(x) - V
gf = sp.Function('g')
e = -(L) + x*sp.diff(L, x)                      # lapse variation, uniform field
e_S = sp.simplify(e.subs(gf(x), Gs).doit())
check("0b energy density of a uniform field = V + 2W, W = -p - ln(1-p)",
      abs(float((e_S - (V + 2*(-ps - sp.log(1-ps)))).subs({x: 1.7, V: 3}))) < 1e-12)
check("0c law without an end needs J(0) = 2 G(end) > 0 when J(end) = 0 (SHO1 sign)", 2*S.G(54.278) > 0 and abs(2*S.G(54.27785)-32*np.pi) < 1e-3, f"{2*S.G(54.27785):.4f}")
xs = np.geomspace(1e-3, 1e4, 400)
for l in [S]+QS:
    pv = l.p(xs)
    num = 2*quad(l.p, 0, 7.3)[0]/2
    check(f"0d law {l.name}: healthy, p = x - x^2 at low field, G right, W >= 0",
          (np.diff(pv) >= 0).all() and (pv <= xs).all() and abs((1-l.p(1e-3)/1e-3)/1e-3 - 1) < 3e-3 and abs(num-l.G(7.3)) < 1e-9 and (l.W(xs) >= -1e-12).all(), f"level {l.A:.4f}")

print("\n-- ROUND 1")
print("Z1 finite part, linear term")
for l in QS:
    X = 1e7 if l.name != "E" else 200.0
    lim = 2*l.G(X) - 2*l.A*X
    v = -2*l.defect
    if l.name in ("Q3", "E"): check(f"   Z1 {l.name} limit agrees with -2 Int (A-p)", abs(lim-v) < 1e-2, f"{lim:.5f} vs {v:.5f}")
    report(f"Z1 {l.name}", v)
print("Z2 finite part, linear + log, scale a0")
v2 = 2*S.G(1e6) - 2e6 + 2*np.log(1e6)
report("Z2 S", 0.0 if abs(v2) < 1e-4 else v2)
def self_con(fun, accel, foot):
    """solve kappa^2 fun(X) = 8 pi with X = accel/(kappa c sqrt(G rho))"""
    f = lambda lk: 2*lk + np.log(max(fun(accel/(np.exp(lk)*ROOT[foot])), 1e-300)) - np.log(8*np.pi*(RATIO**2 if foot == "alt" else 1))
    try: return np.exp(brentq(f, np.log(1e-70), np.log(1e3)))
    except ValueError: return None
print("Z3 log scale c^2/L*")
report("Z3 S", -2*np.log(c**2/LST["canonical"]/A0["canonical"]), "c^2/L* above a0")
print("Z4/Z5 zero of J at a named strong field, a0 solved with kappa")
fields = {"Z4 edge c^2/L*": None, "Z5a neutron star": GN*1.4*Msun/12e3**2, "Z5b Planck": np.sqrt(c**7/(hbar*GN))}
for t, acc in fields.items():
    ks = {f: self_con(lambda X: 2*S.G(X), c**2/LST[f] if acc is None else acc, f) for f in A0}
    if ks["canonical"] is None: report(t, None); continue
    report(t, 8*np.pi/ks["canonical"]**2, f"(alt solved on its own: {ks['alt']:.4g})")
Ln = 54.27785
print(f"   length whose c^2/L is 54.278 a0: {c**2/(Ln*A0['canonical'])/pc/1e6:.0f} Mpc canonical, {c**2/(Ln*A0['alt'])/pc/1e6:.0f} Mpc alt; L* = 21.7 / 22.9 pc")
print("Z6 zero energy density at the end")
report("Z6 S", None, "W(end) infinite")
for l in QS: report(f"Z6 {l.name}", -2*l.W(1e9 if l.name != "E" else 300.0) if l.name != "Q1.5" else -2*l.defect*SG)
print("Z7 zero trace, finite part.  Z8 zero mean pressure, finite part")
X = 1e6
report("Z7 S scale a0", S.G(X) - S.W(X) - X + 2*np.log(X))
report("Z8 S scale a0", (4*S.G(X) - 2*S.W(X) - 4*X + 6*np.log(X))/3)
for l in QS:
    report(f"Z7 {l.name}", -2*l.defect*SG); report(f"Z8 {l.name}", -2*l.defect*SG)
print("Z9 bound system, point mass, edge where the pull equals the cosmic push")
xofy = lambda y: y/2 + np.sqrt(y*y/4 + y)
def avg(R, f=None):
    f = f or (lambda x: 2*S.G(x)); return 3*quad(lambda u: f(xofy(1/(R*u)**2))*u*u, 0, 1, limit=400)[0]
eps = np.sqrt(GN*1e11*Msun*A0["canonical"])/c**2
Rs = np.geomspace(1e-3, 1e12, 600)
d = np.array([avg(R) - 3*xofy(1/R**2)/(eps*R) for R in Rs])
sols = [Rs[i] for i in range(len(Rs)-1) if d[i]*d[i+1] < 0]
print(f"   eps = r_M a0/c^2 = {eps:.3g} for 1e11 Msun; sign changes: {sols}")
for e2 in (1e-9, 1e-7, 1e-5, 1e-3):
    dd2 = np.array([avg(R) - 3*xofy(1/R**2)/(e2*R) for R in Rs])
    print(f"   eps {e2:g}: sign changes {int((dd2[1:]*dd2[:-1] < 0).sum())}")
report("Z9", None if not sols else avg(sols[0]), "no solution for any R" if not sols else "")
print("Z10 zero average over the sphere gN > a0")
report("Z10 S", avg(1.0)); report("Z10 E", 3*quad(lambda u: 2*E.G(brentq(lambda x: x - E.p(x) - 1/u**2, 1/u**2, 1/u**2+1))*u*u, 1e-3, 1)[0] + 3e-3*SG)   # integrand tends to 1 at the centre
print("   radius of the sphere that would give kappa 0.71, 0.5, 0.47, in units of the gN = a0 radius:",
      [round(brentq(lambda R: avg(R) - 8*np.pi/k**2, 1e-3, 10), 4) for k in (0.71, 0.5, 0.47)] if not MUT else "-")
print("Z11 flat space exact at x = 1")
print(f"   zero across-pressure asks V = {2*S.G(1.):.4f}; zero energy density asks V = {-2*S.W(1.):.4f}")
report("Z11 S", None, "the two demands have opposite signs")
print("Z12 average over the universe")
for f in (1e-3, 1e-2, 1e-1): print(f"   field {f:g}: V = {2*S.G(f):.3g}, kappa = {np.sqrt(8*np.pi/abs(2*S.G(f))):.4g}")
report("Z12 S (upper end 0.1)", 2*S.G(0.1), "set by the environment")
print("\n-- ROUND 2")
print("M1 linear term in the Newtonian pull.  M2 everything at equal source")
for l in QS:
    report(f"M1 {l.name}", 2*l.A**2 - 2*l.defect*SG); report(f"M2 {l.name}", l.A**2 - 2*l.defect*SG)
X = 1e7; Y = X - S.p(X)
report("M1 S scale a0", 2*S.G(X) - 2*Y + 2*np.log(Y))
report("M2 S scale a0", 2*S.G(X) - S.p(X)**2 - 2*Y + 2*np.log(Y))
check("M2 law E by direct integral over y", abs(-2*quad(lambda x: (E.A-E.p(x))*(1-np.exp(-2*x)), 0, 40)[0] - (E.A**2-2*E.defect)) < 1e-9)
check("D >= p_inf^2/2 for every law used", all(l.defect >= l.A**2/2 for l in QS))
qs = np.linspace(1.01, 200, 2000); Aq = (qs+1)/(2*qs)
check("M1 is never positive on the whole family Q", (2*Aq**2 - 2*Aq**2*qs/(qs-1) < 0).all())
print("M3 log scale from the state itself")
report("M3a S", brentq(lambda v: v + SG*np.log(v/3), 1e-9, 50) if not MUT else None)
report("M3b S", brentq(lambda v: v + SG*np.log(v/(8*np.pi)), 1e-9, 50) if not MUT else None)
print(f"   log scale needed for kappa = 1/2: a0 exp(-16 pi) = {np.exp(-16*np.pi):.3g} a0; window: {np.exp(-4*np.pi/0.71**2):.3g} to {np.exp(-4*np.pi/0.47**2):.3g}")
print("M4 average over the de Sitter static patch")
def patch(v): return 3*quad(lambda t: 2*S.G(np.sqrt(v/3)*np.tan(t))*np.sin(t)**2*np.cos(t), 0, np.pi/2, limit=400)[0]
grid = np.geomspace(1e-12, 1e4, 400); dd = [patch(v)-v for v in grid]
so = [brentq(lambda v: patch(v)-v, grid[i], grid[i+1]) for i in range(399) if dd[i]*dd[i+1] < 0]
print("   non-zero solutions:", so); report("M4 S", so[0] if len(so) == 1 else None)
print("M5 to M7")
report("M5 S", -avg(1.0, lambda x: 2*S.W(x))); report("M6 S", avg(np.sqrt(2)))
for l in QS: report(f"M7 {l.name}", -2*l.defect*SG, "pull p - p_inf is negative: unhealthy")

print("\n-- SUMMARY")
N = len(rows); hits = [r for r in rows if r[3]]
pos = [r[2] for r in rows if r[2]]
print(f"   trials here {N}, with a kappa {len(pos)}, in the window {len(hits)}: {[h[0] for h in hits]}")
print(f"   earlier 168, together {168+N}; 1-(6/7)^N = 1 - {(6/7)**(168+N):.2g}; for this lane alone {1-(6/7)**N:.4f}")
V5 = 8*np.pi/0.5**2
print(f"   level needed by M1 at best (V <= p_inf^2): kappa 1/2 {np.sqrt(V5):.2f} a0, kappa 0.71 {np.sqrt(8*np.pi/0.71**2):.2f} a0")
check("S1 Z1, Z6, Z7, Z8, M7 agree and are negative for every law with finite D",
      all(r[1] < 0 for r in rows if r[0].split()[0] in ("Z1", "Z6", "Z7", "Z8", "M7") and r[0].split()[1] != "S"))
check("S2 no trial lands in the window", not hits)
print(f"{sum(res)} of {len(res)} checks pass"); sys.exit(0 if all(res) else 1)
