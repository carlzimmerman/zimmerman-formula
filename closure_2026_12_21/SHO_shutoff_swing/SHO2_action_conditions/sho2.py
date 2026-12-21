"""SHO2 numerical checks: do the action's own conditions fix where the law ends?
Units: x = g/a0; energies in a0^2/(8 pi G).  Footings (canonical, alt) are printed apart, never pooled.
kappa = 1/2 is FITTED.  SHO2_MUTATE=1 halves the Einstein coupling (8 pi -> 4 pi in Delta = 8 pi/kappa^2)."""
import os, sys, itertools
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

MUT = os.environ.get("SHO2_MUTATE") == "1"
EIN = (4 if MUT else 8) * np.pi
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + ("  | " + info if info else ""))
Delta = lambda k: EIN / k**2
gap = lambda x: 2*(x - np.log1p(x))
Wall = lambda u: u - np.log1p(u) - u**2/(2*(1+u)**2)
flux = lambda u: u*u/(1+u)
root = lambda f, a, b: brentq(f, a, b, xtol=1e-13, rtol=1e-14)
print("MUTATED RUN" if MUT else "NORMAL RUN")

print("\n-- 0. sharp end")
Xs = {k: root(lambda x: gap(x)-Delta(k), 1e-6, 1e4) for k in (0.47, 0.5, 0.59, 0.71)}
print("   X(kappa):", {k: round(v, 3) for k, v in Xs.items()})
check("0a sharp end at kappa=1/2 is 54.278", abs(Xs[0.5]-54.278) < 1e-3, f"{Xs[0.5]:.4f}")

print("\n-- A. C-infinity family: adopted law to x1, return of width w")
def T(t):
    t = np.asarray(t, float); f = lambda s: np.where(s > 0, np.exp(-1/np.where(s > 0, s, 1)), 0.0)
    return f(t)/(f(t)+f(1-t))
def dT(t):
    if t <= 0 or t >= 1: return 0.0
    s = float(T(t)); return s*(1-s)*(1/t**2 + 1/(1-t)**2)
mu = lambda x, x1, w: 1 - (1-T((x-x1)/w))/(1+x)
dmu = lambda x, x1, w: (1-float(T((x-x1)/w)))/(1+x)**2 + dT((x-x1)/w)/w/(1+x)
D_num = lambda x1, w: 2*(quad(lambda x: x/(1+x), 0, x1)[0] +
                         quad(lambda x: x*(1-float(mu(x, x1, w))), x1, x1+w, epsabs=1e-11, limit=400)[0])
sl = max(dT(t) for t in np.linspace(1e-4, 1-1e-4, 200001))
check("A1 slope of the step is below the Lean bound 8", sl < 8, f"max slope {sl:.4f}")
for x1, ks in ((28.0, (0.47, 0.5, 0.59, 0.71)), (18.0, (0.47, 0.5, 0.59, 0.71))):
    for k in ks:
        w = root(lambda w: D_num(x1, w)-Delta(k), 1e-6, 4000) if Delta(k) > gap(x1) else None
        if w is None:
            check(f"A2 x1={x1} kappa={k}: family member exists", False); continue
        xs = np.concatenate([np.geomspace(1e-4, x1, 300), np.linspace(x1, x1+w, 3000), [x1+2*w]])
        m = np.array([float(mu(x, x1, w)) for x in xs]); d = np.array([dmu(x, x1, w) for x in xs])
        ok = (m > 0).all() and (m <= 1).all() and (d >= 0).all() and (m+xs*d > 0).all()
        c2 = (1+xs*d/m).max()
        check(f"A2 x1={x1} kappa={k}: healthy member with Delta=8pi/kappa^2", ok and abs(D_num(x1, w)-Delta(k)) < 1e-7,
              f"w={w:.4f}, Newtonian beyond {x1+w:.3f}, max longitudinal speed^2 {c2:.4f}")
check("A3 kappa 0.71 lies below the ceiling for a law kept to 28 a0", np.sqrt(8*np.pi/gap(28)) > 0.71,
      f"ceiling {np.sqrt(8*np.pi/gap(28)):.4f}")
print("   kappa ceiling if the law holds to x1:",
      {x: round(float(np.sqrt(8*np.pi/gap(x))), 4) for x in (10, 20, 28, 40, 54.278, 62, 100)})
# tail exponents 1 - mu = x^-1 -> (1+x)^-1 (1 + (x/X)^p)^-1 : total tail n = p + 1
for p, fin in ((0.5, False), (1.0, False), (1.5, True), (3.0, True)):
    f = lambda R: 2*quad(lambda s: np.exp(s)**2/(1+np.exp(s))/(1+(np.exp(s)/50)**p), -20, np.log(R), limit=500)[0]
    a, b, c = f(1e6), f(1e8), f(1e10)
    r = (c-b)/(b-a)
    print(f"   tail n={p+1}: Delta to 1e6,1e8,1e10 = {a:.4g}, {b:.4g}, {c:.4g}")
    check(f"A4 tail n={p+1} gives {'finite' if fin else 'infinite'} Delta", (r < 0.5) == fin, f"increment ratio {r:.3g}")

print("\n-- B. speeds")
eps = sp.symbols('eps'); x = sp.symbols('x', positive=True)
gx, gy, gt = sp.symbols('gx gy gt')
# L = -F(s), s = |grad|^2 - (time)^2, F'(s) = mu(sqrt s)
s = (x+eps*gx)**2 + (eps*gy)**2 - (eps*gt)**2
ds = sp.expand(s - x**2)
F1, F2 = sp.symbols('F1 F2')
quadr = sp.expand(F1*ds + F2*ds**2/2).coeff(eps, 2)
mx, mp = sp.symbols('mu mup')
quadr = sp.expand(quadr.subs({F1: mx, F2: mp/(2*x)}))
cL = sp.simplify(quadr.coeff(gx, 2)/(-quadr.coeff(gt, 2))); cT = sp.simplify(quadr.coeff(gy, 2)/(-quadr.coeff(gt, 2)))
check("B1 single field: transverse speed^2 = 1, longitudinal = 1 + x mu'/mu", sp.simplify(cT-1) == 0 and sp.simplify(cL-(1+x*mp/mx)) == 0, f"cT2={cT}, cL2={cL}")
def D_cap(x1):   # steepest return with x mu' <= mu : mu = x/(1+x1) up to 1
    return gap(x1) + 2*quad(lambda s: s*(1-s/(1+x1)), x1, 1+x1)[0]
check("B2 capped minimum Delta = gap + 1 - 2/(3(1+x1))", all(abs(D_cap(v)-(gap(v)+1-2/(3*(1+v)))) < 1e-9 for v in (5., 28., 50.)))
print("   with the cap the lowest X-equivalent moves by only ~0.5 a0; the cap selects nothing")

print("\n-- A2. clock (khronon) scalar mode")
z, zd, f, B, lam, al, k = sp.symbols('z zd f B lam al k')
kin = 3*zd**2 + 2*zd*k**2*B + k**4*B**2 - lam*(3*zd + k**2*B)**2
Bs = sp.solve(sp.diff(kin, B), B)[0]; kin = sp.simplify(kin.subs(B, Bs))
pot = 4*f*z + al*f**2 + 2*z**2
fs = sp.solve(sp.diff(pot, f), f)[0]; pot = sp.simplify(pot.subs(f, fs))
check("A2a kinetic 2(3l-1)/(l-1), potential -2(2-a)/a",
      sp.simplify(kin - 2*(3*lam-1)/(lam-1)*zd**2) == 0 and sp.simplify(pot + 2*(2-al)/al*z**2) == 0)
dd = lambda x, x1, w: 1 - (float(mu(x, x1, w)) + x*dmu(x, x1, w))
w = root(lambda w: D_num(28.0, w)-32*np.pi, 1e-6, 4000)
xs = np.linspace(28, 28+w, 4001)[1:-1]; al_ = np.array([2*dd(x, 28.0, w) for x in xs])
check("A2b the ending law has negative longitudinal clock stiffness somewhere", al_.min() < 0, f"min a = {al_.min():.4f} at x = {xs[al_.argmin()]:.1f}")
xs = np.geomspace(1e-3, 1e4, 500)
check("A2c the adopted law keeps 0 < a < 2 at every field", all(0 < 2/(1+x)**2 < 2 for x in xs))

print("\n-- A3. the (P, W) form")
b = lambda x: x*(1-float(mu(x, 28.0, w)))
xt = 28+w/2; v = b(xt); xlow = root(lambda x: x/(1+x)-v, 1e-9, 28)
check("A3a ending law: one P, two accelerations, so no function W exists", abs(b(xlow)-b(xt)) < 1e-10 and xt-xlow > 1,
      f"K|P|/a0 = {v:.4f} at x = {xlow:.4f} and x = {xt:.4f}")

print("\n-- C. phase balance, dark energy in the law phase")
def balance(kap):
    V = Delta(kap); u = root(lambda u: 2*Wall(u)-V, 1e-6, 1e5); return u, flux(u), root(lambda x: gap(x)-V, 1e-6, 1e5)
for kap in (0.47, 0.5, 0.59, 0.71):
    u, y, X = balance(kap); print(f"   kappa={kap}: law field u*={u:.3f}, Newtonian field y*={y:.3f}, same-field X={X:.3f}")
u, y, X = balance(0.5)
check("C1 wall at g_N = 53.8 a0 at kappa=1/2 (W4-24)", abs(y-53.8) < 0.05, f"{y:.4f}")
V = Delta(0.5)
def Emin(kind, y):   # direct minimisation of E - 2 y x, no closed form used
    g = np.linspace(0, 3*y+5, 400001)
    E = g**2 if kind == "N" else g**2-gap(g)+V
    return (E-2*y*g).min()
lo, hi = Emin("L", 0.9*y)-Emin("N", 0.9*y), Emin("L", 1.1*y)-Emin("N", 1.1*y)
check("C2 law phase is higher below the wall, lower above it (direct search)", lo > 0 > hi, f"{lo:.3f}, {hi:.3f}")
g = np.linspace(0, 120, 240001); E = np.minimum(g**2, g**2-gap(g)+V)
# lower convex hull (monotone chain)
hull = []
for i in range(len(g)):
    while len(hull) >= 2 and (E[hull[-1]]-E[hull[-2]])*(g[i]-g[hull[-2]]) >= (E[i]-E[hull[-2]])*(g[hull[-1]]-g[hull[-2]]): hull.pop()
    hull.append(i)
j = int(np.argmax(np.diff(hull))); xa, xb = g[hull[j]], g[hull[j+1]]
check("C3 convexified energy: Newton below, mixture between, law above", abs(xa-y) < 5e-3 and abs(xb-u) < 5e-3, f"mixture from {xa:.3f} to {xb:.3f}")
g2 = np.linspace(0, 80, 8001); up = np.maximum(g2**2, g2**2-gap(g2)+V); sharp = np.where(g2 < X, g2**2-gap(g2)+V, g2**2)
check("C4 the right direction is the energy MAXIMUM over phases; it equals the sharp-end law and is convex",
      np.allclose(up, sharp) and (np.diff(up, 2) > -1e-9).all())
check("C5 flux balance and P1 share only u=0", all(gap(t)-2*Wall(t) > 0 for t in np.geomspace(1e-3, 1e4, 200)))
check("C6 balance curve covers the window", all(abs(2*Wall(balance(q)[0])-Delta(q)) < 1e-9 for q in np.linspace(0.47, 0.71, 25)))

print("\n-- D. stress and energy conditions")
r = sp.symbols('r', positive=True); N = sp.Function('N')(r); Fz = sp.Function('f')
q = sp.symbols('q', positive=True)
n, dn = sp.symbols('n dn', positive=True)
L0 = r**2*n*Fz(dn/n)
acc = N.diff(r)/N
test = {'pow': lambda t: t**3, 'quad': lambda t: t**2+5}
ok = True
for h in test.values():
    e = L0.subs(Fz, sp.Lambda(q, h(q))).doit()
    var = sp.diff(e, n).subs({n: N, dn: N.diff(r)}) - sp.diff(sp.diff(e, dn).subs({n: N, dn: N.diff(r)}), r)
    fa = sp.diff(h(q), q).subs(q, acc)
    claim = r**2*(h(acc) - acc*fa) - sp.diff(r**2*fa, r)
    ok &= sp.simplify(sp.expand((var-claim).doit())) == 0
check("D1 energy density = -L + a L_a + div(L_a) from the lapse variation", ok)
xs = np.geomspace(1e-4, 1e6, 2000); loc = -gap(xs)+2*xs*xs/(1+xs)
check("D2 local density above the vacuum value: 2 ln(1+x) - 2x/(1+x) >= 0 at every field", (loc > -1e-6*xs).all() and abs(loc[1000]-(2*np.log1p(xs[1000])-2*xs[1000]/(1+xs[1000]))) < 1e-8)
ys = np.geomspace(1e-6, 1e6, 4000); xo = (ys+np.sqrt(ys**2+4*ys))/2
check("D3 phantom mass (x-y)/y falls with field for the adopted law (positive density around a mass)", (np.diff((xo-ys)/ys) < 0).all())
XD = root(lambda x: Delta(0.5)-gap(x)+x*x/(1+x), 1, 1e4)
print(f"   dominant condition in a uniform field (no phantom part): Delta - gap + x boost >= 0 fails above x = {XD:.2f} at kappa=1/2; an inequality in (kappa, x)")
check("D4 that field lies beyond the P1 end, so P1 already satisfies it", XD > Xs[0.5])

print("\n-- E. second scales")
c, G, pc = 2.99792458e8, 6.6743e-11, 3.0857e16
total = 0; hits = {}
for foot, a0, Ls in (("canonical", 9.3603e-11, 21.7), ("alt", 1.1312e-10, 22.9)):
    r2 = c*c/(Ls*pc)/a0; r3 = 1e9/(1e6*pc)*c*c/a0
    print(f"   [{foot}] c^2/L* = {r2:.4g} a0, c^2 mu_K = {r3:.4g} a0")
    ex = [sp.Rational(p, 2) for p in (-4, -2, -1, 0, 1, 2, 4)]
    tot = 0; h = []
    for p, q_ in itertools.product(ex, ex):
        if p == q_ == 0: continue
        tot += 1; v = r2**float(p)*r3**float(q_)
        if 28.3 <= v <= 61.0: h.append((str(p), str(q_), round(v, 2)))
    print(f"   [{foot}] monomials with powers 0, 1/2, 1, 2 (both signs): {tot} tried, hits in 28.3-61.0: {h}")
    print(f"   [{foot}] fractional roots of c^2/L*: 1/5 -> {r2**0.2:.1f}, 1/6 -> {r2**(1/6):.1f}, 1/7 -> {r2**(1/7):.1f}; power needed for 54.278: {np.log(54.278)/np.log(r2):.4f}")
    check(f"E1 [{foot}] no scale or simple monomial lands in the window", not h and r2 > 1e8 and r3 > 1e8)
check("E2 X = q sqrt(Delta) with q <= 1 has no solution", all(q*np.sqrt(gap(t)) < t for q in (1, 3**-.5, (8*np.pi)**-.5) for t in np.geomspace(1e-3, 1e5, 300)))
XX = root(lambda t: gap(t)-t, 1e-1, 100)
print(f"   X = Delta: X = {XX:.4f}, kappa = {np.sqrt(8*np.pi/XX):.4f} (MISS, counted)")

n_ok = sum(res); print(f"\n{n_ok}/{len(res)} PASS"); code = 0 if n_ok == len(res) else 1
print("exit", code); sys.exit(code)
