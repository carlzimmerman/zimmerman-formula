"""SYN7 computations A to D (CANDIDATES.md 89608f9d45). SYN7_MUTATE=1 must exit 1. Units a0 = 1 unless stated."""
import os, sys
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = os.environ.get("SYN7_MUTATE") == "1"
fails = []
def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok: fails.append(name)

print("== A. apertures: hole of radius a, conductance k sigma a^(D-2), price P v a^D, one hole per cell of side L")
a, g, L, P, s, v, k = sp.symbols("a g L P sigma v k", positive=True)
slopes = {}
for D in (3, 4, 5):
    cost = D - 1 if MUT else D            # mutation: price goes as the area
    dens = (sp.Rational(1, 2)*k*s*a**(D-2)*(g*L)**2 - P*v*a**cost)/L**D
    st = sp.solve(sp.Eq(k*s*(D-2)*(g*L)**2/2, P*v*cost*a**(cost-D+2)), a)[0]   # d dens/da = 0 divided by a^(D-3)
    W = sp.simplify(dens.subs(a, st))
    slope = sp.simplify(g*sp.diff(W, g)/W); slopes[D] = slope
    curv = sp.simplify(sp.diff(dens, a, 2).subs(a, st))
    val = float(curv.subs({g: 1, L: 1, P: 1, s: 1, v: 1, k: 2}))
    print(f"  D={D}: W ~ g^{slope}; depends on spacing L: {W.has(L)}; d2(static energy)/da2 = {val:.3g} ({'maximum' if val < 0 else 'minimum'})")
    if D == 3: W3, val3 = W, val
check("A1 W ~ g^D in D = 3, 4, 5", all(sp.simplify(slopes[D]-D) == 0 for D in slopes))
check("A2 wall spacing drops out", not W3.has(L))
if not MUT:
    # W = sigma g^3/(3 a0): a0 from W' = sigma g^2/a0; sigma = 1/(4 pi G), P = rho c^2, k = 2 (Rayleigh hole in a thin wall)
    G, rho, c = sp.symbols("G rho c", positive=True)
    a0 = sp.simplify((s*g**2/sp.diff(W3, g)).subs(k, 2).subs({s: 1/(4*sp.pi*G), P: rho*c**2}))
    kap = sp.simplify(a0/(c*sp.sqrt(G*rho)))
    print("  kappa =", kap, "; ball v = 4 pi/3:", sp.simplify(kap.subs(v, 4*sp.pi/3)), "; v wanted for 1/2:", sp.solve(sp.Eq(kap, sp.Rational(1, 2)), v))
check("A3 stationary hole is an energy MAXIMUM (so candidate 7 fails)", val3 < 0)

print("== B. thresholds in parallel: y = int f(s) (x-s)+ ds")
def lomax(q): return 2/(1+q)**3
spec = {"Lomax(2)": (lomax, np.inf), "exponential": (lambda q: 2*np.exp(-2*q), np.inf),
        "uniform": (lambda q: 2.0, 0.5), "half-normal": (lambda q: 2*np.exp(-np.pi*q*q), np.inf),
        "Lomax(4)": (lambda q: 2/(1+q/2)**5, np.inf)}
bad = {"f ~ s (Gamma 2)": (lambda q: 4*q*np.exp(-2*q), np.inf), "f ~ s^-1/2 (Gamma 1/2)": (lambda q: np.exp(-q)/np.sqrt(np.pi*q), np.inf)}
def y(x, f, top): return quad(lambda q: f(q)*(x-q), 0, min(x, top))[0]
def expo(f, top): return np.log(y(2e-3, f, top)/y(1e-3, f, top))/np.log(2)
test = dict(spec)
if MUT: test["Lomax(2)"] = (lambda q: 6*q/(1+q)**4, np.inf)   # mutation: no cells at zero threshold
for n, (f, t) in {**test, **bad}.items():
    print(f"  {n:24s} norm {quad(f,0,t)[0]:.4f}  weak exponent {expo(f,t):.3f}  y/x^2 at 0.001: {y(1e-3,f,t)/1e-6:.4f}")
check("B1 five spreads with f(0)=2 give y = x^2", all(abs(expo(f, t)-2) < 0.02 for f, t in test.values()))
check("B2 Lomax(2) gives y = x^2/(1+x)", max(abs(y(x, *test["Lomax(2)"])/(x*x/(1+x))-1) for x in (.01, .1, 1, 10, 50)) < 1e-6)
print("  extra pull p = x - y never falls with x (p' = share of cells above x), so p(Saturn) >= p(galaxies)")

print("== B composite: same cells filling space, all closed at zero pull (secant Bruggeman, 3D)")
def onset(f, t):
    # as mu_e -> 0: cell s has m = mu/mu_e = (3x-2s)/s if s < 1.5x, else 0; <(m-1)/(m+2)> = 0
    def F(x):
        hi = min(1.5*x, t); inn = quad(lambda q: f(q)*(1-q/x), 0, hi)[0]
        return inn - 0.5*(1-quad(f, 0, hi)[0])
    return brentq(F, 1e-4, 50)
def mue(x, f, t):
    def R(m):
        def h(q):
            xl = (3*m*x+q)/(1+2*m); mu = max(0., 1-q/xl)
            return f(q)*(mu-m)/(mu+2*m)
        b = min(1.5*x, t); r = quad(h, 0, b, limit=200)[0]
        return r + (quad(h, b, t, limit=200)[0] if b < t else 0.)
    return brentq(R, 1e-9, 1-1e-12) if R(1e-9) > 0 else 0.0
for n, (f, t) in spec.items():
    xc = onset(f, t)
    print(f"  {n:12s} nothing passes below x_c = {xc:.3f} a0; mu at 0.5, 1.02, 1.5, 3 x_c: " + " ".join(f"{mue(r*xc,f,t):.4f}" for r in (.5, 1.02, 1.5, 3)))
check("B3 every composite has a finite threshold above 0.05 a0 (candidate 5 fails)", all(onset(*z) > 0.05 for z in spec.values()))

print("== C. exact numbers")
print("  double phase 2 -> 3 in n = 3: alpha >= n(q/p-1) =", sp.Rational(3)*(sp.Rational(3, 2)-1), " (a Hoelder exponent is at most 1); bounded minimisers q <= p+alpha: alpha >= 1")
n = 3; mass = n*sp.Rational(n**2, n-1)**(n-1)*4*sp.pi/3
print("  3-Liouville total:", mass, "-> G M a0/sigma^4 =", mass/(4*sp.pi))
r = np.linspace(1e-6, 4000, 400001)       # direct check: u = ln(C/(1+r^{3/2})^3), C = 3*(9/2)^2
dens = 3*(4.5)**2/(1+r**1.5)**3
tot = 4*np.pi*np.trapezoid(dens*r*r, r) if hasattr(np, "trapezoid") else 4*np.pi*np.trapz(dens*r*r, r)
rr = 2.0; up = -4.5*rr**.5/(1+rr**1.5); m2 = 4*np.pi*quad(lambda q: 60.75*q*q/(1+q**1.5)**3, 0, rr)[0]
print(f"  profile integral {tot:.2f} (81 pi = {81*np.pi:.2f}); flux check at r=2: {4*np.pi*rr**2*up**2:.4f} vs {m2:.4f}")
check("C1 3-Liouville mass 81 pi", abs(4*np.pi*rr**2*up**2/m2-1) < 1e-8 and abs(tot/(81*np.pi)-1) < 1e-3)

print("== other candidates, one line each")
Y, X = sp.symbols("y x", positive=True)
H = sp.integrate(sp.series((Y+sp.sqrt(Y**2+4*Y))/2, Y, 0, 2).removeO(), Y)
print("  1 congestion cost whose dual is the law, low flow: H =", sp.simplify(H))
print("  3 Monge-Ampere, point mass: (g^3)'/(3 r^2) = source -> g ~ M^(1/3) r^0: no 1/r")
mu = X/(1+X); print("  14 d mu/dx =", sp.simplify(sp.diff(mu, X)), "> 0; Perona-Malik and total variation have the opposite sign")
print("  20 dy/dx =", sp.factor(sp.diff(X*mu, X)), "> 0 for all x: no largest flux, no choking")

print("== D. gates by estimate for the threshold population (information; no candidate is a LEAD)")
for name, A in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    print(f"  {name}: isolated Sun at Saturn: extra {A:.3g} (cap 1 a0) = {A/6.9e-15:.3g} times 6.9e-15 m/s^2 (NWT6 line)")
print("  groups at R2500: the law itself is short by +0.322 / +0.294 dex (FLP1): a reason for the law does not change it")
sys.exit(1 if fails else 0)
