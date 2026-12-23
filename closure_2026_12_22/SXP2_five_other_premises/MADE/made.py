#!/usr/bin/env python3
"""SXP2 MADE: checks behind RESULT.md. MADE_MUTATE=1 plants wrong copies and must exit 1.
SI units where marked. Footings never pooled. kappa = 1/2 is FITTED and is not used as an input."""
import os, sys, math
import sympy as sp
import mpmath as mp
MUT = os.environ.get("MADE_MUTATE") == "1"
bad = []
mp.mp.dps = 25


def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name, flush=True)
    if not ok:
        bad.append(name)


G, c, hb, eV, Mpc = 6.67430e-11, 299792458.0, 1.054571817e-34, 1.602176634e-19, 3.0856775814913673e22
H0 = 67.4e3/Mpc
rcrit = 3*H0**2/(8*math.pi*G)
FOOT = {"canonical": (9.3603e-11, 0.685*rcrit, 1.0), "alt": (1.1312e-10, rcrit, 0.685)}

print("A. units")
for n, (a0, rho, f) in FOOT.items():
    u = a0**2/(4*math.pi*G)                              # J/m^3
    M = (u*(hb*c)**3)**0.25/eV                           # eV
    MPl = math.sqrt(hb*c**5/G)/eV
    rde = 0.685*rcrit*c**2
    s = rde/u
    L = math.log(MPl/M)
    aP = a0/math.sqrt(c**7/(hb*G))
    print(f"   {n}: a0^2/(4 pi G) = {u:.4e} J/m^3 = ({M*1e3:.3f} meV)^4, s at the adopted a0 = {s:.2f}, a0 in Planck units {aP:.2e}, ln(MPl/M) = {L:.1f}")
    # universal coupling: the sector feels hbar g/c, N fields of scale M1 with N M1^2 c^4 ~ (hbar c^5)/(4 pi G)
    M1 = hb*a0/c/eV
    print(f"      if it feels hbar g/c only: scale {M1:.2e} eV, number of fields ~ {(MPl/M1)**2/(4*math.pi):.1e}")
    r = 10e3*Mpc/1e6; g = a0
    print(f"      at 10 kpc and g = a0: (hbar g/c)/(hbar c/r) = g r/c^2 = {g*r/c**2:.1e};  with the scale M: (hbar c/r)/M = {hb*c/r/eV/M:.1e}")
    print(f"      a0/c^2 = {a0/c**2*Mpc:.2e} per Mpc; mu_K = 1e9 per Mpc is {1e9/(a0/c**2*Mpc):.1e} times that")
    kap = a0/(c*math.sqrt(G*rho))
    check(f"{n}: kappa = {kap:.4f} = sqrt(4 pi f/s)", abs(kap - math.sqrt(4*math.pi*f/s)) < 1e-9)

print("B. the ratio s = f0 X3^2/X2^3: no scale of h, no number of fields")
f0, X2, X3, l, N, K, z = sp.symbols("f0 X2 X3 l N K zeta", positive=True)
S = lambda f, x2, x3: f*x3**2/x2**3
check("h -> l h changes nothing", sp.simplify(S(f0, l**2*X2, l**3*X3) - S(f0, X2, X3)) == 0)
check("a common factor N drops out", sp.simplify(S(N*f0, N*X2, N*X3) - S(f0, X2, X3)) == 0)
a0s = 1/(K*z**3*X3)
check("with K zeta^2 X2 = 1: K f0/a0^2 = s", sp.simplify((K*f0/a0s**2).subs(K, 1/(z**2*X2)) - S(f0, X2, X3)) == 0)

print("C. form B as a set of two-level pieces: f = -int n(D) sqrt(D^2 + h^2), units a0 = K = 1")
n = (lambda D: D/(1 + D*D)**mp.mpf("1.5")) if not MUT else (lambda D: D/(1 + D*D)**2)
for h in ("0.01", "0.3", "1", "5", "30"):
    h = mp.mpf(h)
    val = mp.quad(lambda D: n(D)*h/mp.sqrt(D*D + h*h), [0, h, 1, 10, 100, mp.inf]) if h < 1 else mp.quad(lambda D: n(D)*h/mp.sqrt(D*D + h*h), [0, 1, h + 1, 100, mp.inf])
    check(f"polarization at h = {mp.nstr(h,3)}: {mp.nstr(val,10)} = h/(1+h)", abs(val - h/(1 + h)) < 1e-8)
W = sp.symbols("W", positive=True); D_ = sp.symbols("D", positive=True)
E = sp.integrate(D_**2/(1 + D_**2)**sp.Rational(3, 2), (D_, 0, W))
print("   rest energy up to W: -(", sp.simplify(E), "), grows as ln(2W) - 1")
for w in (10, 1e3, 1e6, 1e30):
    print(f"      W = {w:.0e} a0: s = {-float(mp.asinh(w) - w/mp.sqrt(1+mp.mpf(w)**2)):.3f}")

print("D. same low-energy sector n = D g(D), other cuts: s = -int D^2 g/(int g)^3")
vals = {}
x = sp.symbols("x", positive=True)
for name, gg, lim in (("sharp", sp.Integer(1), 1), ("exponential", sp.exp(-x), sp.oo), ("Gaussian", sp.exp(-x**2), sp.oo)):
    v = -sp.integrate(x**2*gg, (x, 0, lim))/sp.integrate(gg, (x, 0, lim))**3
    vals[name] = sp.simplify(v)
    k = math.sqrt(4*math.pi/abs(float(v)))
    print(f"   {name}: s = {vals[name]} = {float(v):.4f}; size only, sign dropped: kappa {k:.2f} / {k*math.sqrt(.685):.2f}")
check("sharp gives -1/3", vals["sharp"] == -sp.Rational(1, 3))
check("the value moves with the cut", len({float(v) for v in vals.values()}) == 3)
check("no value is positive", all(float(v) < 0 for v in vals.values()))
h = sp.symbols("h", positive=True)
tube = -((1 + h**2)**sp.Rational(3, 2) - h**3)/3
ser = sp.series(tube, h, 0, 4).removeO()
check("sharp cut: f = -1/3 - h^2/2 + h^3/3", sp.simplify(ser - (-sp.Rational(1, 3) - h**2/2 + h**3/3)) == 0)

print("E. imperfect cancellation, share d: E = -d g^2/2 + g^3/3")
g, d = sp.symbols("g d", positive=True)
Ed = -d*g**2/2 + g**3/3
gm = [r for r in sp.solve(sp.diff(Ed, g), g) if r != 0][0]
Em = sp.simplify(Ed.subs(g, gm))
print("   lowest energy:", Em, "; at d = 0.01:", float(Em.subs(d, 0.01)))
check("lowest energy = -d^3/6", sp.simplify(Em + d**3/6) == 0)

print("F. exponents. f ~ |h|^p, p = D/(D - Delta)")
for DD in (2, 3, 4):
    De = sp.Rational(2*DD, 3)
    print(f"   D = {DD}: cubic needs Delta = {De}, source dimension {DD - De}")
check("D = 4: 8/3 lies under the vector bound 3 and over the two-form bound 2", 2 < sp.Rational(8, 3) < 3)
xi = sp.symbols("xi")
print("   sine-Gordon, Delta = 2 xi/(1+xi), f0 = -(m^2/4) tan(pi xi/2): cubic at xi =", sp.solve(2/(2 - 2*xi/(1 + xi)) - 3, xi), ", amplitude", sp.tan(sp.pi*2/2))
check("sine-Gordon cubic amplitude is zero", sp.tan(sp.pi*sp.Rational(2, 2)) == 0)
print("   gapless modes w = k^z in d = 3, |h|^(1+3/z) cubic at z =", sp.solve(1 + 3/xi - 3, xi))
be = lambda al: sp.gamma(al/2)*sp.gamma(-(1 + al)/2)/(2*sp.gamma(-sp.Rational(1, 2)))
co = -be(sp.Integer(2))
print("   sign of the |h|^3 term for filled fermion levels:", sp.simplify(co))
check("it is +1/3 (right sign), bosons the opposite", sp.simplify(co - sp.Rational(1, 3)) == 0)

print("G. a gap M: cubic only above h ~ M^(4/3). Tested down to 0.01 a0")
print(f"   (gap in h)/a0 < 0.01 gives |s| < c_v/A x {0.01**3:.0e}; s = 40 to 103 with c_v/A = 1 needs a gap at {40**(1/3):.1f} to {103**(1/3):.1f} a0")

print("H. strong force, measured: energy -(9/32) <alpha/pi G^2>, a0^2/(4 pi G) set equal to (string tension)^2")
for gg in (0.005, 0.012, 0.024):
    sq = -(9/32)*gg/0.44**4
    print(f"   condensate {gg} GeV^4: s = {sq:.3f}; size only: kappa {math.sqrt(4*math.pi/abs(sq)):.1f} / {math.sqrt(4*math.pi*.685/abs(sq)):.1f}")
print("exit", 1 if bad else 0, bad)
sys.exit(1 if bad else 0)
