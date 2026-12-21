#!/usr/bin/env python3
"""SHO29: equal sharing over a horizon's count, and the volume law. Run from any folder. MUTATE as first argument: Komar energy 2 rho V -> rho V and
matter term of the ball halved; the checks on the count and on the fixed volume must then fail."""
import sys, math
import sympy as sp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  | {info}" if info else ""))

OL = 0.685; OM = 1 - OL
K = math.sqrt(8 * math.pi / 3); ALT = math.sqrt(OL)
G, M, R, H, r, s, L, t, T00, rho, p, h, gN, g = sp.symbols("G M R H r s L t T00 rho p h g_N g", positive=True)
e, nu, k, Hd, src = sp.symbols("e nu k Hdot src", real=True)
pi = sp.pi
komar = 1 if MUT else 2

print("== 1. what fixes the count ==")
N = lambda rad: nu * 4 * pi * rad**2 / G
newton = sp.simplify((e * N(R) * (G * M / R**2) / (2 * pi)) / M)
check("Newton for all M and R needs 2 e nu = 1", sp.simplify(newton - 2 * e * nu) == 0, f"E/M = {newton}")
RS = 2 * G * M; TS = 1 / (8 * pi * G * M)
s1 = sp.solve(sp.Eq(TS * sp.diff(s * 4 * pi * RS**2 / G, M), 1), s)
check("first law, Schwarzschild: entropy = A/4G only", s1 == [sp.Rational(1, 4)], f"s = {s1}")
smarr = sp.simplify(e * N(RS) * TS / M)
check("sharing on the Schwarzschild horizon needs 2 e nu = 1", sp.simplify(smarr - 2 * e * nu) == 0, f"E/M = {smarr}")
rd = 3 / (8 * pi * G * R**2)
s2 = sp.solve(sp.Eq(sp.diff(R / (2 * G), R), -sp.diff(s * 4 * pi * R**2 / G, R) / (2 * pi * R) + rd * 4 * pi * R**2), s)
check("first law with work term, de Sitter: entropy = A/4G only", s2 == [sp.Rational(1, 4)], f"s = {s2}")
V = 4 * pi / (3 * H**3); Tds = H / (2 * pi)
fr = sp.solve(sp.Eq(e * N(1 / H) * Tds, komar * rho * V), rho)[0]
ratio = sp.simplify(fr * 8 * pi * G / 3 / H**2)
check("Friedmann in de Sitter needs 2 e nu = 1", sp.simplify(ratio - 2 * e * nu) == 0, f"8 pi G rho/(3 H^2) = {ratio}")
lhs = -4 * pi * Hd / H**4
Hdot = sp.solve(sp.Eq(lhs, k * G * (N(1 / H) + komar * src * V / (2 * e * Tds))), Hd)[0]
want = -H**2 - 4 * pi * G * src / 3
diff = sp.expand(sp.simplify(Hdot - want))
sol = sp.solve([sp.simplify(diff.coeff(src, 0)), sp.simplify(diff.coeff(src, 1))], [nu, e], dict=True)
check("expansion law dV/dt = k G (N_surface - N_bulk) for all matter: nu = 1/k, e = k/2; with k = 1 each is fixed", sol == [{nu: 1 / k, e: k / 2}], str(sol))

print("== 2. what the fixed count gives ==")
pull = sp.simplify(G * (e * N(1 / H) * Tds) * H**2)
check("horizon pull = 2 e nu c H", sp.simplify(pull - 2 * e * nu * H) == 0)
check("count A/4 with e = 1/2: pull cH/4, but Newton's constant wrong by 4",
      pull.subs({e: sp.Rational(1, 2), nu: sp.Rational(1, 4)}) == H / 4 and newton.subs({e: sp.Rational(1, 2), nu: sp.Rational(1, 4)}) == sp.Rational(1, 4))

print("== 3. ball at fixed volume (Jacobson) with a volume term ==")
E00 = 8 * pi * G * T00; R3 = 2 * E00
dVr = -sp.Rational(4, 3) * pi * r**5 * R3 / 30; dAr = -4 * pi * r**4 * R3 / 18
dA = dAr - t * 2 / r * dVr; dV = (1 - t) * dVr
matter = 2 * pi * 4 * pi * r**4 / 15 * T00 * (sp.Rational(1, 2) if MUT else 1)
tot = sp.simplify((dA / (4 * G) + s * dV + matter) / (T00 * r**4))
check("t = 1 (volume fixed) solves for every r and s", sp.simplify(tot.subs(t, 1)) == 0, f"left = {sp.factor(tot)}")
tsol = sp.solve(sp.Eq(tot, 0), t)
check("no other t does", tsol == [1], f"t = {tsol}")
sV = 3 / (4 * G * L)
rat_fixed_r = sp.simplify(sV * dVr / (dAr / (4 * G)))
rat_mixed = sp.simplify(sV * dVr / (dA.subs(t, 1) / (4 * G)))
check("both changes at fixed radius: ratio 3r/5L; K354's r/L mixes fixed radius (volume) with fixed volume (area)",
      sp.simplify(rat_fixed_r - 3 * r / (5 * L)) == 0 and sp.simplify(rat_mixed - r / L) == 0, f"{rat_fixed_r}, {rat_mixed}")

print("== 4. the law ==")
gs = sp.sqrt(gN**2 + 2 * h * gN)
check("shared energy above the floor gives g^2 = gN^2 + 2 h gN, a0 = 2 c H", sp.expand(gs**2 + h**2 - (gN + h)**2) == 0)
eta = sp.symbols("eta", positive=True)
deep_b = sp.limit(sp.expand((gN / eta + h)**2 - h**2) / gN, gN, 0)
check("count A/4 in that law: a0 = 8 cH with the bare G; with the measured G again 2 cH", deep_b.subs(eta, sp.Rational(1, 4)) == 8 * h and sp.simplify(deep_b * eta) == 2 * h)
ad = lambda y: y / 2 + np.sqrt(y * y / 4 + y); fl = lambda y: np.sqrt(y * y + y); ve = lambda y: y + np.sqrt(y)
y = np.logspace(-5, 8, 200001)
d1 = np.log10(fl(y) / ad(y)); d2 = np.log10(ve(y) / ad(y))
i1, i2 = np.argmax(abs(d1)), np.argmax(abs(d2))
print(f"   against x/(1+x), same a0: floor law {d1[i1]:+.4f} dex at gN = {y[i1]:.2f} a0; volume law {d2[i2]:+.4f} dex at gN = {y[i2]:.2f} a0")
print(f"   extra pull at gN = 1e4 a0: adopted {ad(1e4)-1e4:.3f}, floor {fl(1e4)-1e4:.3f}, volume law {ve(1e4)-1e4:.1f} (in a0)")
a0 = 1e-10; gSat = 1.327e20 / (9.58 * 1.496e11)**2
print(f"   at Saturn, a0 = 1e-10: volume law {math.sqrt(a0*gSat):.1e} m/s^2 extra, adopted law {a0:.1e} without a screen")
check("floor law stays below the adopted law, volume law above", (d1 < 1e-12).all() and (d2 > -1e-12).all())
debye = lambda x: x * quad(lambda u: u / math.expm1(u) if u > 1e-12 else 1.0, 0, min(1 / x, 60), epsabs=1e-12)[0]
x0 = 1e-3; cD = debye(x0) / x0
check("1D Debye sharing: mu -> (pi^2/6) T/T_cut", abs(cD - math.pi**2 / 6) < 1e-6, f"{cD:.8f}")

print("== 5. sharing with floor against Friedmann ==")
f = sp.symbols("f", real=True)
ff = sp.solve(sp.Eq(sp.Rational(1, 2) * 4 * pi / (G * H**2) * (Tds - f), 2 * 3 * H**2 / (8 * pi * G) * V), f)
check("Friedmann with Newton's G needs floor 0; the law needs floor H/2pi", ff == [0], f"f = {ff}")
for kap in (0.5, 0.533):
    x = K / kap; print(f"   adopted sharing used on the horizon too, kappa = {kap}: mu(cH/a0) = {x/(1+x):.3f}, cosmic G up by {100/x:.1f} %")

print("== 6. trials ==")
F0 = 1 / ALT                                     # c H0 in units of c H_Lambda
hay = (1 - 0.75 * OM) * F0                       # 1 + Hdot/2H^2, Hdot/H^2 = -1.5 Om
rows = [("H1", 1, "R"), ("H2", .25, "R"), ("H3", .5, "R"), ("H4", 2, "R"), ("V1", 1 / 6, "R"), ("V2", None, "none"), ("B1", None, "R, on record 0.691 / 0.572"),
        ("R2a", 2, "R"), ("R2b", 8, "new"), ("R2c", .5, "R"), ("R2d", .6, "new"), ("R2e", F0, "new here"), ("R2f", hay, "new"), ("R2g", 1 / 24, "new"), ("R2h", F0 / 6, "R (K561)"),
        ("R3a", 6 / math.pi**2, "new"), ("R3b", 6 / math.pi**2 * 2 * math.pi, "new"), ("R3c", None, "no sqrt law: pull stops at cH"), ("R3d", 1, "new route, old value"),
        ("R3e", None, "free"), ("R3f", None, "none for finite a0"), ("R3g", .25, "new route, old value"), ("R3h", 1 / 6, "upper bound only")]
vals = {}
for n, C, note in rows:
    if C is None: print(f"   {n:4s} {'-':>8s} {'-':>8s} {'-':>8s}   {note}"); continue
    vals[n] = (C * K, C * K * ALT)
    w = lambda v, a, b: "in" if a <= v <= b else "out"
    print(f"   {n:4s} {C:8.4f} {C*K:8.3f} {C*K*ALT:8.3f}   95% range: canonical {w(C*K,.386,.735)}, alt {w(C*K*ALT,.320,.608)}   {note}")
print(f"   trials: {len(rows)}")
check("record values reproduced", abs(vals["H2"][0] - .724) < 1e-3 and abs(vals["H2"][1] - .599) < 1e-3 and abs(vals["V1"][0] - .482) < 1e-3 and abs(vals["V1"][1] - .399) < 1e-3)
check("fixed count, either reading: far outside", min(vals["H1"] + vals["H4"]) > 2)

print("== 7. a0(z)/a0(0) ==")
Hz = lambda z: math.sqrt(OM * (1 + z)**3 + OL)
RE = lambda z: quad(lambda a: 1 / (a * a * Hz(1 / a - 1)), 1 / (1 + z), np.inf, limit=400)[0] / (1 + z)
cpl = lambda z, w0, wa: math.sqrt((1 + z)**(3 * (1 + w0 + wa)) * math.exp(-3 * wa * z / (1 + z)))
hy = lambda z: Hz(z) * (1 - 0.75 * OM * (1 + z)**3 / Hz(z)**2)
for z in (1, 2):
    print(f"   z={z}: total H {Hz(z):.3f}; moving-horizon gravity {hy(z)/hy(0):.3f}; event horizon {RE(0)/RE(z):.3f}; de Sitter rate 1.000; adopted 1.000 for constant dark energy, {cpl(z,-.75,-.86):.3f} for w0=-0.75, wa=-0.86 (example)")
for z in (0, 1, 2):
    q = (OL - OM * (1 + z)**3 / 2) / Hz(z)**2
    print(f"   z={z}: N_bulk/N_surface = {q:+.3f} (equal sharing on the horizon needs +1)")
check("sharing on the real horizon does not hold today", abs((OL - OM / 2) - 1) > .3)

n = sum(res); print(f"\n{n}/{len(res)} PASS" + (" (MUTATE)" if MUT else "")); sys.exit(0 if n == len(res) else 1)
