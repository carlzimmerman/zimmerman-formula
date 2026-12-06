"""TKB1 B4: 2-D conformal data on a Rindler screen at acceleration a0 and on the de Sitter horizon. Thermal energy per
length of a CFT at the Unruh temperature, partner rules Q1-Q3, the trace anomaly on the horizon sphere, Cardy counting.
FROZEN_CRITERIA.md section 3, B4.

Run: python3 verify_b4_cft.py   (--mutate plants an error and must exit non-zero)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math
import sympy as sp
from tkb1_common import pi, MUTATE, check, finish, pi_weight, known_answers, FOOTINGS, C_LIGHT, G_N, KAPPA_RANGE

known_answers()
hb, c, G, kB, Lam, a, cc, g, w = sp.symbols("hbar c G k_B Lambda a c_c g omega", positive=True)
Xs = sp.Symbol("X", positive=True)

print("\nB4.1 2-D CFT thermal energy per length: u2 = pi c_c (k_B T)^2 / (6 hbar c)")
# known answer: free boson (c_c = 1) u2 = int dk/(2 pi) * 2 * hbar c k / (e^(hbar c k / kT) - 1) (both movers)
T = sp.Symbol("T", positive=True)
kk = sp.Symbol("k", positive=True)
import mpmath as mp
Ibe = mp.quad(lambda x: x / mp.expm1(x), [0, mp.inf])          # int x/(e^x - 1) dx, numerically
check("Bose integral int x/(e^x-1) = pi^2/6 (numeric)", abs(Ibe - mp.pi**2 / 6) < 1e-12, mp.nstr(Ibe, 15))
# u2 = int dk/(2 pi) * 2 movers * hbar c k n(k) = (hbar c/pi)(k_B T/(hbar c))^2 * pi^2/6
boson = hb * c / pi * (kB * T / (hb * c)) ** 2 * pi**2 / 6
u2T = (pi if not MUTATE else 2 * pi) * cc * (kB * T) ** 2 / (6 * hb * c)   # mutation: factor 2
check("free boson reproduces pi (k_B T)^2/(6 hbar c) (c_c = 1)", sp.simplify(boson - u2T.subs(cc, 1)) == 0, str(sp.simplify(boson)))
TU = hb * a / (2 * pi * c * kB)
u2a = sp.simplify(u2T.subs(T, TU))
print("  at the Unruh temperature hbar a/(2 pi c k_B): u2 =", u2a, " weight", pi_weight(u2a / (hb * a**2 / c**3) / cc)[0])
check("u2(a) = c_c hbar a^2 / (24 pi c^3): one 1/pi per a^2, with hbar", sp.simplify(u2a - cc * hb * a**2 / (24 * pi * c**3)) == 0)
# 4-D counterpart for parity: u4 = g pi^2 (kT)^4 / (30 (hbar c)^3) at T_U -> weight -2
u4a = sp.simplify(g * pi**2 * TU**4 * kB**4 / (30 * (hb * c) ** 3))
print("  4-D bath at T_U: u4 =", u4a, " weight", pi_weight(u4a / (g * hb * a**4 / c**7))[0])

Lam1 = {Lam: 1, c: 1}
rows = []
print("\nB4.2 partner rules (units c = 1, Lambda = 1; X = a0^2)")
# Q1: same CFT on the de Sitter horizon, acceleration-equivalent c H = c^2 sqrt(Lambda/3); central charges c_a, c_H
cH = sp.Symbol("c_H", positive=True)
sol = sp.solve(sp.Eq(u2a.subs(a, sp.sqrt(Xs)), (cH / cc) * u2a.subs(a, sp.sqrt(Lam / 3) * c**2)).subs(Lam1), Xs)[0]
print("  Q1 u2(a0; c_c) = u2(cH; c_H):  X =", sol, " weight", pi_weight(sol)[0], " kappa(c_H = c_c) =", round(math.sqrt(8 * math.pi / 3), 4))
check("Q1: pi and hbar cancel, X = c_H/(3 c_c), weight 0 (PARITY); equal charges give the decoy 2.894", sp.simplify(sol - cH / (3 * cc)) == 0)
# Q2: classical vacuum energy rho_Lambda c^2 times an area L0^2
rhoL = c**2 * Lam / (8 * pi * G)
s2 = [v for v in sp.solve(sp.Eq(u2a, rhoL * c**2 * (c**2 / a) ** 2), a) if v.is_positive][0]
print("  Q2 u2(a0) = rho_Lambda c^2 L0^2:  a0 =", s2)
check("Q2 keeps hbar (HBAR)", s2.has(hb))
for name, a0v in FOOTINGS.items():
    rho = (2 * a0v / C_LIGHT) ** 2 / G_N
    Lv = 8 * math.pi * G_N * rho / C_LIGHT**2
    val = float(s2.subs({hb: 1.054571817e-34, c: C_LIGHT, G: G_N, Lam: Lv, cc: 1}))
    print(f"    footing {name}: a0 = {val:.3e} m/s^2 (c_c = 1) against {a0v:.4e}; log10 ratio {math.log10(val/a0v):+.1f}")
# Q3: 4-D bath at the same temperature over a length ell: u2 = u4 ell^2
for lname, ell2 in [("L0 = c^2/a0", (c**2 / a) ** 2), ("1/sqrt(Lambda)", 1 / Lam), ("R = sqrt(3/Lambda)", 3 / Lam)]:
    eq = sp.Eq(u2a, u4a * ell2)
    s3 = sp.solve(eq.subs(a, sp.sqrt(Xs) * c**2 * sp.sqrt(Lam)).subs(Lam1), Xs)
    if s3:
        Xv = sp.simplify(s3[0])
        print(f"  Q3 ell = {lname:20s}: X = {Xv}, weight {pi_weight(Xv.subs({cc: 1, g: 1}))[0]}")
        rows.append((lname, Xv))
    else:
        cond = sp.simplify(eq.lhs / eq.rhs)
        print(f"  Q3 ell = {lname:20s}: a0 drops out; the rule is the number identity {cond} = 1 (pi = g/(20 c_c)): no equation for a0")
        rows.append((lname, None))
check("Q3 ell = L0: a0 drops out", rows[0][1] is None)
check("Q3 ell = 1/sqrt(Lambda), R: X = 20 pi c_c/g, 20 pi c_c/(3 g): weight +1 (PARITY)",
      sp.simplify(rows[1][1] - 20 * pi * cc / g) == 0 and sp.simplify(rows[2][1] - 20 * pi * cc / (3 * g)) == 0)

print("\nB4.3 trace anomaly on the horizon sphere and Cardy counting")
Rd = sp.Symbol("R_dS", positive=True)
anom = sp.simplify(-cc / (24 * pi) * (2 / Rd**2) * 4 * pi * Rd**2)
check("integrated anomaly -(c_c/(24 pi)) R x A_dS = -c_c/3: weight 0, and a0 absent", sp.simplify(anom + cc / 3) == 0, str(anom))
L0v = sp.Symbol("L_0", positive=True)
cardy = 2 * pi * sp.sqrt(cc * L0v / 6)
print("  Cardy S = 2 pi sqrt(c_c L_0/6): weight +1; matching it to an area needs A/(4 hbar G) (the RT-18 / CFG264 hbar)")
check("Cardy entropy carries one pi (weight +1)", pi_weight(cardy.subs({cc: 6, L0v: 1}))[0] == 1)
finish()
