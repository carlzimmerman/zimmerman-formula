#!/usr/bin/env python3
"""
Claude's review of K9..K16, 2026-12-17: independent recomputation of the headline numbers.

Own code and own formulas; the lane's scripts are not imported. The only lane file read is
kappa11_results.json, for the comparison column. Writes nothing.
Run from anywhere:  python3 review_indep_numbers.py
"""
import json
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

import mpmath as mp
import numpy as np

LANE = Path(__file__).resolve().parents[1]
mp.mp.dps = 40
HALF = mp.mpf(1) / 2
kPT = mp.sqrt(8 * mp.pi / 3) / (2 * mp.pi)
print("0. kappa_PT = sqrt(8 pi/3)/(2 pi) =", mp.nstr(kPT, 12),
      "| times sqrt(3 pi/8) =", mp.nstr(kPT * mp.sqrt(3 * mp.pi / 8), 20))


def kap_from(V):
    """kappa = kappa_PT * rms/mean for the radial law y^2 exp(-V(y))."""
    pts = [0, 1, 5, 20, mp.inf]
    Z = mp.quad(lambda y: y**2 * mp.e**(-V(y)), pts)
    m1 = mp.quad(lambda y: y**3 * mp.e**(-V(y)), pts) / Z
    m2 = mp.quad(lambda y: y**4 * mp.e**(-V(y)), pts) / Z
    return kPT * mp.sqrt(m2) / m1, m1, m2


def kap_dp(d, p):
    """isotropic law exp(-r^p) in d dimensions: moments are Gamma ratios."""
    m1 = mp.gamma(mp.mpf(d + 1) / p) / mp.gamma(mp.mpf(d) / p)
    m2 = mp.gamma(mp.mpf(d + 2) / p) / mp.gamma(mp.mpf(d) / p)
    return kPT * mp.sqrt(m2) / m1


# ---------------- A. the K11 ladder: record value, my value from the definition, Lean constant
mean, rms, mode = 2 * mp.sqrt(2 / mp.pi), mp.sqrt(3), mp.sqrt(2)  # Maxwell, sigma = 1
mine = {
    "Gaussian TVP (d=3,p=2)": kap_dp(3, 2), "P-ME / p=1 (d=3)": kap_dp(3, 1),
    "d=4 Gaussian": kap_dp(4, 2), "p=4 Gaussian (d=3)": kap_dp(3, 4),
    "d=2 Gaussian": kap_dp(2, 2), "d=1 Gaussian": kap_dp(1, 2),
    "rms-time dictionary": kPT, "swapped dictionary": kPT * mean / rms,
    "mode-time dictionary": kPT * rms / mode, "component-time dictionary": kPT * rms,
}
lean = {  # the constants exactly as written in the Lean statements the K15 mapping names
    "full Jx (K9)": 8 * mp.sqrt(2461) / (435 * mp.sqrt(mp.pi)),
    "P-ME / p=1 (d=3)": 2 * mp.sqrt(2) / (3 * mp.sqrt(mp.pi)),
    "d=4 Gaussian": 8 / (3 * mp.sqrt(3) * mp.pi),
    "p=4 Gaussian (d=3)": mp.sqrt(mp.sqrt(2) / 6),
    "d=2 Gaussian": 2 * mp.sqrt(6) / (3 * mp.pi),
    "d=1 Gaussian": 1 / mp.sqrt(3),
    "rms-time dictionary": mp.sqrt(8 * mp.pi / 3) / (2 * mp.pi),
    "swapped dictionary": mp.mpf(4) / (3 * mp.pi),
    "mode-time dictionary": 1 / mp.sqrt(mp.pi),
    "component-time dictionary": mp.sqrt(2 / mp.pi),
}
k11 = {r["name"]: r for r in json.load(open(LANE / "kappa11_results.json"))["rows"]}
print("\nA. ladder: record value | my value from the definition | Lean constant | z in the record")
worst = mp.mpf(0)
for name, r in k11.items():
    a, b = mine.get(name), lean.get(name)
    for x in (a, b):
        if x is not None:
            worst = max(worst, abs(x - r["value"]))
    sa = mp.nstr(a, 10) if a is not None else "-"
    sb = mp.nstr(b, 10) if b is not None else "-"
    print(f"   {name:28s} {r['value']:.9f} | {sa:>12s} | {sb:>12s} | {r['z']:+.3f}")
print("   worst |difference| over all entries:", mp.nstr(worst, 3))
zs = [abs(r["z"]) for r in k11.values()]
print("   rows within 2 sigma of the measurement:", sum(1 for z in zs if z < 2), "of", len(zs))
zg, zp = k11["Gaussian TVP (d=3,p=2)"]["z"], k11["P-ME / p=1 (d=3)"]["z"]
sig = (k11["P-ME / p=1 (d=3)"]["value"] - 0.5) / (zg - zp)
print(f"   measurement implied by the z column: kappa = {0.5 + zg * sig:.6f} +- {sig:.6f}")
hits = [(d, p) for d in range(1, 13) for p in range(1, 7) if abs(kap_dp(d, p) - HALF) < mp.mpf(10) ** -25]
near = sorted((float(abs(kap_dp(d, p) - HALF)), d, p, float(kap_dp(d, p)))
              for d in range(1, 13) for p in range(1, 7))
print("   exact hits of 1/2 for d = 1..12, p = 1..6:", hits)
print("   nearest four:", [(d, p, round(k, 6)) for _, d, p, k in near[:4]])


# ---------------- B. the temperature family p_c(y) ~ y^2 (1+y)^c exp(-c y)
def I(n, c):
    """exact: integral of y^n (1+y)^c exp(-c y) over y > 0, integer c."""
    return sum(F(comb(c, j) * factorial(n + j), c ** (n + j + 1)) for j in range(c + 1))


leanr = {1: F(64, 75), 2: F(21, 25), 3: F(157504, 189225), 4: F(1377424, 1665075),
         5: F(318588352, 386869561), 6: F(106750976, 130086675)}
print("\nB. temperature family, kappa_c^2 = r_c/pi, exact rational arithmetic")
for c in range(1, 7):
    r = F(2, 3) * I(4, c) * I(2, c) / I(3, c) ** 2
    k = mp.sqrt(mp.mpf(r.numerator) / r.denominator / mp.pi)
    print(f"   c={c}: r_c = {r} | equals the Lean rational: {r == leanr[c]} | kappa = {mp.nstr(k, 15)}"
          f" | <y^2> = {float(I(4, c) / I(2, c)):.4f}")


def kc(c):
    return kap_from(lambda y: c * (y - mp.log(1 + y)))


a1 = mp.sqrt(2) * (16 - 5 * mp.pi) / (8 * mp.sqrt(mp.pi))
a2 = (225 * mp.pi**2 - 666 * mp.pi - 128) / (144 * mp.pi)
print("   closed forms: a1 =", mp.nstr(a1, 12), "| a2 =", mp.nstr(a2, 12))
for c in (100, 10**4, 10**6):
    k = kc(mp.mpf(c))[0]
    print(f"   c={c}: kappa = {mp.nstr(k, 12)} | (kappa-1/2) sqrt(c) = {mp.nstr((k - HALF) * mp.sqrt(c), 8)}"
          f" | (kappa-1/2-a1/sqrt(c)) c = {mp.nstr((k - HALF - a1 / mp.sqrt(c)) * c, 6)}")
cstar = mp.findroot(lambda c: kc(c)[2] - 1, 8)
kstar = kc(cstar)[0]
print("   review note: the law's own rms equals a0 (<y^2> = 1) at c* =", mp.nstr(cstar, 8),
      "| kappa(c*) =", mp.nstr(kstar, 9), f"| {float((kstar - HALF) / HALF * 100):+.3f}% from 1/2")

# ---------------- C. K10 tail dominance
T4 = lambda y: mp.mpf(3) / 2 * y**2 - y**3 + mp.mpf(3) / 4 * y**4
Vex = lambda y: 3 * (y - mp.log(1 + y))
print("\nC. K10: kappa(T4) =", mp.nstr(kap_from(T4)[0], 10), "| kappa(V_ex) =", mp.nstr(kap_from(Vex)[0], 16))
lam = mp.findroot(lambda l: kap_from(lambda y: T4(y) + l * (Vex(y) - T4(y)))[0] - HALF, 0.94)
print("   lambda* =", mp.nstr(lam, 8))

# ---------------- D. K13 counterterm roots
print("\nD. K13: delta* with kappa(V_ex + delta y^p) = 1/2")
for p, guess in ((3, 0.18), (4, 0.036), (5, 0.0097), (6, 0.0029)):
    d = mp.findroot(lambda dl: kap_from(lambda y: Vex(y) + dl * y**p)[0] - HALF, guess)
    print(f"   p={p}: delta* = {mp.nstr(d, 13)}")

# ---------------- E. K16 lattice spot check and an own Monte Carlo
L, m = 8, 0.5
k = 2 * np.pi * np.arange(L) / L
kx, ky, kz = np.meshgrid(k, k, k, indexing="ij")
P = 1.0 / (4 * (np.sin(kx / 2) ** 2 + np.sin(ky / 2) ** 2 + np.sin(kz / 2) ** 2) + m * m)
s = [np.sin(kx), np.sin(ky), np.sin(kz)]
G = np.array([[np.sum(s[i] * s[j] * P) / L**3 for j in range(3)] for i in range(3)])
print("\nE. K16 lattice, L=8, m=0.5: diagonal", np.round(G.diagonal(), 10),
      "| max off-diagonal %.1e" % np.abs(G - np.diag(G.diagonal())).max())
rng = np.random.default_rng(7)
r = np.linalg.norm(rng.normal(size=(2_000_000, 3)), axis=1)
print("   own 3D Gaussian Monte Carlo, rms/mean = %.6f | exact sqrt(3 pi/8) = %.6f"
      % (np.sqrt((r**2).mean()) / r.mean(), float(mp.sqrt(3 * mp.pi / 8))))
