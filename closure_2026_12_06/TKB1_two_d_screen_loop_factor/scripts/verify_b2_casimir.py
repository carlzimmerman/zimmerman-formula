"""TKB1 B2: Casimir energy of a free 2-D field on the screen (zeta-regularised), matched to a bulk quantity by the
three rules stated in FROZEN_CRITERIA.md (P1 classical vacuum energy, P2 same field at the de Sitter length,
P3 3+1 parallel-plate Casimir).

Run: python3 verify_b2_casimir.py   (--mutate plants an error and must exit non-zero)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math
import itertools
import mpmath as mp
import sympy as sp
from tkb1_common import pi, MUTATE, check, finish, pi_weight, kappa_from_X, known_answers, KAPPA_RANGE, DECOYS, \
    FOOTINGS, C_LIGHT, G_N

known_answers()
hb, c, G, L, Lam, a0, X = sp.symbols("hbar c G L Lambda a0 X", positive=True)

print("\nB2 zeta-regularised Casimir energies")
z = sp.zeta(-1) if not MUTATE else sp.Rational(1, 12)   # mutation: sign of zeta(-1)
E_per = sp.simplify(hb * c / 2 * 2 * (2 * pi / L) * z)    # 1+1 periodic: k_n = 2 pi |n| / L, both signs of n
E_dir = sp.simplify(hb * c / 2 * (pi / L) * z)            # 1+1 Dirichlet: k_n = pi n / L
check("1+1 periodic E = -pi hbar c/(6 L)", sp.simplify(E_per + pi * hb * c / (6 * L)) == 0, str(E_per))
check("1+1 Dirichlet E = -pi hbar c/(24 L)", sp.simplify(E_dir + pi * hb * c / (24 * L)) == 0, str(E_dir))
# 2+1 periodic square torus: E = (hbar c/2)(2 pi/L) Z(-1/2), Z(s) = sum' (m^2+n^2)^(-s) = 4 zeta(s) beta(s)
beta = lambda s: mp.dirichlet(s, [0, 1, 0, -1])
Zm = 4 * mp.zeta(-0.5) * beta(-0.5)
coef21 = mp.pi * Zm   # E = coef21 * hbar c / L
# check Z(s) = 4 zeta beta at s = 2 by direct lattice sum (converges)
direct = mp.mpf(0)
M = 400
for m in range(-M, M + 1):
    for n in range(-M, M + 1):
        if m or n:
            direct += mp.mpf(1) / (m * m + n * n) ** 2
check("Epstein identity Z(2) = 4 zeta(2) beta(2) (lattice sum, M=400)", abs(direct - 4 * mp.zeta(2) * beta(2)) < 1e-4,
      f"{mp.nstr(direct, 10)} vs {mp.nstr(4*mp.zeta(2)*beta(2), 10)}")
print(f"  2+1 periodic square: E = {mp.nstr(coef21, 10)} hbar c / L  (pi * 4 zeta(-1/2) beta(-1/2): not rational x pi^e)")

# P1: classical vacuum energy in a volume L0^3 (or slab L0 x L0^2): hbar does not cancel
rhoL = c**2 * Lam / (8 * pi * G)
L0 = c**2 / a0
sol = sp.solve(sp.Eq(pi * hb * c / (6 * L0), rhoL * c**2 * L0**3), a0)
a0_P1 = [s for s in sol if s.is_positive][0]
print("\nP1 |E_1+1(L0)| = rho_Lambda c^2 L0^3  ->  a0 =", a0_P1)
check("P1 keeps hbar (HBAR)", a0_P1.has(hb))
for name, a in FOOTINGS.items():
    rho = (2 * a / C_LIGHT) ** 2 / G_N
    Lv = 8 * math.pi * G_N * rho / C_LIGHT**2
    val = float(a0_P1.subs({hb: 1.054571817e-34, c: C_LIGHT, G: G_N, Lam: Lv}))
    print(f"  footing {name}: P1 gives a0 = {val:.3e} m/s^2 against {a:.4e} (log10 ratio {math.log10(val/a):+.1f})")

# P2: the same field at the de Sitter length R: hbar and pi cancel
R = sp.sqrt(3 / Lam)
r2 = sp.simplify(E_per.subs(L, L0) / E_per.subs(L, R))
print("\nP2 E(L0)/E(R) =", r2, "; rule E(L0) = E(R) -> L0 = R -> X = 1/3, weight", pi_weight(sp.Rational(1, 3))[0],
      ", kappa =", sp.sqrt(8 * pi / 3), "=", round(math.sqrt(8 * math.pi / 3), 4))
check("P2: pi cancels, X rational (PARITY); kappa = sqrt(8 pi/3) = decoy 2.894", r2.has(pi) is False and abs(math.sqrt(8 * math.pi / 3) - 2.894) < 1e-3)

# P3: 3+1 parallel plates E3 = -g pi^2 hbar c S/(1440 d^3), g = 1 (Dirichlet scalar) or 2 (EM); 1+1 side periodic/Dirichlet
print("\nP3 grid: |E_1+1(L0)| = |E_plates(area S, gap d)|, Lambda = 1, R^2 = 3, L0^2 = 1/X")
Xs = sp.Symbol("Xs", positive=True)
L0s = 1 / sp.sqrt(Xs)
Rs = sp.sqrt(3)
rows = []
for (e1n, e1), g, (Sn, S), (dn, d) in itertools.product(
        [("periodic 1/6", sp.Rational(1, 6)), ("Dirichlet 1/24", sp.Rational(1, 24))],
        [1, 2],
        [("L0^2", L0s**2), ("R^2", Rs**2), ("pi R^2", pi * Rs**2), ("4 pi R^2", 4 * pi * Rs**2)],
        [("L0", L0s), ("R", Rs)]):
    eq = sp.Eq(pi * e1 / L0s, g * pi**2 * S / (1440 * d**3))
    s = sp.solve(eq, Xs)
    if not s:
        continue
    Xv = sp.nsimplify(sp.simplify(s[0]))
    w, q, kind = pi_weight(Xv)
    kv = float(sp.sqrt(8 * sp.pi * Xv))
    rows.append((e1n, g, Sn, dn, Xv, w, kind, kv))
for r in rows:
    flag = " <- weight -1" if r[5] == -1 else ""
    inr = " IN RANGE" if KAPPA_RANGE[0] <= r[7] <= KAPPA_RANGE[1] else ""
    print(f"  {r[0]:15s} g={r[1]} S={r[2]:8s} d={r[3]:3s}: X = {str(r[4]):28s} wt={str(r[5]):>5} {r[6]:9s} kappa={r[7]:.4g}{flag}{inr}")
w1 = [r for r in rows if r[5] == -1]
check("P3: some weight -1 rows exist (gap L0, area pi-free)", len(w1) > 0)
check("P3: no row gives kappa = 1/2", all(abs(r[7] - 0.5) > 2.5e-3 for r in rows))
inrange = [r for r in rows if KAPPA_RANGE[0] <= r[7] <= KAPPA_RANGE[1]]
print("  rows inside 0.32-0.68:", [(r[0], r[1], r[2], r[3], round(r[7], 4)) for r in inrange])
print("  weight -1 kappas:", sorted({round(r[7], 4) for r in w1}))
finish()
