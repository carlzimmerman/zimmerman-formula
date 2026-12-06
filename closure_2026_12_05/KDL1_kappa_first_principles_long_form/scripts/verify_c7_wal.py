#!/usr/bin/env python3
"""KDL1 C7 WAL: the law sector's own clock wall (tension (a0/K) Delta_l from J's linear asymptote) in de Sitter.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Units c = 1, K = 4 pi G. Israel's Z2 thin-wall radius in de Sitter, 1/R^2 = H^2 + (2 pi G sigma)^2, is GENERAL
KNOWLEDGE, UNVERIFIED HERE. Usage: python3 verify_c7_wal.py [--mutate]
--mutate writes the wall term as (K sigma)^2 instead of (K sigma/2)^2: the known-value line must FAIL.
"""
import sys
import sympy as sp

MUT = "--mutate" in sys.argv
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        fails.append(name)


K, a0, H, w, dl, x = sp.symbols("K a0 H w Delta_l x", positive=True)
u = dl / (w * a0)                                   # |A| = Delta_l / w inside a layer of width w
J = (a0**2 / K) * (u - sp.log(1 + u))
sigma = sp.limit(J * w, w, 0, "+")
check("1 tension of a thin clock wall: lim_{w->0} w J(Delta_l/w) = (a0/K) Delta_l", sp.simplify(sigma - a0 * dl / K) == 0,
      str(sigma))
vv = sp.Symbol("v", positive=True)
check("1 J/|A| -> a0/K at large |A| (linear asymptote)",
      sp.simplify(sp.limit((a0**2 / K) * (vv - sp.log(1 + vv)) / (a0 * vv), vv, sp.oo) - a0 / K) == 0)

# Israel: 1/R^2 = H^2 + (K sigma / 2)^2, R = x / H
fac = 2 if not MUT else 1
a0_sol = sp.solve(sp.Eq(H**2 / x**2, H**2 + (K * (a0 * dl / K) / fac) ** 2), a0)
a0_sol = [s_ for s_ in a0_sol if s_.is_positive is not False]
check("2 a0 = (2 H / Delta_l) sqrt(1/x^2 - 1)", len(a0_sol) == 1 and
      sp.simplify(a0_sol[0] - 2 * H / dl * sp.sqrt(1 / x**2 - 1)) == 0, str(a0_sol))
kappa = sp.simplify(a0_sol[0] / (H * sp.sqrt(sp.Rational(3, 8) / sp.pi)))   # sqrt(G rho_DE) = H sqrt(3/(8 pi))
check("2 kappa = (2/Delta_l) sqrt(1/x^2 - 1) sqrt(8 pi/3) (the wall exists only for x < 1)",
      sp.simplify(kappa - 2 / dl * sp.sqrt(1 / x**2 - 1) * sp.sqrt(sp.Rational(8, 3) * sp.pi)) == 0)

targets = {"1/2": 0.5, "1/sqrt(pi)": 0.5642, "0.6": 0.6, "Milgrom H/2pi": 0.4607, "Milgrom 2H": 5.7888,
           "sqrt(2pi/3)": 1.4472, "1/2 vs rho_crit": 0.6043}
nat = {}
for dn, dv in {"ln 2": sp.log(2), "1": sp.Integer(1)}.items():
    for xn, xv in {"1/sqrt2": 1 / sp.sqrt(2), "1/2": sp.Rational(1, 2)}.items():
        v = float(kappa.subs({dl: dv, x: xv}))
        near = [tn for tn, tv in targets.items() if abs(v - tv) / tv < 2e-3]
        nat[(dn, xn)] = (v, near)
        print(f"INFO Delta_l = {dn}, R/R_H = {xn}: kappa = {v:.4f}  lands on: {near if near else '-'}")
check("3 the most natural point (Delta_l = 1, R = R_H/sqrt2, C3's M2 radius) gives 2 sqrt(8 pi/3) = 5.789: a decoy",
      sp.simplify(kappa.subs({dl: 1, x: 1 / sp.sqrt(2)}) - 2 * sp.sqrt(sp.Rational(8, 3) * sp.pi)) == 0)
check("3 no point of the natural set gives 1/2", all("1/2" not in nr for _, nr in nat.values()))
hits = {}
for p_ in range(1, 33):
    for q_ in range(p_ + 1, 33):
        v = float(kappa.subs({dl: 1, x: sp.Rational(p_, q_)}))
        for tn, tv in targets.items():
            if abs(v - tv) / tv < 1e-3:
                hits.setdefault(tn, []).append(f"{p_}/{q_}")
print("INFO rational R/R_H (height <= 32) at Delta_l = 1 hitting a target within 0.1 %:", hits)
xh = 1 / sp.sqrt(1 + sp.Rational(3, 128) / sp.pi)          # exact root of kappa(Delta_l = 1, x) = 1/2
check("4 x = 1/sqrt(1 + 3/(128 pi)) solves kappa = 1/2 at Delta_l = 1", sp.simplify(kappa.subs({dl: 1, x: xh}) - sp.Rational(1, 2)) == 0)
print(f"INFO 1/2 at Delta_l = 1 needs R/R_H = {float(xh):.5f} (a wall 0.37 % inside the horizon)")
check("4 1/2 needs a wall within 0.4 % of the horizon at Delta_l = 1 (no structural reason)", 0.995 < float(xh) < 0.998)

print()
if fails:
    print(f"C7 WAL: {len(fails)} FAIL line(s): {fails}")
    sys.exit(1)
print("C7 WAL: all lines PASS. The wall exists for every a0; (Delta_l, R) are free (TRADE); the natural set lands on 5.789.")
print("WORD: KILLED (TRADE / MENU reaching a decoy).")
