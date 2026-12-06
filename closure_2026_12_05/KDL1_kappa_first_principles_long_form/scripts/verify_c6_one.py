#!/usr/bin/env python3
"""KDL1 C6 ONE: one energy scale for the clock sector, b = r a0^2/K, with b = rho_DE adopted.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Units c = 1, K = 4 pi G. Usage: python3 verify_c6_one.py [--mutate]
--mutate writes G = K/(8 pi) (a planted factor 2 in Newton's constant): the known-value lines must FAIL.
(A first twin, rho_DE = Lambda/K, did not bite: kappa(r) = sqrt(4 pi/r) does not depend on how rho_DE is written.)
"""
import sys
import sympy as sp

MUT = "--mutate" in sys.argv
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        fails.append(name)


K, Lam, a0, r = sp.symbols("K Lambda a0 r", positive=True)
G = K / (4 * sp.pi) if not MUT else K / (8 * sp.pi)
rho = Lam / (2 * K)
kap = lambda a0sq: sp.sqrt(sp.simplify(a0sq / (G * rho)))

# one scale: b = r a0^2 / K and b = rho_DE
a0sq = sp.solve(sp.Eq(r * a0**2 / K, rho), a0**2)[0]
k_r = sp.simplify(kap(a0sq))
check("1 kappa(r) = sqrt(4 pi / r)", sp.simplify(k_r**2 - 4 * sp.pi / r) == 0, str(k_r))

# the frozen natural set R_nat
nat = {}
nat["r = 1 (equal energy scales)"] = k_r.subs(r, 1)
# acceleration scale of b equals a0: sqrt(K b) = a0 -> r = 1
nat["sqrt(K b) = a0"] = kap(sp.solve(sp.Eq(sp.sqrt(K * rho), a0), a0)[0] ** 2)
# saturated P (|P| = a0/K) over the de Sitter radius 1/H gives a charge (a0/K) H = b; H = sqrt(Lambda/3)
nat["(a0/K) H = b"] = kap(sp.solve(sp.Eq(a0 / K * sp.sqrt(Lam / 3), rho), a0)[0] ** 2)
lo, hi = 0.227, 0.607
loA, hiA = 0.4675, 0.7350
for nm, v in nat.items():
    vs = sp.nsimplify(sp.simplify(v))
    vf = float(v)
    print(f"INFO {nm}: kappa = {vs} = {vf:.4f}; in CFG493 2-sigma window: {lo <= vf <= hi}; in KDR4 envelope: {loA <= vf <= hiA}")
check("2 r = 1: kappa = 2 sqrt(pi) = 3.5449 (KAV1's exponential-carrier value)",
      sp.simplify(nat["r = 1 (equal energy scales)"] - 2 * sp.sqrt(sp.pi)) == 0)
check("2 every member of R_nat lies outside every measured window (MISS)",
      all(not (lo <= float(v) <= hi) and not (loA <= float(v) <= hiA) for v in nat.values()))

# decoy test over rational r of height <= 32
targets = {"1/2": 0.5, "1/sqrt(pi)": 0.5642, "0.6": 0.6, "Milgrom H/2pi": 0.4607, "Milgrom 2H": 5.7888,
           "sqrt(2pi/3)": 1.4472, "1/2 vs rho_crit": 0.6043}
hits = {}
for num in range(1, 33):
    for den in range(1, 33):
        rr = sp.Rational(num, den)
        v = float(sp.sqrt(4 * sp.pi / rr))
        for tn, tv in targets.items():
            if abs(v - tv) / tv < 1e-3:
                hits.setdefault(tn, set()).add(str(rr))
print("INFO decoy hits over rational r (height <= 32, within 0.1 %):", {k: sorted(v) for k, v in hits.items()})
check("3 decoy test: a rational r reaches a named decoy (r = 6 -> sqrt(2 pi/3))", "6" in hits.get("sqrt(2pi/3)", set()))
check("3 decoy test: no rational r reaches 1/2 (it needs r = 16 pi)", "1/2" not in hits)

print()
if fails:
    print(f"C6 ONE: {len(fails)} FAIL line(s): {fails}")
    sys.exit(1)
print("C6 ONE: all lines PASS. The natural one-scale matchings give kappa = 3.545 or 4.342 (MISS); 1/2 needs r = 16 pi;")
print("a rational r = 6 reaches the decoy sqrt(2 pi/3).")
print("WORD: KILLED (MISS, and a MENU that reaches a decoy).")
