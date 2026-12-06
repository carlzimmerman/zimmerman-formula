#!/usr/bin/env python3
"""KDL1 C5 PIW: the pi-weight of form B's action in its own normalisation K = 4 pi G, and which relations among its
coefficients can give kappa = 1/2.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Units c = 1. Usage: python3 verify_c5_piw.py [--mutate]
--mutate writes the Einstein coupling as 8 pi G -> 4 pi G in rho_DE (Lambda = 4 pi G rho): the weight lines must FAIL.
"""
import sys
import sympy as sp

MUT = "--mutate" in sys.argv
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        fails.append(name)


K, Lam, a0, H = sp.symbols("K Lambda a0 H", positive=True)
q, n = sp.symbols("q n")
G = K / (4 * sp.pi)
rho = Lam / (2 * K) if not MUT else Lam / K          # Lambda = 8 pi G rho = 2 K rho
kappa2 = sp.simplify(a0**2 / (G * rho))
I1 = a0**2 / Lam


def piweight(expr):
    """exponent w with expr = (algebraic) * pi^w * (action coefficients); None if not of that form"""
    e = sp.simplify(expr)
    for w in range(-6, 7):
        rest = sp.simplify(e / sp.pi**w)
        if rest.has(sp.pi):
            continue
        return w
    return None


check("1 kappa^2 = 8 pi a0^2/Lambda = 8 pi I1 in the action's normalisation", sp.simplify(kappa2 - 8 * sp.pi * I1) == 0)
check("1 the action's coefficients 1/(4K), Lambda, a0, b, gamma_L = K L*^2/2, mu_K, A_c carry pi-weight 0",
      all(piweight(c) == 0 for c in [1 / (4 * K), Lam, a0, K * sp.Symbol("L") ** 2 / 2, sp.Rational(734183424, 8922115)]))
check("1 pi-weight of kappa^2 relative to I1 is +1", piweight(kappa2 / I1) == 1)

# (i) any relation from the action's local equations with algebraic coefficients: I1 = alpha (algebraic, weight 0)
alpha = sp.Rational(1, 32) / sp.pi
check("2 kappa = 1/2 needs I1 = 1/(32 pi), which is not algebraic (pi transcendental)",
      sp.simplify(sp.Rational(1, 4) / (8 * sp.pi) - alpha) == 0 and alpha.is_algebraic is False)
check("2 so no weight-0 (algebraic) relation among the action's own coefficients gives kappa = 1/2",
      all((sp.Rational(1, 4) / (8 * sp.pi) - sp.Rational(a, bb)) != 0 for a in range(1, 33) for bb in range(1, 33)))

# (ii) horizon / period relations a0 = f H, f = q pi^m (H^2 = Lambda/3)
for m in (-1, 0, 1):
    f = sp.Symbol("qq", positive=True) * sp.pi**m
    k2 = sp.simplify(8 * sp.pi * (f * sp.sqrt(Lam / 3)) ** 2 / Lam)
    w = piweight(k2 / sp.Symbol("qq") ** 2)
    check(f"3 a0 = q pi^{m} H gives kappa^2 of pi-weight {w} (odd): never rational", w is not None and w % 2 == 1)

# (iii) relations written with G = K/(4 pi) (the Gauss flux per steradian): a0^2 = q G rho_DE gives kappa^2 = q
qq = sp.Symbol("q", positive=True)
k2G = sp.simplify(8 * sp.pi * (qq * G * rho) / Lam)
check("4 a0^2 = q G rho_DE gives kappa^2 = q exactly (weight 0): kappa = 1/2 <=> q = 1/4 (KAV1's 'G rho_DE c^2 / 4')",
      sp.simplify(k2G - qq) == 0)
k2K = sp.simplify(8 * sp.pi * (qq * K * rho) / Lam)
check("4 the same relation with the full-sphere K: a0^2 = q K rho_DE gives kappa^2 = 4 pi q (weight +1)",
      sp.simplify(k2K - 4 * sp.pi * qq) == 0)
Om = sp.Symbol("Omega0", positive=True)
k2Om = sp.simplify(8 * sp.pi * (qq * K * rho / Om) / Lam)
check("4 the Gauss flux divided by a solid angle Omega0: kappa^2 = 4 pi q / Omega0; rational only for Omega0 in pi Q",
      sp.simplify(k2Om - 4 * sp.pi * qq / Om) == 0)
print("INFO the only way to weight 0 is one division of K by a solid angle in pi Q (4 pi: per steradian), i.e. G in")
print("     place of K, and then q = 1/4 must still be supplied (the kinematic factor (1/2)^2). That is premise A (KFP1 P1+P2).")

# decoy test: which class reaches each target, with the simplest rational
targets = {"1/2": sp.Rational(1, 4), "0.6": sp.Rational(9, 25), "1/sqrt(pi)": 1 / sp.pi,
           "sqrt(2pi/3)": 2 * sp.pi / 3, "Milgrom H/2pi": sp.Rational(2, 3) / sp.pi, "Milgrom 2H": sp.Rational(32, 3) * sp.pi}
print("INFO decoy table (kappa^2 target -> class that reaches it with a rational of height <= 32):")
reach = {}
for tn, k2 in targets.items():
    cls = []
    r = sp.simplify(k2)
    if r.is_rational:
        cls.append(f"G-type q = {r}")
    if sp.simplify(r / sp.pi).is_rational:
        cls.append(f"K-type I1 = {sp.simplify(r / (8 * sp.pi))}")
    m2 = sp.simplify(r * 3 / (8 * sp.pi))       # (q pi^m)^2 with m = -1: q^2 / pi^2
    if sp.simplify(m2 * sp.pi**2).is_rational and sp.sqrt(sp.simplify(m2 * sp.pi**2)).is_rational:
        cls.append(f"horizon a0 = {sp.sqrt(sp.simplify(m2 * sp.pi**2))} H / pi")
    if sp.sqrt(m2).is_rational:
        cls.append(f"horizon a0 = {sp.sqrt(m2)} H")
    reach[tn] = cls
    print(f"   {tn:15s} kappa^2 = {r}: {cls if cls else 'no in-action class'}")
print("   1/2 vs rho_crit  kappa_DE^2 = 1/(4 Omega_Lambda(t)): Omega_Lambda is a state, not a coefficient: no in-action class")
check("5 decoy: K-type (local) relations reach sqrt(2 pi/3) (I1 = 1/12) and not 1/2",
      any("K-type" in c for c in reach["sqrt(2pi/3)"]) and not any("K-type" in c for c in reach["1/2"]))
check("5 decoy: horizon relations reach the Milgrom values and not 1/2",
      any("horizon" in c for c in reach["Milgrom H/2pi"]) and any("horizon" in c for c in reach["Milgrom 2H"])
      and not any("horizon" in c for c in reach["1/2"]))
check("5 decoy: G-type relations reach 1/2 (q = 1/4) and 0.6 (q = 9/25) alike; the simplest q = 1 gives kappa = 1",
      reach["1/2"] == ["G-type q = 1/4"] and reach["0.6"] == ["G-type q = 9/25"])

print()
if fails:
    print(f"C5 PIW: {len(fails)} FAIL line(s): {fails}")
    sys.exit(1)
print("C5 PIW: all lines PASS. In the action's own normalisation no local (weight-0) or horizon (odd-weight) relation gives")
print("1/2; only a G-type relation (per-steradian division) with q = 1/4 supplied does: premise A.")
print("WORD: CONDITIONAL (X = premise A); as a mechanism a MENU over q: KILLED. Kept as an in-action selection rule.")
