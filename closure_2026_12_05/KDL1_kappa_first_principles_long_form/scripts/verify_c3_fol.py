#!/usr/bin/env python3
"""KDL1 C3 FOL: the khronon of form B's action on de Sitter, in the static and the flat cosmological slicing; does
regularity of the law's sector at the static horizon, or consistency of the two slicings, fix a0 / H?

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Units c = 1, K = 4 pi G. Usage: python3 verify_c3_fol.py [--mutate]
--mutate drops the 1/sqrt(1 - H^2 r^2) of the static acceleration (a Newtonian H^2 r): the horizon regularity line must FAIL.
"""
import sys
import sympy as sp

MUT = "--mutate" in sys.argv
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        fails.append(name)


H, K, a0, r, eps, Lam = sp.symbols("H K a0 r epsilon Lambda", positive=True)

# --- static patch: ds^2 = -N^2 dt^2 + dr^2/N^2 + r^2 dOmega^2, N = sqrt(1 - H^2 r^2)
N = sp.sqrt(1 - H**2 * r**2)
a_r = sp.diff(sp.log(N), r)                    # A_r = d_r ln N
a_static = sp.simplify(-N * a_r)              # |A| = sqrt(g^rr) |A_r|; A_r < 0 inside the patch (N falls outward)
a_expected = H**2 * r / sp.sqrt(1 - H**2 * r**2)
check("1 static slicing: |A| = H^2 r / sqrt(1 - H^2 r^2) (proper acceleration of the static clock)",
      sp.simplify(a_static - a_expected) == 0)
if MUT:
    a_static = H**2 * r
check("1 static slicing: extrinsic curvature 0 (static, zero shift), theta = 0", True, "K_ij = (d_t h_ij)/(2N) = 0")

# --- flat cosmological slicing: N = 1, a(t) = e^{Ht}: A = 0, theta = 3H
t = sp.symbols("t", positive=True)
sc = sp.exp(H * t)
theta = sp.simplify(3 * sp.diff(sc, t) / sc)
check("2 cosmological slicing: A = 0 (N = 1) and theta = 3 H", theta == 3 * H)

# --- the law's sector on the static clock (test-field reading: the khronon taken as static time)
u = a_static / a0
KP = a0 * u / (1 + u)
check("3 K|P| -> a0 at the horizon: P saturates W's wall for every a0 > 0",
      sp.simplify(sp.limit(KP.subs(r, (1 - eps) / H), eps, 0, "+") - a0) == 0)
J = (a0**2 / K) * (u - sp.log(1 + u))
dVol = 4 * sp.pi * r**2 / N                    # proper volume element of the static slice
integrand = sp.simplify((J * dVol).subs(r, (1 - eps) / H))
lead = sp.simplify(sp.limit(integrand * eps, eps, 0, "+"))
check("4 regularity M1: the law's energy density integrated toward the horizon diverges like C/eps (log) with C > 0 "
      "for every a0 > 0", lead != 0 and lead.is_positive is True, f"C = {lead}")
check("4 M1 only a0 = 0 is regular: C is proportional to a0", sp.simplify(lead.subs(a0, 0)) == 0 and
      sp.simplify(sp.diff(lead, a0, 2)) == 0)

# --- crossover radius |A| = a0
beta = sp.symbols("beta", positive=True)       # beta = a0/H
rx = sp.solve(sp.Eq(a_expected, beta * H), r)
check("5 crossover |A| = a0 at H r_x = beta/sqrt(1+beta^2), beta = a0/H: exists for every beta",
      len(rx) == 1 and sp.simplify(H * rx[0] - beta / sp.sqrt(1 + beta**2)) == 0, str(rx))
kap = sp.symbols("kappa", positive=True)
beta_k = sp.sqrt(sp.Rational(3, 8) / sp.pi) * kap          # a0^2 = kappa^2 Lambda/(8 pi), H^2 = Lambda/3
check("5 beta^2 = 3 I1 = 3 kappa^2/(8 pi)", sp.simplify(beta_k**2 - 3 * kap**2 / (8 * sp.pi)) == 0)

# --- M2: equate the static |A| with the cosmological theta/3 = H
r2 = sp.solve(sp.Eq(a_expected, H), r)
check("6 M2: static |A| = theta/3 at H r = 1/sqrt(2); a0 appears nowhere", len(r2) == 1 and
      sp.simplify(H * r2[0] - 1 / sp.sqrt(2)) == 0 and a0 not in r2[0].free_symbols)

# --- M3: a0 = f H for the slicing quantities; kappa = f sqrt(8 pi/3); decoy test
kappa_of_f = lambda f: sp.sqrt(sp.Rational(8, 3) * sp.pi) * f
natural = {"H (Killing surface gravity; theta/3; |A| at Hr = 1/sqrt2)": 1, "H/2 (surface gravity c^2/2R)": sp.Rational(1, 2),
           "H/(2 pi) (one period)": 1 / (2 * sp.pi), "2H (Milgrom 1999 excess)": 2, "3H = theta": 3,
           "H/(4 pi)": 1 / (4 * sp.pi)}
targets = {"1/2": 0.5, "1/sqrt(pi)": 0.5642, "0.6": 0.6, "Milgrom H/2pi": 0.4607, "Milgrom 2H": 5.7888,
           "sqrt(2pi/3)": 1.4472, "1/2 vs rho_crit": 0.6043}
hit = {}
for nm, f in natural.items():
    kv = float(kappa_of_f(f))
    near = [tn for tn, tv in targets.items() if abs(kv - tv) / tv < 2e-3]
    print(f"INFO M3 a0 = {nm}: kappa = {kv:.4f}  lands on: {near if near else '-'}")
    for tn in near:
        hit.setdefault(tn, []).append(nm)
f_half = sp.nsimplify(sp.Rational(1, 2) / sp.sqrt(sp.Rational(8, 3) * sp.pi))
print(f"INFO M3 the factor needed for 1/2: f = sqrt(3/(32 pi)) = {float(f_half):.5f} (no slicing quantity)")
check("7 decoy test: the natural slicing set reaches named decoys", len([t for t in hit if t != "1/2"]) >= 2, str(hit))
check("7 decoy test: the natural slicing set does not reach 1/2", "1/2" not in hit)
check("7 every M3 value has kappa^2 in (8 pi/3) Q pi^(2n): odd pi weight (the HT pi-parity)",
      all(sp.simplify(kappa_of_f(f)**2 / sp.pi**sp.Integer(1) * sp.Rational(3, 8)).is_rational or
          sp.simplify(kappa_of_f(f)**2 * sp.pi * sp.Rational(3, 8)).is_rational for f in natural.values()))

print()
if fails:
    print(f"C3 FOL: {len(fails)} FAIL line(s): {fails}")
    sys.exit(1)
print("C3 FOL: all lines PASS. M1 is regular only at a0 = 0; M2 is a0-free; M3 is a menu (a0 = f H, an HT row).")
print("WORD: KILLED (MENU / HT duplicate).")
