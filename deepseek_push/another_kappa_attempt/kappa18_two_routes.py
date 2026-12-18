#!/usr/bin/env python3
"""K18 -- the TVP Gaussian route and the critical-sphere route to kappa = 1/2 are the same
algebraic coefficient.

Charter FROZEN_CRITERIA_K18.md committed alone before this script, the Lean file or any number.
Normal 6/6 PASS exit 0.  MUTATE (KAPPA18_MUTATE=1) replaces the thermal factor 1/(2*pi) by
1/(4*pi) in the Python checks; no check is flipped by hand.  Declared result: 2/6, exit 1
(S2 sphere identity and S5 Lean capture survive; S1, S3, S4, S6 fail).  Information only; no gate
word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
"""
import json
import os
import re
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = bool(int(os.environ.get("KAPPA18_MUTATE", "0")))
T_DEN = 4 if MUTATE else 2  # thermal factor: 1/(T_DEN*pi)

pi = sp.pi
Z = sp.sqrt(8 * pi / 3)       # Friedmann Z (== cH/(c sqrt(G rho)))
Zfoot = 2 * Z                  # the record's Z = 2 sqrt(8 pi/3)
M_ratio = sp.sqrt(3 * pi / 8)  # 3D Gaussian M2/M1 = pi/Z

CHECKS = []
RESULTS = {"mutation": MUTATE, "thermal_denominator": T_DEN}

def check(cid, name, measured, ok, reading=""):
    ok = bool(ok)
    CHECKS.append((cid, name, measured, ok, reading))
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {name}")
    print(f"       measured: {measured}")
    if reading:
        print(f"       reading : {reading}")

print("=" * 90)
print("K18 -- two exact routes to kappa = 1/2: TVP Gaussian vs critical sphere")
print(f"      thermal denominator = {T_DEN}" + ("  [MUTATE: 2*pi -> 4*pi]" if MUTATE else ""))
print("=" * 90)
print(f"Z = {Z} = {float(Z):.15f}; Zfoot = {Zfoot} = {float(Zfoot):.15f}")
print(f"M2/M1 = {M_ratio} = {float(M_ratio):.15f}")

# S1: thermal factor identity
lhs1 = (1 / (T_DEN * pi)) * M_ratio
rhs1 = 1 / (2 * Z) if T_DEN == 2 else 1 / (T_DEN * pi) * M_ratio
# normal check compares to the exact sphere coefficient 1/(2Z); under MUTATE it must fail naturally
target1 = 1 / (2 * Z)
check("S1", "(1/(2 pi))*sqrt(3 pi/8) = 1/(2 sqrt(8 pi/3))",
      f"lhs={sp.simplify(lhs1)} ({float(lhs1):.15f}); target={float(target1):.15f}",
      sp.simplify(lhs1 - target1) == 0,
      "exact thermal x Gaussian coefficient = 1/(2Z); Z=sqrt(8pi/3)")

# S2: sphere identity (mutation-independent)
lhs2 = (4 * pi / 3) * (3 / (8 * pi))
check("S2", "critical-sphere surface gravity factor (4 pi/3)(3/(8 pi)) = 1/2",
      f"value={sp.simplify(lhs2)}", sp.simplify(lhs2 - sp.Rational(1, 2)) == 0,
      "Einstein 8pi against sphere 4pi/3; independent of the mutation")

# S3: TVP kappa product
kappa_pt = Z / (T_DEN * pi)
tvp_kappa = sp.simplify(kappa_pt * M_ratio)
check("S3", "(sqrt(8 pi/3)/(2 pi))*sqrt(3 pi/8) = 1/2",
      f"tvp_kappa={tvp_kappa} ({float(tvp_kappa):.15f})",
      sp.simplify(tvp_kappa - sp.Rational(1, 2)) == 0,
      "TVP route: kappa_PT times 3D Gaussian moment ratio")

# S4: the two route coefficients coincide
sphere_kappa = sp.simplify(lhs2)
check("S4", "TVP route coefficient equals critical-sphere route coefficient",
      f"tvp={sp.simplify(tvp_kappa)}; sphere={sphere_kappa}",
      sp.simplify(tvp_kappa - sphere_kappa) == 0,
      "the two algebraic routes are the same number, not two fits")

# S5: Lean capture (mutation-independent)
lean_path = os.path.join(HERE, "TwoRoutesKappa.lean")
cap_path = os.path.join(HERE, "TwoRoutesKappa_axioms.out")
lean_txt = open(lean_path).read() if os.path.exists(lean_path) else ""
cap_txt = open(cap_path).read() if os.path.exists(cap_path) else ""
names = ["tvp_moment_to_sphere", "gaussian_ratio_eq_pi_over_Z", "tvp_kappa_half",
         "sphere_kappa_half", "two_routes_kappa_equal"]
has_thm = all(re.search(r"lemma\s+" + re.escape(n) + r"\b", lean_txt) for n in names)
cap_lines = [ln.strip() for ln in cap_txt.splitlines() if "depends on axioms" in ln]
cap_names = [re.search(r"'([^']+)'", ln).group(1) for ln in cap_lines if re.search(r"'([^']+)'", ln)]
clean = bool(cap_lines) and all("[propext, Classical.choice, Quot.sound]" in ln and "sorryAx" not in ln
                                 for ln in cap_lines)
ok5 = has_thm and set(cap_names) == set(names) and clean and len(cap_lines) == 5
check("S5", "Lean library TwoRoutesKappa has the five theorems and clean axiom captures",
      f"theorems={has_thm}; capture_names={cap_names}; clean={clean}", ok5,
      "capture-level audit of the exact algebra certificate")

# S6: exact equivalence and non-hit of the coefficient-free GHY reading
ghy = Z / (2 * pi)
ok6 = (sp.simplify(tvp_kappa - sp.Rational(1, 2)) == 0 and
       sp.simplify(ghy - sp.Rational(1, 2)) != 0 and
       sp.simplify(M_ratio - pi / Z) == 0)
check("S6", "equivalence holds and differs from GHY; M2/M1 = pi/Z",
      f"tvp={sp.simplify(tvp_kappa)}; GHY={float(ghy):.12f}; M2/M1-pi/Z={sp.simplify(M_ratio - pi/Z)}",
      ok6, "1/2 is the shared sphere factor; GHY 0.460659 is the coefficient-free rival")

NP = sum(1 for c in CHECKS if c[3])
NF = len(CHECKS) - NP
print("\n" + "=" * 90)
print(f"K18 COMPLETE: {NP}/{len(CHECKS)} checks PASS.")
print("=" * 90)
RESULTS["checks"] = [{"id": c[0], "name": c[1], "measured": c[2], "pass": c[3], "reading": c[4]}
                     for c in CHECKS]
RESULTS["passed"] = NP
RESULTS["total"] = len(CHECKS)
RESULTS["verdict"] = "TWO-ROUTES-SAME-COEFFICIENT"
out_json = "kappa18_results_MUTATE.json" if MUTATE else "kappa18_results.json"
with open(os.path.join(HERE, out_json), "w") as f:
    json.dump(RESULTS, f, indent=2)
raise SystemExit(0 if NF == 0 else 1)
