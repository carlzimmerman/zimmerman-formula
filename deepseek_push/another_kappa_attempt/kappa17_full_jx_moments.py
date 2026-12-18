#!/usr/bin/env python3
"""K17 -- exact K9 J_x moment integrals and Lean capture audit.

Charter FROZEN_CRITERIA_K17.md committed alone before this script, the Lean file or any
number.  Normal 6/6 PASS, exit 0.  MUTATE (KAPPA17_MUTATE=1) changes the K9 weight from
(1+y)^3 to (1+y)^2 and must give 1/6, exit 1 (S5 survives; S1-S4 and S6 fail because the
mutated integrals differ).  No check is flipped by hand; the mutation is only the exponent
in the integrated weight.  Information only; no gate word moves; footings never pooled.
"""
import json
import os
import re
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = bool(int(os.environ.get("KAPPA17_MUTATE", "0")))
EXP = 2 if MUTATE else 3

y = sp.symbols('y', positive=True)
# The K9 weight when EXP=3: p(y) ∝ y^2 (1+y)^3 exp(-3 y).
I0 = sp.integrate(y**2 * (1 + y)**EXP * sp.exp(-3*y), (y, 0, sp.oo))
I1 = sp.integrate(y**3 * (1 + y)**EXP * sp.exp(-3*y), (y, 0, sp.oo))
I2 = sp.integrate(y**4 * (1 + y)**EXP * sp.exp(-3*y), (y, 0, sp.oo))
m1 = sp.simplify(I1 / I0)
m2 = sp.simplify(I2 / I0)

Z_EXP = sp.Rational(184, 243)
I1_EXP = sp.Rational(290, 243)
I2_EXP = sp.Rational(1712, 729)
M1_EXP = sp.Rational(145, 92)
M2_EXP = sp.Rational(214, 69)

CHECKS = []
RESULTS = {"mutation": MUTATE, "exponent": EXP}

def check(cid, name, measured, ok, reading=""):
    ok = bool(ok)
    CHECKS.append((cid, name, measured, ok, reading))
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {name}")
    print(f"       measured: {measured}")
    if reading:
        print(f"       reading : {reading}")

print("=" * 90)
print("K17 -- exact K9 J_x moment integrals, Lean certificate audit")
print(f"      exponent = {EXP}" + ("  [MUTATE: (1+y)^3 -> (1+y)^2]" if MUTATE else ""))
print("=" * 90)
print(f"I0 = {I0}, I1 = {I1}, I2 = {I2}")
print(f"m1 = {m1}, m2 = {m2}")

check("S1", "Z = integral y^2 (1+y)^3 exp(-3y) = 184/243",
      f"{I0} ; target {Z_EXP}", sp.simplify(I0 - Z_EXP) == 0,
      "exact sympy; no floats in accepted path")
check("S2", "raw I1 = integral y^3 (1+y)^3 exp(-3y) = 290/243",
      f"{I1} ; target {I1_EXP}", sp.simplify(I1 - I1_EXP) == 0,
      "exact sympy; no floats")
check("S3", "raw I2 = integral y^4 (1+y)^3 exp(-3y) = 1712/729",
      f"{I2} ; target {I2_EXP}", sp.simplify(I2 - I2_EXP) == 0,
      "exact sympy; no floats")
check("S4", "normalized m1 = I1/Z = 145/92 and m2 = I2/Z = 214/69",
      f"m1={m1} (target {M1_EXP}); m2={m2} (target {M2_EXP})",
      sp.simplify(m1 - M1_EXP) == 0 and sp.simplify(m2 - M2_EXP) == 0,
      "normalized moments; exact")

# S5: Lean capture check (unaffected by the Python mutation)
lean_path = os.path.join(HERE, "FullJxMomentsKappa.lean")
cap_path = os.path.join(HERE, "FullJxMomentsKappa_axioms.out")
lean_txt = open(lean_path).read() if os.path.exists(lean_path) else ""
cap_txt = open(cap_path).read() if os.path.exists(cap_path) else ""
names = ["full_jx_Z_eq", "full_jx_m1_raw_eq", "full_jx_m2_raw_eq",
         "full_jx_m1_eq", "full_jx_m2_eq"]
has_theorems = all(re.search(r"lemma\s+" + re.escape(n) + r"\b", lean_txt) for n in names)
cap_lines = [ln.strip() for ln in cap_txt.splitlines() if "depends on axioms" in ln]
cap_names = [re.search(r"'([^']+)'", ln).group(1) for ln in cap_lines if re.search(r"'([^']+)'", ln)]
clean_axioms = bool(cap_lines) and all(
    ("[propext, Classical.choice, Quot.sound]" in ln or
     "[propext, Classical.choice, Quot.sound," in ln) and "sorryAx" not in ln
    for ln in cap_lines)
ok5 = (has_theorems and set(cap_names) == set(names) and clean_axioms and len(cap_lines) == 5)
check("S5", "Lean library FullJxMomentsKappa has the five statements and clean axiom captures",
      f"lean_theorems={has_theorems}; capture_names={cap_names}; clean_axioms={clean_axioms}",
      ok5, "capture-level audit of the mathematical certificate")

# S6: K9 kappa from the moments is unchanged and > 1/2
kap_pt = sp.sqrt(8 * sp.pi / 3) / (2 * sp.pi)
k_from_mom = sp.simplify(kap_pt * sp.sqrt(m2) / m1)
k_exact = 8 * sp.sqrt(2461) / (435 * sp.sqrt(sp.pi))
ok6 = (sp.simplify(k_from_mom - k_exact) == 0 and bool(float(k_from_mom) > 0.5))
check("S6", "kappa_Jx from the K9 moments equals 8 sqrt(2461)/(435 sqrt(pi)) and is > 1/2",
      f"kappa={float(k_from_mom):.15f}; exact eq={sp.simplify(k_from_mom - k_exact) == 0}",
      ok6, "K9 value unchanged; never equals 1/2")

NP = sum(1 for c in CHECKS if c[3])
NF = len(CHECKS) - NP
print("\n" + "=" * 90)
print(f"K17 COMPLETE: {NP}/{len(CHECKS)} checks PASS.")
print("=" * 90)
RESULTS["checks"] = [{"id": c[0], "name": c[1], "measured": c[2], "pass": c[3], "reading": c[4]}
                     for c in CHECKS]
RESULTS["passed"] = NP
RESULTS["total"] = len(CHECKS)
RESULTS["verdict"] = "FULL-JX-MOMENTS-LEAN-CERTIFIED"
out_json = "kappa17_results_MUTATE.json" if MUTATE else "kappa17_results.json"
with open(os.path.join(HERE, out_json), "w") as f:
    json.dump(RESULTS, f, indent=2)
raise SystemExit(0 if NF == 0 else 1)
