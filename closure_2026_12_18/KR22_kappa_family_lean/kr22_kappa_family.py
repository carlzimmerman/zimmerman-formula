#!/usr/bin/env python3
"""KR22 -- one-parameter kappa family computed and Lean capture audited.
Charter FROZEN_CRITERIA.md committed alone before this script/Lean file/number.
Normal 8/8 PASS exit 0.  MUTATE (KAPPA_KR22_MUTATE=1) sets alpha=2*pi (Unruh) and the
sphere footing f=Z/alpha; no check is flipped by hand.  Declared MUTATE 4/8 exit 1.
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
"""
import json, math, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = bool(int(os.environ.get("KAPPA_KR22_MUTATE", "0")))
pi = math.pi
Z = math.sqrt(8 * pi / 3)

ALPHA = 2 * pi if MUTATE else 1.0
F_SPHERE = Z / ALPHA  # normal: Z/1 = Z; mutant: Z/(2*pi)

CHECKS = []
RESULTS = {"mutation": MUTATE, "alpha": ALPHA, "f_sphere": F_SPHERE, "Z": Z}

def check(cid, name, measured, ok, reading=""):
    ok = bool(ok)
    CHECKS.append((cid, name, measured, ok, reading))
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {name}")
    print(f"       measured: {measured}")
    if reading:
        print(f"       reading : {reading}")

print("=" * 92)
print("KR22 -- one-parameter kappa family / critical-sphere footing")
print(f"      alpha = {ALPHA:.12f}  f_sphere = {F_SPHERE:.12f}" + ("  [MUTATE]" if MUTATE else ""))
print("=" * 92)

# kappa = alpha/2 from TVP-T + 3D Gaussian + Friedmann
kappa_tvp = ALPHA / 2
# sphere footing a0 = (cH/2)/f gives kappa = Z/(2f)
kappa_sph = Z / (2 * F_SPHERE)

ok0 = abs(kappa_tvp - 0.5) < 1e-12 and abs(ALPHA - 1.0) < 1e-12
check("C0", "selected TVP normalisation alpha=1 gives kappa=alpha/2=1/2",
      f"alpha={ALPHA:.12f}; kappa_tvp={kappa_tvp:.12f}", ok0,
      "alpha=1 is TVP-T; Unruh alpha=2pi gives kappa=pi")

check("C1", "alpha/2=1/2 iff alpha=1 at the selected alpha",
      f"alpha/2==1/2: {abs(ALPHA/2-0.5)<1e-12}; alpha==1: {abs(ALPHA-1)<1e-12}",
      (abs(ALPHA/2 - 0.5) < 1e-12) == (abs(ALPHA - 1) < 1e-12) and abs(ALPHA - 1) < 1e-12,
      "parametric identity alpha/2=1/2 <=> alpha=1")

unruh = (2 * pi) / 2
check("C2", "Unruh alpha=2pi gives kappa=pi",
      f"kappa(2pi)={unruh:.12f}; pi={pi:.12f}", abs(unruh - pi) < 1e-12,
      "Unruh matching is kappa=pi, not 1/2")

own = Z / 2
ok3 = abs(own - 1.44720250911654) < 1e-10 and abs(own - 0.5) > 0.5
check("C3", "critical sphere's own coefficient kappa=Z/2=1.447202509 (not 1/2)",
      f"Z/2={own:.12f}", ok3,
      "no a0:=g/Z footing; sphere alone does not give 1/2")

ok4 = abs(F_SPHERE - Z) < 1e-12 and abs(kappa_sph - 0.5) < 1e-12
check("C4", "sphere footing f=Z gives kappa=Z/(2f)=1/2",
      f"f={F_SPHERE:.12f}; Z={Z:.12f}; kappa_sph={kappa_sph:.12f}", ok4,
      "this is the a0:=g/Z identity, not independent support")

check("C5", "sphere f=1 gives kappa=Z/2 != 1/2",
      f"Z/2={Z/2:.12f}; != 1/2: {abs(Z/2-0.5)>0.5}", abs(Z/2 - 0.5) > 0.5,
      "the uniform critical sphere alone has kappa=1.4472")

ok6 = (abs(ALPHA / 2 - Z / (2 * F_SPHERE)) < 1e-12 and
       abs(kappa_tvp - 0.5) < 1e-12 and abs(kappa_sph - 0.5) < 1e-12)
check("C6", "selected pair alpha, f satisfies TVP=sphere and both equal 1/2",
      f"tvp={kappa_tvp:.12f}; sph={kappa_sph:.12f}", ok6,
      "equality holds at f=Z/alpha; at alpha=2pi it is pi, not 1/2")

# Lean capture audit
lean_txt = open(os.path.join(HERE, "KappaFamily.lean")).read()
cap_txt = open(os.path.join(HERE, "KappaFamily_axioms.out")).read()
names = ["kappa_alpha_family", "alpha_half_iff", "unruh_kappa_pi", "sphere_kappa_footing",
         "sphere_own_kappa", "sphere_own_kappa_ne_half", "tvp_sphere_match_iff"]
has = all(re.search(r"theorem\s+" + re.escape(n) + r"\b", lean_txt) for n in names)
lines = [ln.strip() for ln in cap_txt.splitlines() if "depends on axioms" in ln]
cap_names = [re.search(r"'([^']+)'", ln).group(1) for ln in lines if re.search(r"'([^']+)'", ln)]
clean = bool(lines) and all("[propext, Classical.choice, Quot.sound]" in ln and "sorryAx" not in ln for ln in lines)
ok7 = has and set(cap_names) == set(names) and clean and len(lines) == 7
check("C7", "Lean KappaFamily has the seven theorems and clean axiom captures",
      f"theorems={has}; capture_names={cap_names}; clean={clean}", ok7,
      "capture-level audit of the 7-theorem certificate")

NP = sum(1 for c in CHECKS if c[3]); NF = len(CHECKS) - NP
print("\n" + "=" * 92)
print(f"KR22 COMPLETE: {NP}/{len(CHECKS)} checks PASS.")
print("=" * 92)
RESULTS["checks"] = [{"id": c[0], "name": c[1], "measured": c[2], "pass": c[3], "reading": c[4]} for c in CHECKS]
RESULTS["passed"] = NP; RESULTS["total"] = len(CHECKS)
RESULTS["verdict"] = "KAPPA-FAMILY-LEAN-CERTIFIED" if not MUTATE else "MUTATED-4/8"
out = "kr22_results_MUTATE.json" if MUTATE else "kr22_results.json"
with open(os.path.join(HERE, out), "w") as f:
    json.dump(RESULTS, f, indent=2)
raise SystemExit(0 if NF == 0 else 1)
