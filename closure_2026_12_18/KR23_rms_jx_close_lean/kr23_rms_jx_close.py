#!/usr/bin/env python3
"""KR23 -- full-Jx RMS-matched kappa close value.
Charter FROZEN_CRITERIA.md committed alone before this script/Lean file/number.
Normal 6/6 PASS exit 0.  MUTATE (KAPPA_KR23_MUTATE=1) changes the recurrence
coefficient B from 4 to 3; no check is flipped by hand.  Declared MUTATE 2/6 exit 1.
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
"""
import json, math, os, re
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = bool(int(os.environ.get("KAPPA_KR23_MUTATE", "0")))
pi = math.pi
Z = math.sqrt(8 * pi / 3)

# Recurrence c E[y^2] = A + B E[y]; true full-Jx values A=3, B=4.
A = 3.0
B = 3.0 if MUTATE else 4.0

C_LO, C_HI = 6.608554, 6.608555
C_STAR = 6.60855434170964

def moments(c):
    def f(n):
        return lambda y: y**n * (1 + y)**c * math.exp(-c * y)
    Zc = quad(f(2), 0, math.inf, epsabs=1e-13, epsrel=1e-13)[0]
    I1 = quad(f(3), 0, math.inf, epsabs=1e-13, epsrel=1e-13)[0]
    I2 = quad(f(4), 0, math.inf, epsabs=1e-13, epsrel=1e-13)[0]
    return Zc, I1 / Zc, I2 / Zc

CHECKS = []
RESULTS = {"mutation": MUTATE, "A": A, "B": B, "C_STAR": C_STAR}

def check(cid, name, measured, ok, reading=""):
    ok = bool(ok)
    CHECKS.append((cid, name, measured, ok, reading))
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {name}")
    print(f"       measured: {measured}")
    if reading:
        print(f"       reading : {reading}")

print("=" * 92)
print("KR23 -- full-Jx RMS-matched kappa close value")
print(f"      recurrence A={A:.1f} B={B:.1f}  c*={C_STAR:.12f}" + ("  [MUTATE]" if MUTATE else ""))
print("=" * 92)

Zc, m, q = moments(C_STAR)

# S1 recurrence residual with selected A,B
res = abs(C_STAR * q - (A + B * m))
check("S1", "recurrence c*E[y^2] = A + B E[y] at c*",
      f"c*q={C_STAR*q:.12f}; A+B*m={A+B*m:.12f}; |res|={res:.3e}", res < 1e-10,
      "integration by parts gives A=3,B=4 for p_c ~ y^2(1+y)^c e^{-cy}")

# S2 m=(c-A)/B from q=1
m_pred = (C_STAR - A) / B
check("S2", "RMS-matched mean m=(c-A)/B equals quadrature m",
      f"m_quad={m:.12f}; m_pred={m_pred:.12f}; diff={abs(m-m_pred):.3e}", abs(m - m_pred) < 1e-10,
      "q=1 plus recurrence fixes mean")

# S3 numerical kappa vs exact formula
kappa_num = (Z / (2 * pi)) * math.sqrt(q) / m
kappa_formula = math.sqrt(2 / (3 * pi)) * B / (C_STAR - A)
diff3 = abs(kappa_num - kappa_formula)
check("S3", "numeric kappa equals sqrt(2/(3pi))*B/(c-A)",
      f"kappa_num={kappa_num:.12f}; formula={kappa_formula:.12f}; diff={diff3:.3e}", diff3 < 1e-10,
      "exact squared identity kappa^2=32/(3pi(c-3)^2) at A=3,B=4")

# S4 root bracket signs of q-1
_, _, q_lo = moments(C_LO)
_, _, q_hi = moments(C_HI)
ok4 = (q_lo - 1) > 0 and (q_hi - 1) < 0
check("S4", "q=1 bracket: q(6.608554)>1 and q(6.608555)<1",
      f"q_lo-1={(q_lo-1):.3e}; q_hi-1={(q_hi-1):.3e}", ok4,
      "astra day17 rational enclosure independently brackets the root")

# S5 bracket 0.5106<kappa<0.5107 using selected formula
ok5 = 0.5106 < kappa_formula < 0.5107
check("S5", "0.5106 < kappa < 0.5107 and kappa>1/2",
      f"kappa={kappa_formula:.12f}; kappa-1/2={kappa_formula-0.5:.12f}", ok5,
      "Lean rms_jx_kappa_bracket / rms_jx_close_to_half certify this consequence")

# S6 Lean capture audit
lean_txt = open(os.path.join(HERE, "RmsJxKappa.lean")).read()
cap_txt = open(os.path.join(HERE, "RmsJxKappa_axioms.out")).read()
names = ["rms_jx_kappa_sq", "rms_jx_kappa_pos", "rms_jx_kappa_bracket", "rms_jx_close_to_half"]
has = all(re.search(r"theorem\s+" + re.escape(n) + r"\b", lean_txt) for n in names)
lines = [ln.strip() for ln in cap_txt.splitlines() if "depends on axioms" in ln]
cap_names = [re.search(r"'([^']+)'", ln).group(1) for ln in lines if re.search(r"'([^']+)'", ln)]
clean = bool(lines) and all("[propext, Classical.choice, Quot.sound]" in ln and "sorryAx" not in ln for ln in lines)
ok6 = has and set(cap_names) == set(names) and clean and len(lines) == 4
check("S6", "Lean RmsJxKappa has the four theorems and clean captures",
      f"theorems={has}; capture_names={cap_names}; clean={clean}", ok6,
      "capture-level audit of the 4-theorem certificate")

NP = sum(1 for c in CHECKS if c[3]); NF = len(CHECKS) - NP
print("\n" + "=" * 92)
print(f"KR23 COMPLETE: {NP}/{len(CHECKS)} checks PASS.")
print("=" * 92)
RESULTS["checks"] = [{"id": c[0], "name": c[1], "measured": c[2], "pass": c[3], "reading": c[4]} for c in CHECKS]
RESULTS["passed"] = NP; RESULTS["total"] = len(CHECKS)
RESULTS["verdict"] = "RMS-JX-CLOSE-LEAN-CERTIFIED" if not MUTATE else "MUTATED-2/6"
out = "kr23_results_MUTATE.json" if MUTATE else "kr23_results.json"
with open(os.path.join(HERE, out), "w") as f:
    json.dump(RESULTS, f, indent=2)
raise SystemExit(0 if NF == 0 else 1)
