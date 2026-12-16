#!/usr/bin/env python3
"""ANOTHER_KAPPA -- the statistical-moment (P-G) attempt at the law's kappa, and the
rational / pi-power obstruction.

Lane deepseek_push/another_kappa_attempt. FROZEN_CRITERIA.md committed alone before this file.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41, L* FITTED; footings
never pooled.

What this script checks (each prints measured value and threshold separately):
  C1  dictionary and footings (both reproduce the record's a0)
  C2  target N* = 1/(2 Z) = sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt(pi))
  C3  rational-count obstruction: no rational N gives N Z = 1/2
  C4  pi-power classification: N = alpha pi^m with alpha algebraic -> only m = -1/2, alpha^2 = 3/32
  C5  Gaussian moments by quadrature (epsabs=0) vs exact
  C6  landing identity a_T * R_3 = (1/2) c sqrt(G rho) (sympy residual + both footings)
  C7  dimension census d = 1..6: only d = 3 lands on 1/2 exactly
  C8  alternative standard distributions / variance-mean reading
  C9  independence from kappa_law (0.4) and the declared MUTATE (d = 2 flips the landing)
  C10 empirical window from the record's two kappa measurements
  C11 record census (named committed files): is the 3D-Gaussian moment reading already there?

MUTATE: KAPPA3_MUTATE=1 flips the landing dimension to d = 2; the landing check must FAIL
(declared expectation), so the run exits 1.
"""
import json
import math
import os
import re
import sys

import numpy as np
import sympy as sp
from scipy import integrate

MUT = os.environ.get("KAPPA3_MUTATE", "0") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))

RES, NP, NF = [], 0, 0


def chk(name, measured, ok, reading=""):
    global NP, NF
    ok = bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    print(f"         measured: {measured}")
    if reading:
        print(f"         reading : {reading}")
    RES.append({"name": name, "measured": str(measured), "pass": ok, "reading": reading})
    if ok:
        NP += 1
    else:
        NF += 1
    return ok


# ---------------------------------------------------------------------------------------------
# constants (record's A0_PREFACTOR charter)
# ---------------------------------------------------------------------------------------------
c_num = 299792458.0
G_num = 6.67430e-11
Mpc = 3.0856775814913673e22
H0_s = 67400.0 / Mpc
Om_can = 0.6847
Om_alt = 1.0
record_a0 = {"canonical": 9.360324825027976e-11, "alt": 1.1312035414413022e-10}

c, G, rho, H, kappa_law = sp.symbols("c_l G_N rho_L H_L kappa_law", positive=True)
pi = sp.pi

print("=" * 100)
print("ANOTHER_KAPPA -- statistical-moment (P-G) attempt and rational / pi-power obstruction")
print(f"mode: {'MUTATE (d=2 landing flipped; declared FAIL expected)' if MUT else 'normal'}")
print("=" * 100)

# ---------------------------------------------------------------------------------------------
# C1 dictionary and footings
# ---------------------------------------------------------------------------------------------
print("\n--- C1 dictionary and footings ---")
H_from_rho = sp.sqrt(8 * pi * G * rho / 3)
Z_expr = sp.sqrt(8 * pi / 3)
Z_def_sq = sp.simplify((c * H_from_rho / (c * sp.sqrt(G * rho)))**2 - Z_expr**2)
chk("C1a Z = c H / (c sqrt(G rho)) = sqrt(8 pi/3)",
    f"Z = {Z_expr} = {float(Z_expr):.12f}; square residual = {Z_def_sq}",
    Z_def_sq == 0 and float(Z_expr) > 0,
    "Friedmann normalisation H^2 = 8 pi G rho / 3")

aT_expr = c * H_from_rho / (2 * pi)
aT_alt = c**2 / (2 * pi * (c / H_from_rho))
chk("C1b a_T = c H/(2 pi) = c^2/(2 pi L_dS)",
    f"a_T = {sp.simplify(aT_expr)}; alt form residual = {sp.simplify(aT_expr - aT_alt)}",
    sp.simplify(aT_expr - aT_alt) == 0 and sp.simplify(aT_expr / (c * sp.sqrt(G * rho)) - sp.sqrt(8 * pi / 3) / (2 * pi)) == 0,
    "thermal acceleration; kappa_PT = Z/(2 pi) = sqrt(8 pi / 3)/(2 pi) = 0.460659")

foot = {}
for name, om in (("canonical", Om_can), ("alt", Om_alt)):
    Hl = H0_s * math.sqrt(om)
    rl = 3 * Hl**2 / (8 * math.pi * G_num)
    a0 = 0.5 * c_num * math.sqrt(G_num * rl)
    aT = c_num * Hl / (2 * math.pi)
    foot[name] = {"Omega": om, "H_Lam": Hl, "rho_Lam": rl, "a0": a0, "a_T": aT,
                  "rel_to_record": abs(a0 - record_a0[name]) / record_a0[name]}
    print(f"    {name:9s}: H_lam {Hl:.9e}  rho {rl:.9e}  a0 {a0:.9e}  a_T {aT:.9e}  "
          f"a0/aT {a0/aT:.9f}  rel to record {foot[name]['rel_to_record']:.2e}")
chk("C1c both footings reproduce the record's a0 (rel err < 1e-9)",
    ", ".join(f"{k}: {v['rel_to_record']:.2e}" for k, v in foot.items()),
    all(v["rel_to_record"] < 1e-9 for v in foot.values()))

# ---------------------------------------------------------------------------------------------
# C2 target
# ---------------------------------------------------------------------------------------------
print("\n--- C2 the target N* ---")
Z_num = math.sqrt(8 * math.pi / 3)
Nstar = 1.0 / (2 * Z_num)
Nstar_forms = sp.sqrt(3 / (32 * sp.pi))
Nstar_alt = sp.sqrt(6) / (8 * sp.sqrt(sp.pi))
chk("C2a N* = 1/(2 Z) = sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt(pi))",
    f"N* = {Nstar:.15f}; sympy diff1 = {sp.simplify(Nstar_forms - Nstar_alt)}, "
    f"N*^2 = {sp.simplify(Nstar_forms**2)}",
    sp.simplify(Nstar_forms - Nstar_alt) == 0 and sp.simplify(Nstar_forms**2 - sp.Rational(3, 32) / sp.pi) == 0
    and abs(float(Nstar_forms) - Nstar) < 1e-15,
    "minimal relation: 32 pi N^2 - 3 = 0 (N algebraic of degree 2 over Q(pi))")

# ---------------------------------------------------------------------------------------------
# C3 rational-count obstruction
# ---------------------------------------------------------------------------------------------
print("\n--- C3 rational-count obstruction ---")
p, q = sp.symbols("p_s q_s", positive=True)
Nrat = p / q
# N*Z = 1/2  <=>  (p/q)^2 * (8 pi/3) = 1/4  <=>  pi = 3 q^2 / (32 p^2)
pi_implied = sp.Rational(3, 32) * q**2 / p**2
sq_res = sp.simplify((Nrat**2 * (8 * pi / 3) - sp.Rational(1, 4)).subs(pi, pi_implied))
chk("C3a exact implication: if (p/q) Z = 1/2 then pi = 3 q^2/(32 p^2) (rational)",
    f"substitution residual = {sq_res}", sq_res == 0,
    "contradiction with Lin(emann)/irrational_pi: pi is irrational, RHS is rational")

best = (1e9, None)
for pp in range(1, 61):
    for qq in range(1, 61):
        kap = (pp / qq) * Z_num
        gap = abs(kap - 0.5)
        if gap < best[0]:
            best = (gap, (pp, qq))
chk("C3b rational grid p/q in 1..60: no hit on 1/2 (threshold gap > 1e-6)",
    f"closest p/q = {best[1][0]}/{best[1][1]}, |kappa - 1/2| = {best[0]:.3e}",
    best[0] > 1e-6,
    "closest in the p/q <= 60 grid is 9/52 -> kappa 0.500955 (gap 9.5e-4); 1/6 gives 0.482401 (Verlinde 1/6)")

# ---------------------------------------------------------------------------------------------
# C4 pi-power classification
# ---------------------------------------------------------------------------------------------
print("\n--- C4 pi-power classification: N = alpha pi^m, alpha algebraic ---")
rows = []
okC4 = True
for k in range(-6, 7):
    m = sp.Rational(k, 2)
    alpha2 = sp.Rational(3, 32) / sp.pi ** (2 * m + 1)
    # alpha^2 is rational iff the exponent 2m+1 is zero (pi transcendental)
    is_rat = (2 * m + 1 == 0)
    a2float = float(alpha2)
    alpha_val = math.sqrt(abs(a2float))
    rows.append((str(m), str(sp.simplify(alpha2)), is_rat, a2float, alpha_val))
    if is_rat and m != sp.Rational(-1, 2):
        okC4 = False
    if (not is_rat) and m == sp.Rational(-1, 2):
        okC4 = False
for r in rows:
    print(f"    m = {r[0]:>5s}  alpha^2 = {r[1]:>24s}  rational={r[2]}  float={r[3]:.6g}")
chk("C4 unique admissible pair among half-integer m in [-3,3]: m = -1/2, alpha^2 = 3/32",
    "m=-1/2 -> alpha^2 = 3/32 (rational); every other m has alpha^2 = rational/pi^(nonzero) -> irrational (pi transcendental)",
    okC4 and sp.simplify(3 / (32 * sp.pi ** 0) - sp.Rational(3, 32)) == 0,
    "so N = sqrt(3/32) pi^(-1/2) = sqrt(6)/(8 sqrt(pi)): every successful derivation carries 1/sqrt(pi)")

# ---------------------------------------------------------------------------------------------
# C5 Gaussian moments (quadrature, epsabs=0) vs exact
# ---------------------------------------------------------------------------------------------
print("\n--- C5 3D Gaussian moments (standard normal, unit dispersion) ---")
norm3 = (2 * math.pi) ** (-1.5)
E1, err1 = integrate.quad(lambda r: r * 4 * math.pi * r**2 * norm3 * math.exp(-r**2 / 2), 0, np.inf,
                          epsabs=0, epsrel=1e-13)
E2, err2 = integrate.quad(lambda r: r**2 * 4 * math.pi * r**2 * norm3 * math.exp(-r**2 / 2), 0, np.inf,
                          epsabs=0, epsrel=1e-13)
exact1 = math.sqrt(8 / math.pi)
exact2 = 3.0
R3 = math.sqrt(exact2) / exact1
R3_exact = math.sqrt(3 * math.pi / 8)
print(f"    E[R]   quadrature {E1:.15f}  exact sqrt(8/pi) {exact1:.15f}  rel {abs(E1-exact1)/exact1:.2e}")
print(f"    E[R^2] quadrature {E2:.15f}  exact 3           {exact2:.15f}  rel {abs(E2-exact2)/exact2:.2e}")
print(f"    R3 = sqrt(E[R^2])/E[R] = {R3:.15f}  exact sqrt(3 pi/8) = {R3_exact:.15f}  rel {abs(R3-R3_exact)/R3_exact:.2e}")
chk("C5 Gaussian moments and R3 = sqrt(3 pi/8) (quadrature rel err < 1e-10)",
    f"|E1-exact|/exact {abs(E1-exact1)/exact1:.2e}, |E2-exact|/exact {abs(E2-exact2)/exact2:.2e}, "
    f"|R3-exact|/exact {abs(R3-R3_exact)/R3_exact:.2e}",
    abs(E1 - exact1) / exact1 < 1e-10 and abs(E2 - exact2) / exact2 < 1e-10 and abs(R3 - R3_exact) / R3_exact < 1e-10,
    "quad epsabs=0 per the lane-pitfall rule; gamma-integrals exact: E[R] = 4 pi (2 pi)^-3/2 * 2")

# ---------------------------------------------------------------------------------------------
# C6 landing identity
# ---------------------------------------------------------------------------------------------
print("\n--- C6 landing identity ---")
landing = sp.simplify(aT_expr * sp.sqrt(3 * sp.pi / 8) - c * sp.sqrt(G * rho) / 2)
chk("C6a sympy: a_T * sqrt(3 pi/8) = (1/2) c sqrt(G rho)",
    f"residual = {landing}", landing == 0,
    "kappa = a0/(c sqrt(G rho)) = 1/2 exactly; no chosen constant")

R_d_mut = sp.sqrt(sp.Rational(2, 2)) * sp.gamma(sp.Rational(2, 2)) / sp.gamma(sp.Rational(3, 2))  # d=2 Rayleigh ratio
R_use = R_d_mut if MUT else sp.sqrt(3 * sp.pi / 8)
landing_mut = sp.simplify(aT_expr * R_use - c * sp.sqrt(G * rho) / 2)
# numeric footings
land_ok = True
for name in foot:
    a_land = foot[name]["a_T"] * (float(R_use))
    rel = abs(a_land - foot[name]["a0"]) / foot[name]["a0"]
    print(f"    {name:9s}: a_T*R = {a_land:.9e} vs a0 {foot[name]['a0']:.9e}  rel {rel:.2e}")
    land_ok = land_ok and (rel < 1e-9)
chk("C6b landings on both footings (rel err < 1e-9)",
    f"symbolic residual = {landing_mut}; numerical rel errors < 1e-9 check = {land_ok}",
    landing_mut == 0 and land_ok,
    "normal: exact on both footings; MUTATE: d=2 -> residual nonzero, must FAIL")

# ---------------------------------------------------------------------------------------------
# C7 dimension census
# ---------------------------------------------------------------------------------------------
print("\n--- C7 dimension census: d-dimensional Gaussian rms/mean ---")
kappas = {}
okC7 = True
for d in range(1, 7):
    Rd = sp.sqrt(sp.Rational(d, 2)) * sp.gamma(sp.Rational(d, 2)) / sp.gamma(sp.Rational(d + 1, 2))
    kd = sp.simplify(Rd * sp.sqrt(8 * sp.pi / 3) / (2 * sp.pi))
    is_half = sp.simplify(kd**2 - sp.Rational(1, 4)) == 0
    kappas[d] = (Rd, kd, is_half)
    print(f"    d={d}: R_d = {sp.simplify(Rd)} = {float(Rd):.9f}   kappa_d = {float(kd):.9f}   "
          f"kappa_d^2 - 1/4 = {sp.simplify(kd**2 - sp.Rational(1,4))}   equals 1/2 exactly: {is_half}")
    if is_half and d != 3:
        okC7 = False
    if (not is_half) and d == 3:
        okC7 = False
chk("C7 only d = 3 equals 1/2 exactly; sign of kappa_d - 1/2 crosses at d = 3",
    "; ".join(f"d={d}: {float(kappas[d][1]):.6f}" for d in range(1, 7)),
    okC7,
    "d=1 -> 1/sqrt(3)=0.577350, d=2 -> 0.519798, d=3 -> 0.5, d=4 -> 0.490070, d=5 -> 0.484123, d=6 -> 0.480169")

# ---------------------------------------------------------------------------------------------
# C8 alternative standard distributions and variance-mean reading
# ---------------------------------------------------------------------------------------------
print("\n--- C8 alternative distributions (ratio rms/mean x a_T) ---")
alts = [
    ("1D half-normal", sp.sqrt(sp.pi / 2), "rms/mean of |N(0,1)|"),
    ("2D Rayleigh", 2 / sp.sqrt(sp.pi), "rms/mean of chi_2"),
    ("3D Maxwell", sp.sqrt(3 * sp.pi / 8), "rms/mean of chi_3"),
    ("exponential magnitude", sp.sqrt(2), "rms/mean of Exp(1)"),
]
okC8 = True
for nm, R, note in alts:
    kd = sp.simplify(R * sp.sqrt(8 * sp.pi / 3) / (2 * sp.pi))
    is_half = sp.simplify(kd - sp.Rational(1, 2)) == 0
    print(f"    {nm:24s}: R = {R} -> kappa = {sp.simplify(kd)} = {float(kd):.9f}  exact 1/2: {is_half}  ({note})")
    if is_half and nm != "3D Maxwell":
        okC8 = False
    if (not is_half) and nm == "3D Maxwell":
        okC8 = False
var_mean = sp.Rational(3, 1) / sp.sqrt(8 / sp.pi) * (1 / sp.pi)  # (E[R^2]/E[R]) * (1/pi)? see printout
# E[R^2]/E[R] = 3 sqrt(pi/8); in units of a_T = E[R] gives factor 3/(8/pi) = 3 pi/8
vm = sp.simplify(sp.Rational(3, 1) / (8 / sp.pi))
print(f"    variance-mean reading: E[R^2]/E[R] = 3/sqrt(8/pi) = {float(sp.sqrt(9*sp.pi/8)):.9f}; "
      f"E[R^2]/E[R]^2 = {sp.simplify(vm)} (= 3 pi/8), not 1/2 or 1")
chk("C8 among these standard distributions only the 3D Maxwellian lands on 1/2",
    "1D half-normal -> 1/sqrt(3)=0.577350; 2D Rayleigh -> 0.519798; 3D Maxwell -> 1/2; exponential -> 0.651470; variance-mean factor 3 pi/8 = 1.17810",
    okC8 and sp.simplify(vm - sp.Rational(3, 8) * sp.pi) == 0,
    "the variance-mean reading (a0-line as Var = a0 Mean) is a different object and gives 3 pi/8, not 1/2")

# ---------------------------------------------------------------------------------------------
# C9 independence / MUTATE
# ---------------------------------------------------------------------------------------------
print("\n--- C9 independence test (kappa_law = 0.4) ---")
pred_symbolic = sp.sqrt(3 * sp.pi / 8) * sp.sqrt(8 * sp.pi / 3) / (2 * sp.pi) if not MUT else R_d_mut * sp.sqrt(8 * sp.pi / 3) / (2 * sp.pi)
# expression must not contain kappa_law
free = pred_symbolic.free_symbols
has_klaw = kappa_law in free
kappa_law_val = 0.4
pred_val = float(pred_symbolic)
dev = abs(pred_val - kappa_law_val) / kappa_law_val
print(f"    prediction (symbolic) = {sp.simplify(pred_symbolic)} = {pred_val:.12f}")
print(f"    contains kappa_law? {has_klaw};  deviation from kappa_law=0.4: {dev*100:.2f}%")
expected_pred = 0.5 if not MUT else float(sp.sqrt(sp.Rational(2, 2)) * sp.gamma(sp.Rational(2, 2)) / sp.gamma(sp.Rational(3, 2)) * sp.sqrt(8 * sp.pi / 3) / (2 * sp.pi))
dev_expected = abs(expected_pred - 0.4) / 0.4
chk("C9a prediction does not read kappa_law; at kappa_law=0.4 it misses by 25% (falsifiable)",
    f"kappa_pred = {pred_val:.12f}; rel miss vs 0.4 = {dev:.6f}",
    (not has_klaw) and abs(pred_val - expected_pred) < 1e-12 and abs(dev - dev_expected) < 1e-12,
    f"normal: pred 0.5 -> 25.00% miss; MUTATE d=2: pred {expected_pred:.6f} -> {dev_expected*100:.2f}% miss (declared)")

# ---------------------------------------------------------------------------------------------
# C10 empirical window
# ---------------------------------------------------------------------------------------------
print("\n--- C10 empirical window (k05's two measurements) ---")
m1, s1 = 0.465, 0.076
m2, s2 = 0.551, 0.043
w1, w2 = 1 / s1**2, 1 / s2**2
comb = (m1 * w1 + m2 * w2) / (w1 + w2)
sig = 1 / math.sqrt(w1 + w2)
z_half = (0.5 - comb) / sig
z_th = (0.460659 - comb) / sig
z_v = (0.482401 - comb) / sig
print(f"    combined kappa = {comb:.6f} +- {sig:.6f} (k05: 0.5301 +- 0.0374)")
print(f"    1/2 (P-G)      : z = {z_half:+.3f}")
print(f"    0.460659 (P-T) : z = {z_th:+.3f}")
print(f"    0.482401 (Ver) : z = {z_v:+.3f}")
chk("C10 recomputation matches k05 combined kappa to 2e-4 and 1/2 sits within 1 sigma",
    f"combined {comb:.4f} +- {sig:.4f}; z(1/2) = {z_half:+.3f}",
    abs(comb - 0.5301) < 2e-4 and abs(sig - 0.0374) < 2e-4 and abs(z_half) < 1.0,
    "no discrimination claimed: P-G predicts the canonical 1/2")

# ---------------------------------------------------------------------------------------------
# C11 record census
# ---------------------------------------------------------------------------------------------
print("\n--- C11 record census (named committed files) ---")
files = [
    "../AGENTS_2026_12_09/KAPPA_HORIZON/REPORT.md",
    "../AGENTS_2026_12_09/KAPPA_ACTION/REPORT.md",
    "../AGENTS_2026_12_09/KAPPA_SLIP/REPORT.md",
    "../AGENTS_2026_12_09/KAPPA_DHOST/REPORT.md",
    "../AGENTS_2026_12_09/KAPPA_CLOSURE/REPORT.md",
    "../AGENTS_2026_12_09/KAPPA_TWOFLUID/REPORT.md",
    "../AGENTS_2026_12_16_A0_PREFACTOR/A0_PREFACTOR_NOTE.md",
    "../../kappa_closure/README.md",
]
pat_ratio = re.compile(r"(3\s*pi\s*/\s*8|3π/8)")
pat_moment = re.compile(r"(rms|Maxwell|Gaussian moment|mean speed|v_rms)", re.I)
hits_ratio, hits_both, missing = [], [], []
for rel in files:
    path = os.path.join(HERE, rel)
    if not os.path.exists(path):
        missing.append(rel)
        continue
    with open(path, encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh, 1):
            if pat_ratio.search(line):
                hits_ratio.append((rel, i, line.strip()[:180]))
                if pat_moment.search(line):
                    hits_both.append((rel, i, line.strip()[:180]))
print(f"    named files: {len(files)}, missing: {len(missing)} {missing}")
print(f"    lines with '3 pi/8' or '3π/8': {len(hits_ratio)}")
for rel, i, txt in hits_ratio[:12]:
    print(f"      {rel}:{i}: {txt}")
print(f"    lines with BOTH 3pi/8 and a moment word (rms/Maxwell/mean speed): {len(hits_both)}")
for rel, i, txt in hits_both:
    print(f"      {rel}:{i}: {txt}")
chk("C11 the 3D-Gaussian moment reading is not in the named closed-class reports",
    f"ratio-line hits {len(hits_ratio)}, both-hits {len(hits_both)}, missing {len(missing)}",
    len(hits_both) == 0 and len(missing) == 0,
    "the ratio 3pi/8 appears only as kappa_1/2/kappa_PT; no file pairs it with an rms/Maxwell moment")

# ---------------------------------------------------------------------------------------------
# summary
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 100)
if MUT:
    print("MUTATE run: the declared landing flip (d = 2) must fail C6b; see above.")
else:
    print("VERDICT (as pre-registered): P-G is CONDITIONAL -- the exact landing a_T sqrt(3 pi/8) =")
    print("(1/2) c sqrt(G rho) and the d=3 uniqueness are certified; P-G itself is a named statistical")
    print("principle, NOT derived from the v3s action. Obstruction G4 certified: no rational count")
    print("N Z = 1/2; among N = alpha pi^m only m=-1/2, alpha=sqrt(6)/8. kappa = 1/2 stays FITTED.")
print("=" * 100)
print(f"ANOTHER_KAPPA COMPLETE: {NP}/{NP+NF} checks PASS.")
out = {"mode": "MUTATE" if MUT else "normal", "checks_total": NP + NF, "checks_failed": NF,
       "checks": RES, "footings": foot}
with open(os.path.join(HERE, "kappa3_results.json" if not MUT else "kappa3_results_MUTATE.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
sys.exit(1 if NF else 0)
