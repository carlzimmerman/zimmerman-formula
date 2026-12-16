#!/usr/bin/env python3
"""ANOTHER_KAPPA follow-up -- P-G under the uniformity of a0, and the P-ME rival.

Lane deepseek_push/another_kappa_attempt; FROZEN_CRITERIA_FOLLOWUP.md committed alone before
this script. Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41, L*
FITTED; footings never pooled.

Checks K1-K7 (measured and threshold printed separately):
  K1  chi_3 moments (mean, E[R^2], CV, E[ln R], Var(ln R)) exact and by quadrature
  K2  classical single-draw RAR scatter vs the record's SPARC grader rms -> W1
  K3  N_cells and correlation-length bound
  K4  BTFR cross-check vs G087
  K5  rival max-entropy-at-fixed-mean P-ME: kappa_ME, exact inequality vs 1/2, empirical z -> W2
  K6  flux weighting v^p -> chi_{3+p}: only p = 0 hits 1/2 -> W3
  K7  record census (inputs traceable)

MUTATE: KAPPA4_MUTATE=1 replaces the observed total RAR rms by 0.20 dex; W1 must flip to
SINGLE-DRAW-ALLOWED and the W1 check must FAIL (declared), exit 1.
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp
from scipy import integrate

MUT = os.environ.get("KAPPA4_MUTATE", "0") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))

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


pi = sp.pi
print("=" * 100)
print("ANOTHER_KAPPA follow-up -- P-G under the uniformity of a0, and the P-ME rival")
print(f"mode: {'MUTATE (obs rms -> 0.20 dex; W1 must flip, declared FAIL expected)' if MUT else 'normal'}")
print("=" * 100)

Z = sp.sqrt(8 * pi / 3)
kappa_PT = sp.simplify(Z / (2 * pi))
print(f"Z = {Z} = {float(Z):.12f}; kappa_PT = {kappa_PT} = {float(kappa_PT):.9f}")

# ---------------------------------------------------------------------------------------------
# K1 chi_3 moments
# ---------------------------------------------------------------------------------------------
print("\n--- K1 chi_3 moments (X ~ N(0, I_3), R = |X|) ---")
ER = sp.sqrt(8 / pi)
ER2 = sp.Integer(3)
VarR = ER2 - ER**2
CV = sp.simplify(sp.sqrt(VarR) / ER)
CV_claim = sp.sqrt(3 * pi / 8 - 1)
# E[ln R] = 1/2 (psi(3/2) + ln 2); Var(ln R) = 1/4 psi_1(3/2) = pi^2/8 - 1
ElnR = sp.simplify(sp.Rational(1, 2) * (sp.digamma(sp.Rational(3, 2)) + sp.log(2)))
# psi_1(3/2) = psi_1(1/2) - 4 = pi^2/2 - 4 (recurrence); sympy knows psi_1(1/2) = pi^2/2
VarlnR_sym = sp.Rational(1, 4) * sp.polygamma(1, sp.Rational(3, 2))
VarlnR = sp.simplify(pi**2 / 8 - 1)
rec_res = sp.N(VarlnR_sym - VarlnR, 40)
print(f"    E[R] = {ER} = {float(ER):.12f}; E[R^2] = {ER2}; Var = {sp.simplify(VarR)} = {float(VarR):.12f}")
print(f"    CV = {CV} = {float(CV):.12f}   (claim sqrt(3 pi/8 - 1) = {float(CV_claim):.12f})")
print(f"    E[ln R] = {ElnR} = {float(ElnR):.12f}; Var(ln R) = {VarlnR} = {float(VarlnR):.12f} "
      f"(polygamma(1,3/2)/4 - exact = {rec_res})")

# quadrature (epsabs = 0 per the lane-pitfall rule)
norm3 = (2 * math.pi) ** (-1.5)
dens = lambda r: 4 * math.pi * r**2 * norm3 * math.exp(-r**2 / 2)
q1, _ = integrate.quad(lambda r: r * dens(r), 0, np.inf, epsabs=0, epsrel=1e-13)
q2, _ = integrate.quad(lambda r: r**2 * dens(r), 0, np.inf, epsabs=0, epsrel=1e-13)
qlog, _ = integrate.quad(lambda r: math.log(r) * dens(r), 0, np.inf, epsabs=0, epsrel=1e-13)
qlog2, _ = integrate.quad(lambda r: math.log(r) ** 2 * dens(r), 0, np.inf, epsabs=0, epsrel=1e-13)
qvar = qlog2 - qlog**2
print(f"    quadrature: E[R] {q1:.12f}, E[R^2] {q2:.12f}, E[ln R] {qlog:.12f}, Var(ln R) {qvar:.12f}")
okK1 = (sp.simplify(CV**2 - CV_claim**2) == 0 and abs(float(rec_res)) < 1e-30
        and abs(q1 - float(ER)) / float(ER) < 1e-10
        and abs(q2 - 3) / 3 < 1e-10
        and abs(qlog - float(ElnR)) / abs(float(ElnR)) < 1e-10
        and abs(qvar - float(VarlnR)) / float(VarlnR) < 1e-10)
chk("K1 chi_3 moments exact and by quadrature (rel err < 1e-10)",
    f"CV exact {float(CV):.9f}; Var lnR exact {float(VarlnR):.9f}; quad rel errs "
    f"{abs(q1-float(ER))/float(ER):.1e}, {abs(q2-3)/3:.1e}, {abs(qlog-float(ElnR))/abs(float(ElnR)):.1e}, "
    f"{abs(qvar-float(VarlnR))/float(VarlnR):.1e}",
    okK1,
    "E[ln R] = 1/2 (psi(3/2)+ln 2); Var(ln R) = 1/4 psi_1(3/2) = pi^2/8 - 1")

sig_log10_a0 = math.sqrt(float(VarlnR)) / math.log(10)
half = 0.5 * sig_log10_a0
print(f"    std(log10 |X|) = sqrt(pi^2/8 - 1)/ln 10 = {sig_log10_a0:.9f} dex")
print(f"    deep-MOND RAR scatter from a single draw = 1/2 that = {half:.9f} dex")

# ---------------------------------------------------------------------------------------------
# K2 single-draw RAR scatter vs record's grader rms
# ---------------------------------------------------------------------------------------------
print("\n--- K2 classical single-draw RAR scatter vs record's SPARC grader rms ---")
obs_exact = 0.056047   # QX8/G10a exact field (canonical), record A0_PREFACTOR note
obs_alg = 0.054087     # QX8/G10a algebraic (canonical)
if MUT:
    obs_exact = 0.20
    obs_alg = 0.20
ratio_exact = half / obs_exact
ratio_alg = half / obs_alg
print(f"    record grader rms: {obs_exact:.6f} dex (exact field), {obs_alg:.6f} dex (algebraic)")
print(f"    predicted single-draw (deep-MOND max): {half:.6f} dex")
print(f"    ratio predicted/observed: {ratio_exact:.4f} (exact field), {ratio_alg:.4f} (algebraic); "
      f"variance ratio {ratio_exact**2:.3f}")
word_W1 = "SINGLE-DRAW-EXCLUDED" if ratio_exact >= 1.5 else "SINGLE-DRAW-ALLOWED"
print(f"    W1 = {word_W1}  (threshold: ratio >= 1.5; declared expectation SINGLE-DRAW-EXCLUDED)")
okK2 = (word_W1 == "SINGLE-DRAW-EXCLUDED")
chk("K2 W1 per frozen criterion (predicted deep-MOND scatter >= 1.5 x observed total rms)",
    f"ratio {ratio_exact:.4f}; variance ratio {ratio_exact**2:.3f}; W1 = {word_W1}",
    okK2, "declared expectation: SINGLE-DRAW-EXCLUDED")

# sample-averaged sensitivity over the committed SPARC RAR export (reported refinement)
rar_path = os.path.join(REPO, "qwen_4_push", "QW_MONKEY_LAB", "data", "rar_sparc_a0units.json")
sample_pred = None
if os.path.exists(rar_path):
    d = json.load(open(rar_path))
    xy = np.array(d["rows"], float)
    x_rar, y_rar = xy[:, 0], xy[:, 1]
    # record law g^2 = gbar (g + a0): sensitivity s = d ln g / d ln a0 = 1/(y + 2)
    s = 1.0 / (y_rar + 2.0)
    rms_s = float(np.sqrt(np.mean(s**2)))
    sample_pred = sig_log10_a0 * rms_s
    print(f"    sample-averaged sensitivity over {len(y_rar)} SPARC RAR points: rms s = {rms_s:.6f} "
          f"(max 0.5); predicted scatter = {sample_pred:.6f} dex")
    print(f"    sample-averaged ratio to observed total rms: {sample_pred/obs_exact:.4f} "
          f"(variance ratio {(sample_pred/obs_exact)**2:.3f})")
chk("K2b sample-averaged refinement reported (no word change)",
    f"sample scatter {sample_pred:.6f} dex vs observed {obs_exact:.6f} dex" if sample_pred else "RAR export missing",
    sample_pred is not None and sample_pred > obs_exact,
    "the frozen W1 used the deep-MOND maximum; sample-averaged still exceeds the total observed rms")

# ---------------------------------------------------------------------------------------------
# K3 cells and correlation length bound
# ---------------------------------------------------------------------------------------------
print("\n--- K3 independent correlation cells per galaxy and correlation length bound ---")
Nc_max = (half / obs_exact) ** 2
Nc_sample = (sample_pred / obs_exact) ** 2 if sample_pred else float("nan")
lc_R_max = Nc_max ** (-1 / 3)
lc_R_sample = Nc_sample ** (-1 / 3) if sample_pred else float("nan")
# contribution <= 30% of the observed rms (i.e. <= 30% in dex, variance <= 9%)
Nc_30_max = (half / (0.3 * obs_exact)) ** 2
Nc_30_sample = (sample_pred / (0.3 * obs_exact)) ** 2 if sample_pred else float("nan")
print(f"    N_c >= {Nc_max:.2f} (deep-MOND max), {Nc_sample:.2f} (sample-averaged) to keep total <= observed")
print(f"    ell_c/R_gal <= {lc_R_max:.3f} (max), {lc_R_sample:.3f} (sample)")
print(f"    for a <=30%-of-observed a0 contribution: N_c >= {Nc_30_max:.1f} (max), {Nc_30_sample:.1f} (sample); "
      f"ell_c/R <= {Nc_30_max**(-1/3):.3f}, {Nc_30_sample**(-1/3):.3f}")
chk("K3 a classical field with de Sitter-scale correlation length is excluded; bound computed",
    f"N_c = {Nc_max:.2f} / {Nc_sample:.2f}; ell_c/R <= {lc_R_max:.3f} / {lc_R_sample:.3f}",
    Nc_max > 1 and Nc_sample > 1,
    "quantum/ensemble P-G is unaffected; only the classical single-draw reading is constrained")

# ---------------------------------------------------------------------------------------------
# K4 BTFR cross-check
# ---------------------------------------------------------------------------------------------
print("\n--- K4 BTFR cross-check ---")
btfr_pred = sig_log10_a0 / 4
btfr_obs = 0.1031   # G087 curve-median rms, n=171, M/L 0.5/0.7
floor_lo, floor_hi = 0.045, 0.052
print(f"    predicted delta log10 v_f = (1/4) std(log10 a0) = {btfr_pred:.6f} dex")
print(f"    G087 curve-median rms = {btfr_obs:.4f} dex (ratio {btfr_pred/btfr_obs:.3f}); "
      f"RAR white-noise floor {floor_lo}-{floor_hi} dex")
chk("K4 BTFR prediction sits on the intrinsic floor, below the observed total (not decisive)",
    f"pred {btfr_pred:.5f} dex; ratio to observed {btfr_pred/btfr_obs:.3f}",
    floor_lo - 0.005 <= btfr_pred <= floor_hi + 0.005 and btfr_pred / btfr_obs < 0.7,
    "consistent with the floor; systematics dominate the BTFR")

# ---------------------------------------------------------------------------------------------
# K5 rival P-ME (max entropy at fixed mean magnitude -> 3D exponential radial)
# ---------------------------------------------------------------------------------------------
print("\n--- K5 rival max-entropy-at-fixed-mean P-ME ---")
kappa_ME = sp.simplify(sp.Rational(2, 1) / sp.sqrt(3) * kappa_PT)
kappa_ME_claim = sp.simplify(sp.sqrt(8 * pi / 3) / (pi * sp.sqrt(3)))
print(f"    rms/mean (3D exponential radial) = 2/sqrt(3) = {float(2/sp.sqrt(3)):.9f}")
print(f"    kappa_ME = {kappa_ME} = {float(kappa_ME):.9f}")
print(f"    claim sqrt(8 pi/3)/(pi sqrt(3)) residual: {sp.simplify(kappa_ME - kappa_ME_claim)}")
# exact: kappa_ME = 1/2 -> square -> (8 pi/3)/(3 pi^2) = 1/4 -> pi = 32/9
lhs = sp.simplify(kappa_ME**2)
print(f"    kappa_ME^2 = {lhs}")
# kappa_ME = 1/2 -> lhs = 1/4 -> 8/(9 pi) = 1/4 -> pi = 32/9; verify the algebra both ways
implied_pi_val = sp.Rational(32, 9)
lhs_form = sp.simplify(lhs - sp.Rational(8, 9) / pi) == 0
pi_check = sp.simplify(lhs.subs(pi, implied_pi_val) - sp.Rational(1, 4)) == 0
print(f"    kappa_ME = 1/2 would force pi = 32/9 (lhs = 8/(9 pi): {lhs_form}; at pi=32/9 lhs-1/4 = "
      f"{sp.simplify(lhs.subs(pi, implied_pi_val) - sp.Rational(1, 4))}); pi != 32/9: "
      f"{sp.simplify(implied_pi_val - pi) != 0}")
ok_exact = (sp.simplify(kappa_ME - kappa_ME_claim) == 0 and lhs_form and pi_check
            and sp.simplify(implied_pi_val - pi) != 0)
# empirical z
m1, s1, m2, s2 = 0.465, 0.076, 0.551, 0.043
w1, w2 = 1 / s1**2, 1 / s2**2
comb = (m1 * w1 + m2 * w2) / (w1 + w2)
sig = 1 / math.sqrt(w1 + w2)
z_ME = (float(kappa_ME) - comb) / sig
z_half = (0.5 - comb) / sig
print(f"    combined kappa = {comb:.6f} +- {sig:.6f}; z(kappa_ME) = {z_ME:+.3f}; z(1/2) = {z_half:+.3f}")
word_W2 = "ME-NOT-HALF" if ok_exact else "ME-IS-HALF"
print(f"    W2 = {word_W2} (exact); data separation |z_ME - z_half| = {abs(z_ME - z_half):.3f}")
chk("K5 W2: P-ME kappa = 0.531923 != 1/2 exactly (would force pi = 32/9); data cannot separate (|z|<1)",
    f"kappa_ME = {float(kappa_ME):.9f}; implied pi = 32/9; z_ME = {z_ME:+.3f}; |z_ME - z_half| = {abs(z_ME-z_half):.3f}",
    ok_exact and abs(z_ME) < 1 and abs(z_half) < 1,
    "1/2 is selected by the Gaussian (fixed-variance / canonical) premise, not by a_T alone")

# ---------------------------------------------------------------------------------------------
# K6 flux weighting
# ---------------------------------------------------------------------------------------------
print("\n--- K6 flux weighting v^p -> chi_{3+p} ---")
okK6 = True
only_hits = []
for p in [-1, 0, 1, 2, 3]:
    d = 3 + p
    R_d = sp.sqrt(sp.Rational(d, 2)) * sp.gamma(sp.Rational(d, 2)) / sp.gamma(sp.Rational(d + 1, 2))
    kd = sp.simplify(R_d * Z / (2 * pi))
    is_half = sp.simplify(kd - sp.Rational(1, 2)) == 0
    print(f"    p = {p:+d} (d = {d}): R_d = {sp.simplify(R_d)} -> kappa = {kd} = {float(kd):.9f}  exact 1/2: {is_half}")
    if is_half:
        only_hits.append(p)
    if is_half and p != 0:
        okK6 = False
    if (not is_half) and p == 0:
        okK6 = False
word_W3 = "ONLY-P0" if okK6 and only_hits == [0] else "OTHER-P-HIT"
print(f"    W3 = {word_W3}")
chk("K6 W3: among p in {-1,0,1,2,3} only p = 0 (unweighted 3D Maxwellian) hits 1/2 exactly",
    f"exact hits at p = {only_hits}",
    okK6 and only_hits == [0],
    "flux weighting shifts the effective dimension d = 3 + p")

# ---------------------------------------------------------------------------------------------
# K7 record census / input traceability
# ---------------------------------------------------------------------------------------------
print("\n--- K7 record census (inputs traceable) ---")
checks = [
    ("../AGENTS_2026_12_16_A0_PREFACTOR/A0_PREFACTOR_NOTE.md", ["0.056047", "0.054087"]),
    ("../G087_btfr_scatter.out", ["0.1031"]),
    ("../HERE_RAR_EXPORT", []),
]
okK7 = True
for rel, needles in checks:
    path = rar_path if rel == "../HERE_RAR_EXPORT" else os.path.join(HERE, rel)
    if not os.path.exists(path):
        print(f"    MISSING {rel}")
        okK7 = False
        continue
    txt = open(path, encoding="utf-8", errors="replace").read()
    found = [n for n in needles if n in txt]
    print(f"    {rel}: found {found} / {needles}")
    if len(found) != len(needles):
        okK7 = False
chk("K7 inputs traceable in committed files (RAR grader rms, G087 rms, RAR export)",
    f"files checked; ok = {okK7}",
    okK7, "no new data fetched")

# ---------------------------------------------------------------------------------------------
# summary / words
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 100)
print("WORDS (as pre-registered):")
print(f"  W1 = {word_W1}")
print(f"  W2 = {word_W2}")
print(f"  W3 = {word_W3}")
print("  Overall: P-G CONDITIONAL; CLASSICAL SINGLE-DRAW EXCLUDED; 1/2 SELECTED BY GAUSSIANITY")
print("  (P-ME gives 0.531923); kappa = 1/2 still FITTED; adopts nothing; changes no gate word.")
print("=" * 100)
print(f"ANOTHER_KAPPA_FOLLOWUP COMPLETE: {NP}/{NP+NF} checks PASS.")
out = {"mode": "MUTATE" if MUT else "normal", "checks_total": NP + NF, "checks_failed": NF,
       "words": {"W1": word_W1, "W2": word_W2, "W3": word_W3},
       "checks": RES, "values": {
           "std_log10_a0": sig_log10_a0, "deep_mond_rar_scatter_dex": half,
           "obs_rms_dex": obs_exact, "ratio": ratio_exact,
           "sample_averaged_scatter_dex": sample_pred,
           "Nc_max": Nc_max, "Nc_sample": Nc_sample,
           "kappa_ME": float(kappa_ME), "z_ME": z_ME, "z_half": z_half}}
with open(os.path.join(HERE, "kappa4_results.json" if not MUT else "kappa4_results_MUTATE.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
sys.exit(1 if NF else 0)
