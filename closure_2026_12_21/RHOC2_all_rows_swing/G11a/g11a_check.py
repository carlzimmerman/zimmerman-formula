#!/usr/bin/env python3
"""RHOC2 lane G11a: check script (information only; changes no gate word).

Reads stored record outputs only; downloads nothing; writes nothing outside this folder (it prints; the
caller redirects stdout to g11a_check.out or g11a_check_MUTATE.out). One process, small.

  nice -n 10 python3 -I -B g11a_check.py                  > g11a_check.out          (exit 0 if every check passes)
  G11A_MUTATE=1 nice -n 10 python3 -I -B g11a_check.py    > g11a_check_MUTATE.out   (must exit 1)

Sections
  Q0  pinned excerpts, verbatim at file:line (frozen lines, decisions, record words)
  S1  the universal supply ceiling A/F from FDP1's stored population rows (footing-free)
  S2  C2's frozen PASS test at m = 0.90 (footing-free)
  S3  m_min per R_3 variant and footing from the stored chi^2 polynomials (astra_63_push/variants.json)
  S4  the every-variant fixed-shape m_min (the row's own pass line needs c, m and p)
  S5  independent re-grade from the raw B21 files and the stored shell responses (MGL3 resp/): base chi^2,
      chi^2 polynomials, five-group scores, and the full every-variant m_min on alt
  S6  the registered host-contamination bracket c_F 0.005-0.024 (KRR1) on the c-stack m_min (MGL9 resp/)
  S7  the ceiling at the stack's own redshift, and the redshift each m_min would need
  S8  LIP1 (Li et al. v1) under addendum A3's frozen table
  S9  KLG1's alt 0.5-1.1 Mpc group
  S10 commit order (read-only git log)
  S11 text checks: no supply clause and no relocation reading in the frozen G11a gate texts
Footings are never pooled. kappa = 1/2, 5.41 and L* FITTED.
"""
import json
import math
import os
import subprocess
import sys

import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = os.environ.get("G11A_MUTATE") == "1"
FAILS = []
FOOTS = ("canonical", "alt")


def P(*a):
    print(" ".join(str(x) for x in a), flush=True)


def check(name, ok, detail=""):
    P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {detail}")
    if not ok:
        FAILS.append(name)


def R(rel):
    return os.path.join(REPO, rel)


def jload(rel):
    with open(R(rel), encoding="utf-8") as fh:
        return json.load(fh)


P("RHOC2 G11a check;", "MUTATE run" if MUT else "normal run")
P("footings: canonical a0 = 9.360324825e-11, alt a0 = 1.131203541e-10 m/s^2 (critical density); never pooled")

# ------------------------------------------------------------------ Q0 pinned excerpts
QW5 = "qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/FROZEN_CRITERIA.md"
QW11 = "qwen_4_push/AGENTS_2026_12_12/QW11_G11A_READING/REPORT.md"
FBRF = "closure_2026_12_03/FBR1_form_b_rows_at_p9/FROZEN_CRITERIA.md"
PRX = "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"
A3 = "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A3_G11A_SPECTROSCOPIC_CELL.md"
LEN = "astra_63_push/LENSING.md"
PINS = [
    (QW5, 86, "**C2 — the supply inequality at m = 0.90.**"),
    (QW5, 88, "`z = 0.3` (`LENSING.md` section 3, FDP1 population accounting)"),
    (QW5, 93, "`0.90 F <= A` (i.e. `0.505602 <= 0.43822`)"),
    (QW5, 95, "The frozen reading is a UNIVERSAL addition (P1 applies the same table to every"),
    (QW5, 157, "`z = 0.3` supply ceiling on at least one footing: `m_pass > A/F = 0.78004`"),
    (QW5, 158, "`m_pass` taken from the record (`0.836789 / 0.787286`, fixed shape)"),
    (QW5, 218, "Nothing is adopted; no gate word of the record changes"),
    (QW11, 28, "`A/F = 0.7800433013264 < m_min = 0.836789` canonical / `0.787286` alt"),
    (QW11, 197, "It does **not** change G11a's observational word."),
    (QW11, 200, "The supply NO-GO is a feasibility obstruction on top of that data word,"),
    (FBRF, 41, "Else the FAVOURABLE corner passes -> NOT DECIDED"),
    (FBRF, 43, "A grade passes when every radius group's amplitude A is within 2 sigma of 1 AND the chi^2 p-value is >= 0.01"),
    ("closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md", 105, "**+0.139 (+6.0 sigma)**"),
    (PRX, 30, "5. **Nothing else moves.**"),
    (PRX, 222, "**(a) Deciding data, D11a.** A raw excess-surface-density profile, 0.08-2.7 Mpc, for isolated lenses binned as KRR1's,"),
    (PRX, 224, "Produced by those survey teams."),
    (PRX, 227, "its covariance and the lens catalogue; CENTRAL corner graded; R_3 variants c, m, p. PASSES if every radius group lies"),
    (PRX, 228, "within 2 sigma and chi^2 p >= 0.01 at CENTRAL in every R_3 variant"),
    (PRX, 240, "| no D11a (today) | | FAILS; SHARED FAIL |"),
    (PRX, 242, "**(d) Does not change.** G11b, G11c, rule 6's layout, P9, and the record's EMR1 / ISO1 corrections."),
    (A3, 22, "**Excluded as a first grade:** Li et al. 2612.18036 v1 (Zenodo 25262072)."),
    (A3, 33, "- **PASSES** if LIP1's word is PASSES in every variant on both data forms;"),
    (A3, 35, "- **CANNOT BE DECIDED** otherwise, SPLIT included."),
    (A3, 41, "If only one of D11a and D11a-S exists, it sets G11a's"),
    (A3, 48, "Form B on Li et al. v1, 1-Mpc veto: SPLIT on both footings."),
    (A3, 50, "CANNOT BE DECIDED."),
    ("closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md", 11,
     "Every open row is read by PRX1's lines and outcome tables when its deciding data land."),
    ("closure_2026_12_16/CARLS_DECISION_2026-12-16_G11A_REREGISTRATION.md", 10,
     "Li et al. v1 is excluded as the cell's first grade because it was seen before the cell was written."),
    ("closure_2026_12_10/CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md", 23, "| CENTRAL chi2 | 319.0 / 316.9 | **199.1 / 195.8** |"),
    ("closure_2026_12_10/CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md", 24, "| G1M (0.5-1.1 Mpc) | +0.142 / +0.139 | **+0.185 / +0.181** |"),
    (LEN, 30, "**Exploratory extension after seeing D1.**"),
    (LEN, 53, "Even relaxing the line to 73.683 requires m ≥ 0.836789 / 0.787286 on this **fixed shape**."),
    (LEN, 57, "| 0.3 | 0.56178 | 0.43822 | 0.78004 | 86.67% |"),
    (LEN, 66, "Require all five groups inside ±2 and p ≥ 0.01 separately per variant and footing."),
    (LEN, 68, "Canonical clears c but misses m and p at 73.718 and 73.717."),
    ("closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md", 26,
     "5. **Counted once.** \"A halo is made of the charge its region brought.\""),
    ("closure_2026_11_24/KRR1_kids_large_radius_reread/FROZEN_CRITERIA.md", 42, "c_F central 0.013, bracket 0.005-0.024 (SLS3/SLS4)."),
    ("qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md", 35, "- **G11a — impossible under the universal reading**"),
    ("qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md", 1172, "(G0b and G11a closed by their frozen rules;"),
    ("deepseek_push/AGENTS_2026_12_18_FULL_CLOSURE/CLOSING_AUDIT_6rows.md", 234,
     "**(3) The deciding data/derivation.** None can move it under the frozen text"),
    ("closure_2026_12_21/SHO_shutoff_swing/SHO16_review_gates/CLAUSES.md", 88, "None of these has a supply condition."),
    ("closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/RESULT.md", 33,
     "| alt, Legacy | 1.084 / 0.082 / +1.02 | 0.958 / 0.079 / -0.54 | 0.976 / 0.081 / -0.30 | 1.209 / 0.090 / +2.32 * |"),
    ("deepseek_push/AGENTS_2026_12_21_DR4_SWING/G11A2_d11as_next_profile/RESULT.md", 12, "| **lane word** | **G11A2-NONE-FOUND** |"),
    ("muse_glimmer_push/MGL3_g11a_shape_lp/RESULT.md", 48, "0.8 is **75.598239 > 73.68263852**"),
    ("muse_glimmer_push/MGL14_restricted_shapes/RESULT.md", 31, "Even at f = 0 the 3-stack m_min (0.938 / 0.903) is over the ceiling."),
    ("muse_glimmer_push/MGL13_threshold_fmin/RESULT.md", 25, "| alt | 0.125 | [0.109375, 0.125] | m-stack LB 73.847 > line |"),
    ("muse_glimmer_push/MGL19_base_relocation/RESULT.md", 3, "**Primary (signed S): BASE-RELOCATION-PASSES alt, class (A) only"),
    ("muse_glimmer_push/MGL19_base_relocation/FROZEN_CRITERIA.md", 35, "0.78565807). No f-reduction of the cap."),
    ("muse_glimmer_push/FINAL_SYNTHESIS.md", 110, "Even success only demotes \"FAILS, NO-GO\" to plain \"FAILS\""),
    ("qwen_4_push/AGENTS_2026_12_12/QW17_ONE_SHOT/FROZEN_CRITERIA.md", 124, "| **V2-D** | the observational ESD at the frozen pass line |"),
    ("closure_2026_12_16/LIP1_li_isolated_profile_test/FROZEN_CRITERIA.md", 51, "forms or chi^2 fails on both; **SPLIT** otherwise."),
]
if MUT:  # M3: a planted wrong excerpt (the reading word changed) must be caught
    PINS[3] = (QW5, 95, "The frozen reading is a TABLE addition (P1 applies the same table to every")
P("\n== Q0 pinned excerpts")
npin_bad = 0
for path, line, ex in PINS:
    with open(R(path), encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    ok = 0 < line <= len(lines) and ex in lines[line - 1]
    if not ok:
        npin_bad += 1
        P(f"  PIN MISSING {path}:{line} | {ex}")
check("Q0 pins verbatim at file:line", npin_bad == 0, f"{len(PINS) - npin_bad}/{len(PINS)} found")

# ------------------------------------------------------------------ S1 the ceiling
P("\n== S1 universal supply ceiling (FDP1 fdp1.json, z = 0.3 rows)")
fd = jload("closure_2026_12_10/FDP1_field_depletion_cost/fdp1.json")["budget"]
rows = {f: fd[f"z|{f}"]["rows"] for f in FOOTS}
F03 = rows["canonical"]["0.3"]["F_ta"]
A03 = rows["canonical"]["0.3"]["A"]
check("S1 F and A footing-free at z = 0.3",
      rows["alt"]["0.3"]["F_ta"] == F03 and rows["alt"]["0.3"]["A"] == A03, f"F {F03!r} A {A03!r}")
CEIL_PIN = 0.7800433013263706  # QW11 REPORT section 3 table (0.7800433013264 at REPORT:28)
CEIL = A03 / F03
P(f"  A/F (z = 0.3) = {CEIL:.16f}   record {CEIL_PIN!r}")

# ------------------------------------------------------------------ S3 roots from stored polynomials
P("\n== S3 m_min per variant and footing from astra_63_push/variants.json chi^2 polynomials")
LINE = 73.68263852
line_exact = float(CHI2.isf(0.01, 48))
check("S3 chi2_48(0.99) line", abs(line_exact - LINE) < 1e-8, f"isf {line_exact:.10f} vs {LINE}")
var = jload("astra_63_push/variants.json")
ROOTS = {}
ROOTS_RELAXED = {}
LINE_RELAXED = 73.683  # LENSING.md:53 "Even relaxing the line to 73.683"
for v in "cmp":
    for f in FOOTS:
        a, b, c = var[f"{v}|{f}"]["chi2_polynomial"]
        disc = b * b - 4 * a * (c - LINE)
        lo, hi = (-b - math.sqrt(disc)) / (2 * a), (-b + math.sqrt(disc)) / (2 * a)
        ROOTS[(v, f)] = (lo, hi)
        disc_r = b * b - 4 * a * (c - LINE_RELAXED)
        ROOTS_RELAXED[(v, f)] = (-b - math.sqrt(disc_r)) / (2 * a)
        st = var[f"{v}|{f}"]
        d09 = abs(a * .81 + b * .9 + c - st["0.9"]["chi2"]) / st["0.9"]["chi2"]
        d10 = abs(a + b + c - st["1.0"]["chi2"]) / st["1.0"]["chi2"]
        P(f"  {v}|{f:9s} chi2(m) feasible interval [{lo:.6f}, {hi:.6f}]  stored grade m 0.9: "
          f"chi2 {st['0.9']['chi2']:.4f} passed {st['0.9']['passed']}; m 1.0: chi2 {st['1.0']['chi2']:.4f} "
          f"passed {st['1.0']['passed']}  (poly vs stored rel {max(d09, d10):.1e})")
        check(f"S3 polynomial reproduces stored chi2 {v}|{f}", max(d09, d10) < 1e-9)
MMIN_PIN = {"canonical": 0.836789, "alt": 0.787286}  # LENSING.md:53, QW5:158
for f in FOOTS:
    lo_r = ROOTS_RELAXED[("c", f)]
    check(f"S3 c-stack m_min {f} reproduces {MMIN_PIN[f]} (root at the relaxed line 73.683, LENSING.md:53)",
          abs(lo_r - MMIN_PIN[f]) < 5e-7, f"{lo_r:.9f}; at the exact line 73.68263852: {ROOTS[('c', f)][0]:.9f}")
ceil_used = CEIL
if MUT:  # M1: the ceiling moved past alt's c-stack m_min by the margin plus 10 %
    ceil_used = CEIL + 1.1 * (ROOTS[("c", "alt")][0] - CEIL)
    P(f"  MUTATE M1: ceiling planted at {ceil_used:.9f} (record {CEIL:.9f})")
check("S1 ceiling A/F equals the record's 0.7800433013263706", abs(ceil_used - CEIL_PIN) < 1e-12,
      f"{ceil_used:.16f}")
P("  frozen K1 reading (c-stack, fixed shape), per footing:")
WORD_C = {}
for f in FOOTS:
    lo = ROOTS[("c", f)][0]
    WORD_C[f] = "WITHIN CEILING" if lo <= ceil_used else "OVER CEILING"
    P(f"    {f:9s} m_min {lo:.6f} vs A/F {ceil_used:.10f}: ratio {lo / ceil_used:.7f}x, "
      f"shortfall {lo - ceil_used:+.6f} -> {WORD_C[f]}")

# ------------------------------------------------------------------ S2 C2's frozen pass test
P("\n== S2 C2's frozen PASS test, QW5_G11A_WITNESS FROZEN_CRITERIA.md:92-93 (footing-free)")
lhs = 0.90 * F03
P(f"  0.90 F = {lhs:.6f}  vs  A = {A03:.6f}  -> {'PASS' if lhs <= A03 else 'FAIL'} "
  f"(demand {lhs / A03:.4f}x the outside supply; F and A carry no footing)")
check("S2 C2 PASS test reproduces FAIL (0.505602 > 0.43822)", lhs > A03 and abs(0.90 * 0.56178 - 0.505602) < 5e-7,
      f"frozen text uses F rounded to 0.56178; exact F gives {lhs:.7f}")

# ------------------------------------------------------------------ S4 every-variant m_min (chi^2-necessary)
P("\n== S4 every-variant fixed-shape m_min (the row's pass line: every R_3 variant c, m, p)")
ALLV = {}
for f in FOOTS:
    lo = max(ROOTS[(v, f)][0] for v in "cmp")
    hi = min(ROOTS[(v, f)][1] for v in "cmp")
    arg = max("cmp", key=lambda v: ROOTS[(v, f)][0])
    ALLV[f] = (lo, hi, arg)
    P(f"  {f:9s} chi^2 needs m in [{lo:.6f}, {hi:.6f}] (lower end set by variant {arg}); "
      f"ratio to A/F {lo / CEIL:.5f}x")
check("S4 alt every-variant lower bound is the m variant, 0.9031", ALLV["alt"][2] == "m" and abs(ALLV["alt"][0] - 0.903106) < 5e-6,
      f"{ALLV['alt'][0]:.6f}")
check("S4 canonical every-variant lower bound is the p variant, 0.9380", ALLV["canonical"][2] == "p"
      and abs(ALLV["canonical"][0] - 0.937992) < 5e-6, f"{ALLV['canonical'][0]:.6f}")
check("S4 stored alt grade: m-variant fails at m 0.9, all three pass at m 1.0",
      (not var["m|alt"]["0.9"]["passed"]) and all(var[f"{v}|alt"]["1.0"]["passed"] for v in "cmp"))
check("S4 stored canonical grade: m and p fail at m 1.0 (upper ends below 1)",
      (not var["m|canonical"]["1.0"]["passed"]) and (not var["p|canonical"]["1.0"]["passed"]))

# ------------------------------------------------------------------ S5 independent re-grade from raw B21 + stored responses
P("\n== S5 independent re-grade: raw B21 Fig-3 files (KRR1's reading) + stored shell responses (MGL3 resp/)")
B21 = R("real_research/data/lensing_rar/brouwer2021_rar")
D_, R_ = [], []
for i in (1, 2, 3, 4):
    a = np.loadtxt(os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt"))
    R_.append(a[:, 0]); D_.append(a[:, 1] / a[:, 4])
RD = np.array(R_); DD = np.array(D_)
cv = np.loadtxt(os.path.join(B21, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt"))
COV = (cv[:, 4] / cv[:, 6]).reshape(4, 4, 15, 15).transpose(0, 2, 1, 3).reshape(60, 60)
RR = RD[0]
GROUPS = {"G100": (0.08, 0.13), "G200": (0.15, 0.25), "G300": (0.28, 0.45), "G1M": (0.50, 1.10), "G3M": (1.30, 2.70)}


def flat(il):
    return np.array([b * 15 + i for b in range(4) for i in il])


GIDX = {g: flat([i for i in range(15) if lo <= RR[i] <= hi]) for g, (lo, hi) in GROUPS.items()}
ALL = flat([i for i in range(15) if RR[i] >= 0.08])
dvec = DD.reshape(60)
check("S5 graded points = 48", len(ALL) == 48, f"{len(ALL)}")
CA = np.linalg.inv(COV[np.ix_(ALL, ALL)])
GC = {g: np.linalg.inv(COV[np.ix_(ix, ix)]) for g, ix in GIDX.items()}


def grade(model):
    out = {}
    ok = True
    for g, ix in GIDX.items():
        m = model[ix]; Ci = GC[g]
        with np.errstate(all="ignore"):
            w = float(m @ Ci @ m); A = float(m @ Ci @ dvec[ix] / w)
        assert math.isfinite(w) and math.isfinite(A) and w > 0
        s = 1 / math.sqrt(w)
        out[g] = (A - 1) / s
        ok &= abs(A - 1) <= 2 * s
    r = dvec[ALL] - model[ALL]
    with np.errstate(all="ignore"):  # numpy 1.26.4 + macOS Accelerate emits spurious FP flags in matmul
        c2 = float(r @ CA @ r)
    assert math.isfinite(c2)
    out["chi2"] = c2
    out["pass"] = bool(ok and c2 <= LINE)
    return out


SH = np.array(jload("astra_63_push/shells.json"))
check("S5 shells.json rows sum to 0.8", np.allclose(SH.sum(1), 0.8, atol=1e-12), f"{SH.sum(1)}")


def stack(prefix):
    base = None; inc = np.zeros(60)
    for i in range(4):
        d = jload(f"{prefix}_bin{i}.json")
        if base is None:
            base = np.array(d["base"])
        else:
            assert np.array_equal(base, np.array(d["base"]))
        inc += SH[i] @ np.array(d["responses"])
    return base, inc / 0.8  # model(m) = base + m * inc, m in row-sum units (LENSING.md:36)


M3R = "muse_glimmer_push/MGL3_g11a_shape_lp/resp"
STACKS = {("c", "canonical"): f"{M3R}/canonical", ("c", "alt"): f"{M3R}/alt",
          ("m", "alt"): f"{M3R}/m_alt", ("p", "alt"): f"{M3R}/p_alt"}
MODELS = {}
for key, pre in STACKS.items():
    base, inc = stack(pre)
    MODELS[key] = (base, inc)
    v, f = key
    st = var[f"{v}|{f}"]
    g0 = grade(base)
    c = [grade(base + m * inc)["chi2"] for m in (0.0, 0.5, 1.0)]
    poly = (2 * c[2] - 4 * c[1] + 2 * c[0], -c[2] + 4 * c[1] - 3 * c[0], c[0])
    dpol = max(abs(x - y) / abs(y) for x, y in zip(poly, st["chi2_polynomial"]))
    g09, g10 = grade(base + 0.9 * inc), grade(base + 1.0 * inc)
    dz = max(abs(g09[g] - st["0.9"]["group_z"][g]) for g in GROUPS)
    dz = max(dz, max(abs(g10[g] - st["1.0"]["group_z"][g]) for g in GROUPS))
    dz = max(dz, max(abs(g0[g] - st["base"]["group_z"][g]) for g in GROUPS))
    P(f"  {v}|{f:9s} base chi2 {g0['chi2']:.6f} (stored {st['base']['chi2']:.6f}); polynomial rel dev {dpol:.1e}; "
      f"group z max dev {dz:.1e}; pass at m 0.9 / 1.0: {g09['pass']} / {g10['pass']} "
      f"(stored {st['0.9']['passed']} / {st['1.0']['passed']})")
    check(f"S5 independent re-grade reproduces {v}|{f}", dpol < 1e-6 and dz < 1e-6 and
          g09["pass"] == st["0.9"]["passed"] and g10["pass"] == st["1.0"]["passed"])


def mmin_full(keys, lo=0.70, hi=1.10, n=4001):
    ms = np.linspace(lo, hi, n)
    ok = [all(grade(MODELS[k][0] + m * MODELS[k][1])["pass"] for k in keys) for m in ms]
    if not any(ok):
        return None, None
    i = ok.index(True)
    a, b = ms[i - 1], ms[i]
    for _ in range(40):
        mid = 0.5 * (a + b)
        if all(grade(MODELS[k][0] + mid * MODELS[k][1])["pass"] for k in keys):
            b = mid
        else:
            a = mid
    j = len(ok) - 1 - ok[::-1].index(True)
    return b, ms[j]


mc_alt, _ = mmin_full([("c", "alt")])
mc_can, _ = mmin_full([("c", "canonical")])
mall_alt, mall_alt_hi = mmin_full([("c", "alt"), ("m", "alt"), ("p", "alt")])
P(f"  full grade (chi^2 AND five groups): c-stack m_min canonical {mc_can:.6f}, alt {mc_alt:.6f}")
P(f"  full grade, every variant c/m/p, alt: m_min {mall_alt:.6f} (pass set up to about {mall_alt_hi:.4f}); "
  f"ratio to A/F {mall_alt / CEIL:.5f}x")
check("S5 full-grade c-stack m_min equals the chi^2 root (groups not binding)",
      abs(mc_alt - ROOTS[("c", "alt")][0]) < 1e-6 and abs(mc_can - ROOTS[("c", "canonical")][0]) < 1e-6)
check("S5 alt every-variant full-grade m_min equals the m-variant chi^2 root",
      abs(mall_alt - ROOTS[("m", "alt")][0]) < 1e-6, f"{mall_alt:.7f}")
P(f"  alt every-variant against the S1 ceiling in use ({ceil_used:.6f}): "
  f"{'WITHIN CEILING' if mall_alt <= ceil_used else 'OVER CEILING'} (closing the c-stack 0.9 % does not reach it)")
ceil_all = CEIL
if MUT:  # M2: the ceiling moved past alt's every-variant m_min by the margin plus 10 %
    ceil_all = CEIL + 1.1 * (mall_alt - CEIL)
    P(f"  MUTATE M2: ceiling planted at {ceil_all:.6f} for the every-variant comparison")
WORD_ALL = "WITHIN CEILING" if mall_alt <= ceil_all else "OVER CEILING"
P(f"  alt every-variant word: {WORD_ALL} (m_min {mall_alt:.6f} vs {ceil_all:.6f})")
check("S5 alt every-variant word is OVER CEILING at the record's A/F", WORD_ALL == "OVER CEILING")

# ------------------------------------------------------------------ S6 the registered c_F bracket
P("\n== S6 registered host-contamination bracket (KRR1 FROZEN_CRITERIA.md:42) on the c-stack m_min "
  "(MGL9 resp/, c stack only)")
M9R = "muse_glimmer_push/MGL9_g11a_assumptions/resp"
for f in FOOTS:
    b9, _ = stack(f"{M9R}/{f}_base")
    b3, _ = stack(f"{M3R}/{'canonical' if f == 'canonical' else 'alt'}")
    check(f"S6 MGL9 base equals MGL3 base ({f})", float(np.max(np.abs(b9 - b3))) == 0.0)
    for tag, cf in (("cF0005", 0.005), ("base", 0.013), ("cF0024", 0.024)):
        base, inc = stack(f"{M9R}/{f}_{tag}")
        c = [grade(base + m * inc)["chi2"] for m in (0.0, 0.5, 1.0)]
        a2, b2, c2 = (2 * c[2] - 4 * c[1] + 2 * c[0], -c[2] + 4 * c[1] - 3 * c[0], c[0])
        disc = b2 * b2 - 4 * a2 * (c2 - LINE)
        lo = (-b2 - math.sqrt(disc)) / (2 * a2) if disc >= 0 else float("nan")
        P(f"  {f:9s} c_F {cf:.3f}: c-stack chi^2 root m_min {lo:.6f}; ratio to A/F {lo / CEIL:.5f}x")
P("  note: c_F 0.005 / 0.024 are FAVOURABLE-corner ends; by FBR1 FROZEN_CRITERIA.md:41 a FAVOURABLE pass reads"
  " NOT DECIDED, never PASSES")

# ------------------------------------------------------------------ S7 the redshift of the ceiling
P("\n== S7 ceiling at the stack's redshift (information; the frozen text fixes z = 0.3, QW5:88)")
bins = jload(f"{M3R}/alt_bin0.json")["bins"]
N = np.array([b["N"] for b in bins], float); Z = np.array([b["z"] for b in bins])
zeff = float((N * Z).sum() / N.sum())
F05 = rows["canonical"]["0.5"]["F_ta"]


def F_of(z):
    return F03 + (F05 - F03) * (z - 0.3) / 0.2


ceff = (1 - F_of(zeff)) / F_of(zeff)
P(f"  count-weighted z_eff {zeff:.6f}; F {F_of(zeff):.8f}; A/F {ceff:.8f} (MGL3 printed 0.78565807)")
check("S7 z_eff ceiling reproduces MGL3's 0.78565807", abs(ceff - 0.78565807) < 5e-9)
for lab, m in (("canonical c-stack", ROOTS[("c", "canonical")][0]), ("alt c-stack", ROOTS[("c", "alt")][0]),
               ("canonical every-variant (chi^2)", ALLV["canonical"][0]), ("alt every-variant", mall_alt)):
    Fneed = 1 / (1 + m)
    zneed = 0.3 + (F03 - Fneed) / (F03 - F05) * 0.2
    P(f"  {lab:32s} m {m:.6f}: needs A/F >= m, i.e. F <= {Fneed:.6f}, z >= {zneed:.4f} (linear in FDP1's rows)")
P(f"  alt c-stack against the z_eff ceiling: ratio {ROOTS[('c', 'alt')][0] / ceff:.6f}x (still over)")

# ------------------------------------------------------------------ S8 LIP1 under A3
P("\n== S8 LIP1 (Li et al. v1) under addendum A3 (excluded as the first grade; information)")
lip = jload("closure_2026_12_16/LIP1_li_isolated_profile_test/lip1.json")["grades"]
for f in FOOTS:
    g = lip[f]
    absp = all(x["pass_"] for x in g["ABS"].values()) and g["ABS_p"] >= 0.01
    shp = all(x["pass_"] for x in g["SHAPE"].values()) and g["SHAPE_p"] >= 0.01
    both_fail_group = [k for k in g["ABS"] if k in g["SHAPE"] and not g["ABS"][k]["pass_"] and not g["SHAPE"][k]["pass_"]]
    chi_both = g["ABS_p"] < 0.01 and g["SHAPE_p"] < 0.01
    w = "PASSES" if absp and shp else ("FAILS" if both_fail_group or chi_both else "SPLIT")
    fails = [f"D-ABS {k} {x['nsig']:+.3f}" for k, x in g["ABS"].items() if not x["pass_"]] + \
            [f"D-SHAPE {k} {x['nsig']:+.3f}" for k, x in g["SHAPE"].items() if not x["pass_"]]
    var_words = g["fragility"]
    vm, vp = var_words["variant m"], var_words["variant p"]
    # A3 (b'), A3:33-35: PASSES iff PASSES in every variant; FAILS iff FAILS in every variant; else CANNOT BE DECIDED
    if w == "PASSES" and vm.startswith("PASSES") and vp.startswith("PASSES"):
        a3 = "PASSES"
    elif w == "FAILS" and vm.startswith("FAILS") and vp.startswith("FAILS"):
        a3 = "FAILS"
    else:
        a3 = "CANNOT BE DECIDED"
    P(f"  {f:9s} LIP1 word recomputed {w} (stored {g['word']}); failing groups {fails}; "
      f"D-ABS 0.5-1.1 Mpc A {g['ABS']['G1M']['A']:.4f} +- {g['ABS']['G1M']['sigma']:.4f}; variants m/p "
      f"{var_words['variant m']}/{var_words['variant p']} -> A3 (b') word {a3}")
    check(f"S8 LIP1 word {f} is SPLIT and A3 maps it to CANNOT BE DECIDED", w == g["word"] == "SPLIT" and a3 == "CANNOT BE DECIDED")

# ------------------------------------------------------------------ S9 KLG1 alt
P("\n== S9 KLG1 (record's own KiDS-Legacy stack; not survey-team data, so not D11a by PRX1:224)")
P("  alt 0.5-1.1 Mpc: A 1.209 +- 0.090, +2.32 sigma against the 2 sigma line (KLG1 RESULT.md:33): one group out")

# ------------------------------------------------------------------ S10 commit order
P("\n== S10 commit order (git log, read-only)")


def first_ct(path):
    try:
        out = subprocess.run(["git", "-C", REPO, "log", "--diff-filter=A", "--format=%ct %h", "--", path],
                             capture_output=True, text=True, timeout=60).stdout.split("\n")
        out = [x for x in out if x.strip()]
        ct, h = out[-1].split()
        return int(ct), h
    except Exception as exc:  # noqa: BLE001
        return None, str(exc)


ORDER = [
    ("KRR1 criteria (c_F bracket, FAVOURABLE corner)", "closure_2026_11_24/KRR1_kids_large_radius_reread/FROZEN_CRITERIA.md",
     "LENSING.md (m_min 0.836789 / 0.787286)", LEN),
    ("FBR1 criteria (pass line)", FBRF, "PRX1 registration", PRX),
    ("PRX1 registration", PRX, "KLG1 result", "closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/RESULT.md"),
    ("LENSING.md (m_min numbers)", LEN, "QW5_G11A_WITNESS criteria (C2, K1)", QW5),
    ("QW5_G11A_WITNESS criteria (UNIVERSAL)", QW5, "QW5_DONOR criteria (TABLE)",
     "qwen_4_push/AGENTS_2026_12_12/QW5_DONOR/FROZEN_CRITERIA.md"),
    ("LIP1 result (Li v1 read)", "closure_2026_12_16/LIP1_li_isolated_profile_test/RESULT.md", "A3 addendum", A3),
    ("QW11 report", QW11, "A3 addendum (Carl's decision 12-16)", A3),
    ("LENSING.md (m_min numbers)", LEN, "MGL13 criteria (neighbour f)", "muse_glimmer_push/MGL13_threshold_fmin/FROZEN_CRITERIA.md"),
    ("MGL13 result (f_min seen)", "muse_glimmer_push/MGL13_threshold_fmin/RESULT.md", "MGL19 criteria (base relocation)",
     "muse_glimmer_push/MGL19_base_relocation/FROZEN_CRITERIA.md"),
]
for la, pa, lb, pb in ORDER:
    ta, ha = first_ct(pa); tb, hb = first_ct(pb)
    ok = ta is not None and tb is not None and ta < tb
    P(f"  {la} [{ha}] before {lb} [{hb}]: {ok}")
    check(f"S10 order: {la} < {lb}", ok)

# ------------------------------------------------------------------ S11 text checks
P("\n== S11 text checks on the frozen G11a gate texts")


def text(path, a=None, b=None):
    with open(R(path), encoding="utf-8") as fh:
        ls = fh.read().split("\n")
    return "\n".join(ls[(a - 1 if a else 0):(b if b else len(ls))]).lower()


gate = {"FBR1 criteria": text(FBRF), "PRX1 section 6 (215-243)": text(PRX, 215, 243), "A3": text(A3)}
for name, t in gate.items():
    # "supply" in another sense (PRX1:220, "the external field does not supply the missing lensing") is not a clause
    has_supply = any(k in t for k in ("supply ceiling", "supply inequality", "supply condition", "supply bound",
                                      "universal addition", "a/f", "m f <=", "mf <="))
    P(f"  {name}: supply clause {'present' if has_supply else 'absent'}")
    check(f"S11 no supply clause in {name}", not has_supply)
for name, t in list(gate.items()) + [("QW5_G11A_WITNESS criteria", text(QW5))]:
    hit = [w for w in ("relocat", "f_min", "neighbour fraction", "interpolation fraction") if w in t]
    check(f"S11 no relocation / neighbour-f reading in {name}", not hit, f"{hit}")

# ------------------------------------------------------------------ summary
P("\n== SUMMARY (per footing, never pooled)")
for f in FOOTS:
    lo = ROOTS[("c", f)][0]
    P(f"  {f:9s} frozen K1 (c-stack): m_min {MMIN_PIN[f]:.6f} (record, line 73.683; exact line {lo:.6f}) / A/F "
      f"{CEIL:.10f} = {MMIN_PIN[f] / CEIL:.5f}x ({lo / CEIL:.5f}x) -> {WORD_C[f]}; "
      f"every-variant m_min {'%.6f' % (mall_alt if f == 'alt' else ALLV[f][0])}"
      f"{'' if f == 'alt' else ' (chi^2 bound)'} = "
      f"{(mall_alt if f == 'alt' else ALLV[f][0]) / CEIL:.5f}x; C2 at m 0.90: FAIL (footing-free)")
P(f"FAILED CHECKS: {len(FAILS)} {FAILS}")
P("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
sys.exit(1 if FAILS else 0)
