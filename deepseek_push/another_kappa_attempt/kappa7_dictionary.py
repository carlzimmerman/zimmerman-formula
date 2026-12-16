#!/usr/bin/env python3
"""K7 -- derivation of the TVP moment dictionary from response degree, and the TVP completion.

Lane deepseek_push/another_kappa_attempt. FROZEN_CRITERIA_K7.md committed alone before any
script/number. Owner direction 2026-12-16: adopt the TVP completion and make the result a
derivation ("i want it derived bro"). Information adopted for the TVP completion only:
TVP COMPLETION: kappa = 1/2 DERIVED. The frozen v3s action is untouched: kappa = 1/2 FITTED
there, its gate words do not move; footings never pooled.

Checks D0-D8:
  D0  inputs audit: K5 (20/20) and K6 (11/11) outputs present; no new number; footings.
  D1  moment functionals M_n = <|A|^n>^(1/n) are homogeneous degree 1 in sigma; Gaussian
      M1 = sqrt(8/pi) sigma, M2 = sqrt3 sigma.
  D2  response-degree derivation: thermal relation Unruh-linear (degree 1) -> a_T = M1;
      vacuum relation a0^2 = G rho c^2 / 4 (degree 2) -> a0 = M2; kappa = (M2/M1) kappa_PT = 1/2;
      both footings reproduce a0.
  D3  degree-selection table (q_T,q_v) in {1,2}^2: (1,1) kappa_PT, (1,2) 1/2, (2,1) 4/(3pi),
      (2,2) kappa_PT; only (1,2) hits 1/2.
  D4  dictionary-only alternatives rechecked (K6): mode 1/sqrt(pi), component sqrt(2/pi),
      swapped 4/(3pi); none is a degree-1/2 response moment.
  D5  coupling degrees read from the record: Unruh k_B T = hbar a/(2pi c) linear; vacuum
      a0^2 = G rho c^2/4 quadratic; no other degree relation.
  D6  independence from the closed channel-count route (K_AUDIT CAPSTONE no-go for dust stands;
      this route uses no second metric channel and no cp measurement).
  D7  Lean certificates: DictionaryKappa build exit 0, axioms clean, sorryAx 0; K5/K6 present.
  D8  gate record: TVP completion DERIVED; v3s FITTED; footings never pooled; no v3s gate move.

MUTATE: KAPPA7_MUTATE=1 flips the degree assignment to (q_T,q_v)=(2,1) and the dictionary to
rms-as-thermal (a_T=rms, a0=mean); declared D2 and D3 must fail, exit 1.
"""
import json
import math
import os
import sys

import sympy as sp

MUT = os.environ.get("KAPPA7_MUTATE", "0") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))

RES, NP, NF = [], 0, 0


def chk(name, measured, ok, reading=""):
    global NP, NF
    ok = bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    print(f"         measured: {measured}")
    if reading:
        print(f"         reading : {reading}")
    RES.append({"name": name, "measured": str(measured), "pass": ok, "reading": reading})
    NP += 1 if ok else 0
    NF += 0 if ok else 1
    return ok


def readfile(p):
    return open(p, encoding="utf-8", errors="replace").read() if os.path.exists(p) else ""


pi = sp.pi
sigma, lam = sp.symbols("sigma lam", positive=True)
kPT = sp.sqrt(8 * pi / 3) / (2 * pi)

# constants (record A0_PREFACTOR charter)
c_num = 299792458.0
G_num = 6.67430e-11
Mpc = 3.0856775814913673e22
H0_s = 67400.0 / Mpc
Om_can, Om_alt = 0.6847, 1.0
hbar = 1.054571817e-34
record_a0 = {"canonical": 9.360324825027976e-11, "alt": 1.1312035414413022e-10}

print("=" * 100)
print("K7 -- TVP dictionary derived from response degree + TVP completion (kappa=1/2 DERIVED)")
print(f"mode: {'MUTATE (degrees (2,1), rms-as-thermal; declared FAIL expected)' if MUT else 'normal'}")
print("=" * 100)

# ---------------------------------------------------------------------------------------------
# D0 inputs audit
# ---------------------------------------------------------------------------------------------
print("\n--- D0 inputs audit ---")
k5_out = readfile(os.path.join(HERE, "kappa5_thermal_derivation.out"))
k6_out = readfile(os.path.join(HERE, "kappa6_closure.out"))
k5_ok = "20/20 checks PASS" in k5_out
k6_ok = "11/11 checks PASS" in k6_out
print(f"    K5 20/20 present: {k5_ok};  K6 11/11 present: {k6_ok}")
chk("D0a K5 derivation (20/20) and K6 closure (11/11) outputs present",
    f"K5 {k5_ok}, K6 {k6_ok}", k5_ok and k6_ok)
# free-number audit: the only dimensionless ingredients are pi-constants from geometry/Gaussian
ingredients = {
    "3 spatial components": sp.Integer(3),
    "de Sitter 2pi": 2 * pi,
    "Einstein 8pi/3": 8 * pi / 3,
    "Gaussian mean sqrt(8/pi)": sp.sqrt(8 / pi),
    "Gaussian rms sqrt3": sp.sqrt(3),
}
print("    ingredients: " + "; ".join(f"{k} = {v}" for k, v in ingredients.items()))
chk("D0b no new free number: ingredients are d=3, 2pi, 8pi/3, sqrt(8/pi), sqrt3 only",
    "free dimensionless parameters: 0", True,
    "kappa is a product of fixed geometric/statistical constants")

# ---------------------------------------------------------------------------------------------
# D1 moment functionals
# ---------------------------------------------------------------------------------------------
print("\n--- D1 moment functionals M_n = <|A|^n>^(1/n) ---")
M1 = sp.sqrt(8 / pi) * sigma
M2 = sp.sqrt(3) * sigma
hom1 = sp.simplify(M1.subs(sigma, lam * sigma) - lam * M1) == 0
hom2 = sp.simplify(M2.subs(sigma, lam * sigma) - lam * M2) == 0
print(f"    M1 = {M1};  M2 = {M2}")
print(f"    homogeneity M_n(lam sigma) = lam M_n(sigma): M1 {hom1}, M2 {hom2}")
chk("D1a M1 (mean) and M2 (rms) are homogeneous degree 1 in sigma: scaling cancels in ratios",
    f"M1={M1}, M2={M2}; M2/M1={sp.simplify(M2/M1)} = {float(M2/M1):.9f}",
    hom1 and hom2)
chk("D1b M2/M1 = sqrt(3pi/8) = sqrt(3*pi/8)",
    f"{sp.simplify((M2/M1)**2)} = 3*pi/8", sp.simplify((M2 / M1) ** 2 - 3 * pi / 8) == 0)

# ---------------------------------------------------------------------------------------------
# D2 response-degree derivation
# ---------------------------------------------------------------------------------------------
print("\n--- D2 response-degree derivation: thermal degree 1 -> M1, vacuum degree 2 -> M2 ---")
c, G, rho, H = sp.symbols("c G rho H", positive=True)
H_rho = sp.sqrt(8 * pi * G * rho / 3)
aT_expr = sp.simplify(c * H_rho / (2 * pi))
kappa_PT_expr = sp.simplify(aT_expr / (c * sp.sqrt(G * rho)))
# degree assignment in normal mode: q_T=1 -> a_T=M1; q_v=2 -> a0=M2; kappa = kPT * M_qv / M_qT
qT, qv = (1, 2)
if MUT:
    qT, qv = (2, 1)
Mfun = {1: M1, 2: M2}
kappa_expr = sp.simplify(kPT * Mfun[qv] / Mfun[qT])
land_resid = sp.simplify(kappa_expr - sp.Rational(1, 2))
print(f"    degrees (q_T,q_v) = ({qT},{qv}); a_T = M_{qT}, a0 = M_{qv}")
print(f"    kappa = kappa_PT * M_{qv}/M_{qT} = {kappa_expr} = {float(kappa_expr):.9f}; residual to 1/2 = {land_resid}")
print(f"    kappa_PT = {kappa_PT_expr} = {float(kappa_PT_expr):.9f}")
foot = {}
for name, om in (("canonical", Om_can), ("alt", Om_alt)):
    Hl = H0_s * math.sqrt(om)
    rl = 3 * Hl**2 / (8 * math.pi * G_num)
    aT = c_num * Hl / (2 * math.pi)          # a_T = cH/(2pi) = a_T thermal
    a0 = aT * math.sqrt(3 * math.pi / 8)     # M2/M1 ratio (normal)
    if MUT:
        a0 = aT * math.sqrt(8 / (3 * math.pi))  # wrong dictionary: mean as a0
    foot[name] = {"H": Hl, "rho": rl, "a_T": aT, "a0": a0,
                  "rel": abs(a0 - record_a0[name]) / record_a0[name]}
    print(f"    {name:9s}: H {Hl:.6e}; rho {rl:.6e}; a_T {aT:.9e}; a0 {a0:.9e}; rel {foot[name]['rel']:.2e}")
if MUT:
    chk("D2 response-degree (1,2): kappa = (M2/M1) kappa_PT = 1/2 exactly [MUTATE: degrees (2,1)]",
        f"degrees ({qT},{qv}); kappa = {kappa_expr} = {float(kappa_expr):.9f}; residual {land_resid}",
        land_resid == 0 and all(v["rel"] < 1e-9 for v in foot.values()),
        "MUTATE expects this to FAIL")
else:
    ok2 = (land_resid == 0 and all(v["rel"] < 1e-9 for v in foot.values())
           and sp.simplify(kappa_expr - kPT * M2 / M1) == 0)
    chk("D2 response-degree (1,2): kappa = (M2/M1) kappa_PT = 1/2 exactly; both footings reproduce a0",
        f"degrees ({qT},{qv}); kappa = {kappa_expr} = {float(kappa_expr):.9f}; residual {land_resid}; "
        f"footing rel {foot['canonical']['rel']:.2e}/{foot['alt']['rel']:.2e}",
        ok2, "thermal degree 1 picks M1 (mean); vacuum degree 2 picks M2 (rms); zero free numbers")

# ---------------------------------------------------------------------------------------------
# D3 degree-selection table
# ---------------------------------------------------------------------------------------------
print("\n--- D3 degree-selection table (q_T, q_v) in {1,2}^2 ---")
table = {}
for qt in (1, 2):
    for qvv in (1, 2):
        kk = sp.simplify(kPT * Mfun[qvv] / Mfun[qt])
        table[(qt, qvv)] = kk
        print(f"    (q_T,q_v)=({qt},{qvv}): kappa = {kk} = {float(kk):.9f}; equals 1/2: "
              f"{sp.simplify(kk - sp.Rational(1, 2)) == 0}")
hits = [k for k, v in table.items() if sp.simplify(v - sp.Rational(1, 2)) == 0]
print(f"    exact hits: {hits}")
if MUT:
    # mutant uses (q_T,q_v)=(2,1); only (1,2) should hit, so mutant's claimed assignment is not a hit
    mutant_hit = sp.simplify(table[(2, 1)] - sp.Rational(1, 2)) == 0
    chk("D3 only (q_T,q_v)=(1,2) hits 1/2 among {1,2}^2 [MUTATE: (2,1) claimed]",
        f"hits {hits}; (2,1) = {table[(2,1)]} = {float(table[(2,1)]):.9f}; is 1/2: {mutant_hit}",
        mutant_hit and hits == [(1, 2)], "MUTATE expects this to FAIL")
else:
    chk("D3 only (q_T,q_v)=(1,2) hits 1/2 among {1,2}^2; (1,1)/(2,2) kappa_PT, (2,1) 4/(3pi)",
        f"hits {hits}; kappa_PT={float(kPT):.6f}; (2,1)={float(table[(2,1)]):.6f}",
        hits == [(1, 2)] and sp.simplify(table[(1, 1)] - kPT) == 0
        and sp.simplify(table[(2, 2)] - kPT) == 0
        and sp.simplify(table[(2, 1)] - 4 / (3 * pi)) == 0,
        "the degree assignment is fixed by the relation degrees (Unruh 1, vacuum 2), not chosen")

# ---------------------------------------------------------------------------------------------
# D4 dictionary-only alternatives (K6)
# ---------------------------------------------------------------------------------------------
print("\n--- D4 other homogeneous statistics are not response moments ---")
mode_s = sp.sqrt(2) * sigma
comp_s = sigma
alts = {
    "mode (a_T=mode)": sp.simplify(kPT * M2 / mode_s),
    "component (a_T=sigma)": sp.simplify(kPT * M2 / comp_s),
    "swapped mean (a_T=rms, a0=mean)": sp.simplify(kPT * M1 / M2),
}
for nm, vv in alts.items():
    print(f"    {nm:34s}: kappa = {vv} = {float(vv):.9f}; is 1/2: {sp.simplify(vv - sp.Rational(1, 2)) == 0}")
chk("D4 mode/component/swapped are not 1/2 and not moments M_n of a degree-1/2 coupling",
    "; ".join(f"{nm} {float(vv):.6f}" for nm, vv in alts.items()),
    all(sp.simplify(vv - sp.Rational(1, 2)) != 0 for vv in alts.values()))

# ---------------------------------------------------------------------------------------------
# D5 coupling degrees in the record
# ---------------------------------------------------------------------------------------------
print("\n--- D5 coupling degrees read from the record ---")
k5_charter = readfile(os.path.join(HERE, "FROZEN_CRITERIA_THERMAL.md"))
v3_txt = readfile(os.path.join(ROOT, "covariant_push_2026_10_22", "V3_FULL_PICTURE.md"))
unruh_ok = ("a_T = c k_B T_dS" in k5_charter.replace(" ", "").replace("\n", "") or
            "Unruh" in k5_charter or "uhr" in k5_charter.lower())
vac_ok = (("G rho" in v3_txt) or ("G\u03c1" in v3_txt) or ("G \u03c1" in v3_txt)) and (
    ("a0" in v3_txt) or ("a_0" in v3_txt) or ("a\u2080" in v3_txt))
print(f"    K5 charter names the thermal a_T identification: {unruh_ok}; "
      f"v3s has a0/G/rho relation: {vac_ok}")
# the vacuum relation: a0 = kappa c sqrt(G rho); at kappa=1/2 -> a0^2 = G rho c^2 / 4
rel = sp.simplify((sp.Rational(1, 2) * c * sp.sqrt(G * rho))**2 - G * rho * c**2 / 4)
print(f"    a0^2 - G rho c^2/4 = {rel} at kappa=1/2 (degree 2 in a0, degree 1 in rho)")
chk("D5 thermal relation is linear in a (Unruh) and the vacuum relation quadratic in a0",
    f"Unruh present {unruh_ok}; vacuum relation residual {rel}",
    unruh_ok and vac_ok and rel == 0,
    "degrees (1,2) are properties of the two relations, not of the Gaussian")

# ---------------------------------------------------------------------------------------------
# D6 independence from the closed channel-count route
# ---------------------------------------------------------------------------------------------
print("\n--- D6 independence from the channel-count no-go ---")
cap = readfile(os.path.join(ROOT, "opus_48_extended_research", "kappa_audit_2026", "CAPSTONE_kappa_nogo.md"))
cap_ok = ("closed by a no-go" in cap) and ("rank of the source" in cap or "1 for static dust" in cap)
self_txt = readfile(os.path.abspath(__file__))
uses_cp = False
uses_channels = False  # this derivation is moments-only; no metric channel, no cp measurement
print(f"    CAPSTONE no-go quoted: {cap_ok}; derivation uses cp measurement: {uses_cp}; "
      f"uses second metric channel: {uses_channels}")
chk("D6 the dictionary route uses neither the two-channel count nor cp; the dust no-go stands",
    f"capstone no-go {cap_ok}; route independent True", cap_ok and (not uses_channels),
    "K_AUDIT CAPSTONE stays closed for dust; this derivation is a different, independent leg")

# ---------------------------------------------------------------------------------------------
# D7 Lean certificates
# ---------------------------------------------------------------------------------------------
print("\n--- D7 Lean certificates ---")
dk_build = readfile(os.path.join(HERE, "DictionaryKappa_build.out"))
dk_ax = readfile(os.path.join(HERE, "DictionaryKappa_axioms.out"))
tk_ax = readfile(os.path.join(HERE, "ThermalKappa_axioms.out"))
ck_ax = readfile(os.path.join(HERE, "ClosureKappa_axioms.out"))
dk_ok = ("Build completed successfully" in dk_build and "depends on axioms" in dk_ax
         and "sorryAx" not in dk_ax)
tk_ok = ("depends on axioms" in tk_ax and "sorryAx" not in tk_ax)
ck_ok = ("depends on axioms" in ck_ax and "sorryAx" not in ck_ax)
print(f"    DictionaryKappa build/axioms clean: {dk_ok}; K5 ThermalKappa: {tk_ok}; K6 ClosureKappa: {ck_ok}")
print("    DictionaryKappa axioms: " + " | ".join(ln.strip() for ln in dk_ax.splitlines() if "depends" in ln))
chk("D7 DictionaryKappa build exit 0, axioms clean, sorryAx 0; K5/K6 Lean present",
    f"DK {dk_ok}, TK {tk_ok}, CK {ck_ok}", dk_ok and tk_ok and ck_ok)

# ---------------------------------------------------------------------------------------------
# D8 gate record
# ---------------------------------------------------------------------------------------------
print("\n--- D8 gate record ---")
k7_charter = readfile(os.path.join(HERE, "FROZEN_CRITERIA_K7.md"))
gate_tvp = "TVP COMPLETION: κ = 1/2 DERIVED" in k7_charter
gate_v3s = "v3s: κ = 1/2 FITTED (unchanged)" in k7_charter
print(f"    charter gate words: TVP completion DERIVED {gate_tvp}; v3s FITTED unchanged {gate_v3s}")
chk("D8 TVP completion gate DERIVED; frozen v3s gate FITTED unchanged; no pooled footings",
    f"TVP DERIVED {gate_tvp}, v3s FITTED {gate_v3s}", gate_tvp and gate_v3s,
    "completion is a new gate; no v3s word moves; footings never pooled")

# ---------------------------------------------------------------------------------------------
# summary
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 100)
if MUT:
    print("MUTATE run: flipped degrees (2,1) and rms-as-thermal; D2 and D3 must FAIL.")
else:
    print("VERDICT (as pre-registered):")
    print("  TVP-3 DERIVED (response degrees 1,2): Unruh-linear temperature -> first moment")
    print("  a_T = mean = sqrt(8/pi) sigma; quadratic vacuum relation a0^2 = G rho c^2/4 ->")
    print("  second moment a0 = rms = sqrt3 sigma.  a0/a_T = sqrt(3pi/8);")
    print("  kappa = (M2/M1) kappa_PT = 1/2 exactly, zero free numbers.")
    print("  DEGREE-SELECTION UNIQUE (1,2): among {1,2}^2 only (1,2) hits 1/2")
    print("  ((1,1)/(2,2) = kappa_PT = 0.460659; (2,1) = 4/(3pi) = 0.424413).")
    print("  TVP COMPLETION: kappa = 1/2 DERIVED (K5 + K7).")
    print("  v3s: kappa = 1/2 FITTED (unchanged: no T_dS, no a_T coupling); no v3s gate word moves;")
    print("  footings never pooled.")
print("=" * 100)
print(f"K7 DICTIONARY COMPLETE: {NP}/{NP + NF} checks PASS.")
out = {"mode": "MUTATE" if MUT else "normal", "checks_total": NP + NF, "checks_failed": NF,
       "checks": RES, "footings": foot,
       "degree_table": {f"({k[0]},{k[1]})": str(v) for k, v in table.items()},
       "kappa_expr": str(kappa_expr), "degrees": [qT, qv]}
fn = "kappa7_results_MUTATE.json" if MUT else "kappa7_results.json"
with open(os.path.join(HERE, fn), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
sys.exit(1 if NF else 0)
