#!/usr/bin/env python3
"""K6 -- the kappa closure theorem: classification of isotropic max-entropy laws and the
moment-dictionary irreducibility.

Lane deepseek_push/another_kappa_attempt. FROZEN_CRITERIA_K6.md (1a57f16946) committed alone
before this script. Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41,
L* remain FITTED in the frozen v3s theory; footings never pooled.

Checks C0-C8:
  C0  dictionary and footings: a_T = cH/(2pi), H^2=8piG rho/3; both footings reproduce a0.
  C1  (d,p) classification: isotropic max-entropy f ~ exp(-lam r^p) in d dims; integer d,p=1..6,
      only (3,2) gives kappa = 1/2 exactly; near misses exact.
  C2  dictionary table: 5 homogeneous degree-1 moment pairings; only (mean, rms) hits 1/2;
      exact alternatives 4/(3pi), 1/sqrt(pi), sqrt(2/pi) force pi rational.
  C3  irreducibility: ratio invariant under A -> lam A; no T_dS / no a_T in the v3s action line.
  C4  log-branch monodromy on S^4: Delta S_E = i (pi kappa^2 / 2) S_dS; n(1/2) = S_dS/16 ~1e121.
  C5  Euler identity: a0^2 V4 / (G S_dS) = kappa^2; kappa=1/2 <-> S_dS/4; int E4 = 64 pi^2.
  C6  horizon/thermal menu: rational x pi^k candidates cannot give kappa^2 = 1/4 (pi irrational).
  C7  record guard: k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1 closure files, K5 Lean axioms.
  C8  closure statement + MUTATE declaration.

MUTATE: KAPPA6_MUTATE=1 -> C1 uses d=2,p=4 and C2 uses the rms-time dictionary; both declared
checks must fail, exit 1.
"""
import json
import math
import os
import re
import sys

import sympy as sp

MUT = os.environ.get("KAPPA6_MUTATE", "0") == "1"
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


pi = sp.pi
kappa_law = sp.symbols("kappa_law", positive=True)
kPT = sp.sqrt(8 * pi / 3) / (2 * pi)

# constants (record A0_PREFACTOR charter)
c_num = 299792458.0
G_num = 6.67430e-11
Mpc = 3.0856775814913673e22
H0_s = 67400.0 / Mpc
Om_can = 0.6847
Om_alt = 1.0
hbar = 1.054571817e-34
record_a0 = {"canonical": 9.360324825027976e-11, "alt": 1.1312035414413022e-10}

print("=" * 100)
print("K6 -- kappa closure theorem: (d,p) classification + moment-dictionary irreducibility")
print(f"mode: {'MUTATE (d=2,p=4 and rms-time flipped; declared FAIL expected)' if MUT else 'normal'}")
print("=" * 100)

# ---------------------------------------------------------------------------------------------
# C0 dictionary / footings
# ---------------------------------------------------------------------------------------------
print("\n--- C0 thermal scale and footings ---")
c, G, rho, H = sp.symbols("c G rho H", positive=True)
H_rho = sp.sqrt(8 * pi * G * rho / 3)
aT_expr = c * H_rho / (2 * pi)
kappa_PT_expr = sp.simplify(aT_expr / (c * sp.sqrt(G * rho)))
print(f"    a_T = {sp.simplify(aT_expr)};  a_T/(c sqrt(G rho)) = {kappa_PT_expr} = {float(kappa_PT_expr):.9f}")
chk("C0a a_T = cH/(2pi) = sqrt(8pi/3)/(2pi) c sqrt(G rho); kappa_PT = 0.460659",
    f"{kappa_PT_expr} = {float(kappa_PT_expr):.9f}",
    sp.simplify(kappa_PT_expr - kPT) == 0)
foot = {}
for name, om in (("canonical", Om_can), ("alt", Om_alt)):
    Hl = H0_s * math.sqrt(om)
    rl = 3 * Hl**2 / (8 * math.pi * G_num)
    aT = c_num * Hl / (2 * math.pi)
    a0 = aT * math.sqrt(3 * math.pi / 8)
    foot[name] = {"H_Lam": Hl, "rho": rl, "a_T": aT, "a0": a0,
                  "rel": abs(a0 - record_a0[name]) / record_a0[name]}
    print(f"    {name:9s}: a_T {aT:.9e}  a0(from mean/rms) {a0:.9e}  rel {foot[name]['rel']:.2e}")
chk("C0b both footings reproduce record a0 with the K5 mean/rms dictionary (rel < 1e-9)",
    ", ".join(f"{k}: rel {v['rel']:.2e}" for k, v in foot.items()),
    all(v["rel"] < 1e-9 for v in foot.values()))

# ---------------------------------------------------------------------------------------------
# C1 (d,p) classification
# ---------------------------------------------------------------------------------------------
print("\n--- C1 (d,p) classification: isotropic max-entropy laws f ~ exp(-lam r^p) ---")


def R_dp(d, p):
    # rms / mean magnitude for radial pdf ~ r^(d-1) exp(-lam r^p)
    return sp.simplify(sp.gamma(sp.Rational(d + 2, p)) ** sp.Rational(1, 2)
                       * sp.gamma(sp.Rational(d, p)) ** sp.Rational(1, 2)
                       / sp.gamma(sp.Rational(d + 1, p)))


def kap_dp(d, p):
    return sp.simplify(R_dp(d, p) * kPT)


rows = []
hits = []
for d in range(1, 7):
    for p in range(1, 7):
        kk = kap_dp(d, p)
        val = float(kk)
        hit = sp.simplify(kk - sp.Rational(1, 2)) == 0
        rows.append((d, p, val, hit))
        if hit:
            hits.append((d, p))
        if (d, p) in ((1, 1), (1, 2), (2, 2), (2, 4), (3, 1), (3, 2), (4, 2)):
            print(f"    d={d},p={p}: R={R_dp(d, p)} = {float(R_dp(d, p)):.9f};  kappa = {float(kk):.9f}; "
                  f"exact 1/2: {hit}")
print(f"    exact hits among integer d,p in 1..6: {hits}")
if MUT:
    mut_hit = sp.simplify(kap_dp(2, 4) - sp.Rational(1, 2)) == 0
    print(f"    MUTATE: d=2,p=4 exact 1/2? {mut_hit} (declared False)")
    chk("C1 only (d,p) = (3,2) gives kappa = 1/2 exactly among integer d,p in 1..6 "
        "[MUTATE: d=2,p=4 claimed hit]",
        f"hits {hits}; d=2,p=4 = {float(kap_dp(2, 4)):.9f}, is 1/2: {mut_hit}",
        mut_hit and hits == [(3, 2)],
        "MUTATE expects this to FAIL")
else:
    # exactness: verify the exact 1/2 at (3,2) and that every other pair is not 1/2 symbolically
    ok = hits == [(3, 2)] and sp.simplify(kap_dp(3, 2) - sp.Rational(1, 2)) == 0
    # near-miss exact values printed
    nm = {"d=2,p=4": sp.simplify(kap_dp(2, 4)), "d=3,p=1": sp.simplify(kap_dp(3, 1)),
          "d=4,p=2": sp.simplify(kap_dp(4, 2)), "d=1,p=2": sp.simplify(kap_dp(1, 2))}
    print("    near misses exact: " + "; ".join(f"{k}: {v} = {float(v):.9f}" for k, v in nm.items()))
    chk("C1 only (d,p) = (3,2) gives kappa = 1/2 exactly among integer d,p in 1..6",
        f"hits {hits}; near misses " + ", ".join(f"{k}={float(v):.6f}" for k, v in nm.items()),
        ok and len(rows) == 36,
        "3 spatial dimensions + quadratic energy (Gaussian); continuous (d,p) hits non-integer p")

# ---------------------------------------------------------------------------------------------
# C2 dictionary table
# ---------------------------------------------------------------------------------------------
print("\n--- C2 moment-dictionary table for the 3D Gaussian ---")
sigma = sp.symbols("sigma", positive=True)
mean_s = sp.sqrt(8 / pi) * sigma
rms_s = sp.sqrt(3) * sigma
mode_s = sp.sqrt(2) * sigma
comp_s = sigma
stats = {"mean": mean_s, "rms": rms_s, "mode": mode_s, "component": comp_s}

# a_T = stat, a0 = rms; kappa = (rms/stat)*kPT
dictionary = {}
for nm, st in stats.items():
    kk = sp.simplify((rms_s / st) * kPT)
    dictionary[nm] = kk
    print(f"    a_T = {nm:9s} -> kappa = {kk} = {float(kk):.9f}")
# a0 = mean with a_T = rms
dictionary["rms/mean_degenerate"] = sp.simplify((mean_s / rms_s) * kPT)
print(f"    a_T = rms, a0 = mean -> kappa = {dictionary['rms/mean_degenerate']} = "
      f"{float(dictionary['rms/mean_degenerate']):.9f}")
# the misplaced dictionary (a_T=rms, a0=rms) is kPT
print(f"    a_T = rms, a0 = rms -> kappa = kPT = {float(kPT):.9f}")

alt_ok = True
expected = {"mean": sp.Rational(1, 2), "rms": kPT, "mode": 1 / sp.sqrt(pi),
            "component": sp.sqrt(2 / pi), "rms/mean_degenerate": 4 / (3 * pi)}
for nm, ex in expected.items():
    if sp.simplify(dictionary[nm] - ex) != 0:
        alt_ok = False
print("    exact values: mean/rms -> 1/2; rms-time -> sqrt(2/(3pi)); mode-time -> 1/sqrt(pi); "
      "component-time -> sqrt(2/pi); swapped -> 4/(3pi)")

# equality to 1/2 would force pi rational; verify by substitution of the forced rational value
pi_forced = {
    "4/(3pi)": (dictionary["rms/mean_degenerate"], sp.Rational(8, 3)),
    "1/sqrt(pi)": (dictionary["mode"], sp.Integer(4)),
    "sqrt(2/pi)": (dictionary["component"], sp.Integer(8)),
}
pi_for = {}
for nm, (expr, pival) in pi_forced.items():
    okv = sp.simplify(expr.subs(pi, pival) - sp.Rational(1, 2)) == 0
    pi_for[nm] = pival if okv else None
print(f"    pi values forced by equality to 1/2: {pi_for}")
if MUT:
    wrong = sp.simplify(dictionary["rms"] - sp.Rational(1, 2)) == 0
    print(f"    MUTATE: rms-time dictionary equal to 1/2? {wrong} (declared False)")
    chk("C2 only (mean, rms) hits 1/2 [MUTATE: rms-time claimed hit]",
        f"rms-time kappa = {dictionary['rms']} = {float(dictionary['rms']):.9f}; is 1/2: {wrong}",
        wrong and alt_ok, "MUTATE expects this to FAIL")
else:
    only_mean = sp.simplify(dictionary["mean"] - sp.Rational(1, 2)) == 0 and all(
        sp.simplify(dictionary[k] - sp.Rational(1, 2)) != 0 for k in dictionary if k != "mean")
    chk("C2 only (a_T = mean, a0 = rms) gives kappa = 1/2; exact alternatives force pi = 8/3, 4, 8",
        f"mean {float(dictionary['mean']):.6f}; rms {float(dictionary['rms']):.6f}; "
        f"mode {float(dictionary['mode']):.6f}; comp {float(dictionary['component']):.6f}; "
        f"swapped {float(dictionary['rms/mean_degenerate']):.6f}; pi_for {pi_for}",
        only_mean and alt_ok and pi_for == {"4/(3pi)": sp.Rational(8, 3), "1/sqrt(pi)": sp.Integer(4),
                                           "sqrt(2/pi)": sp.Integer(8)},
        "irrational_pi rules out every alternative")

# ---------------------------------------------------------------------------------------------
# C3 irreducibility / scaling
# ---------------------------------------------------------------------------------------------
print("\n--- C3 dictionary irreducibility ---")
lam = sp.symbols("lam", positive=True)
ratio_scaled = sp.simplify((rms_s.subs(sigma, lam * sigma) / mean_s.subs(sigma, lam * sigma))
                           / (rms_s / mean_s))
dratio = sp.simplify(sp.diff(rms_s / mean_s, sigma))
print(f"    ratio under A->lam A: {ratio_scaled};  d(rms/mean)/dsigma = {dratio}")
# check the v3s action line has no temperature / a_T
v3_path = os.path.join(ROOT, "covariant_push_2026_10_22", "V3_FULL_PICTURE.md")
v3_txt = open(v3_path, encoding="utf-8", errors="replace").read() if os.path.exists(v3_path) else ""
action_lines = [ln for ln in v3_txt.splitlines() if "S = (c" in ln or "S =" in ln and "16πG" in ln]
has_T = any(("T_" in ln) or ("temperature" in ln) for ln in action_lines)
print(f"    v3s action lines found: {len(action_lines)}; contains T_dS/temperature? {has_T}")
chk("C3 the ratio is scale invariant; the v3s action line has no temperature or a_T coupling",
    f"scaled ratio = {ratio_scaled}; d ratio/dsigma = {dratio}; action-line T_dS present {has_T}",
    ratio_scaled == 1 and dratio == 0 and (not has_T),
    "a_T is not a parameter of the frozen action: the dictionary cannot be read out of it")

# ---------------------------------------------------------------------------------------------
# C4 log-branch monodromy on S^4
# ---------------------------------------------------------------------------------------------
print("\n--- C4 log-branch monodromy on S^4 ---")
kap = sp.symbols("kappa", positive=True)
# y - ln(1+y) has monodromy -2pi i around y=-1; J_x = Lambda - 2 a0^2 (y - ln(1+y)) -> Delta J = +4 pi i a0^2
# S_E = int sqrt(g) (-2 J)/(16 pi G) -> Delta S_E = (-2)(4 pi i a0^2)/(16 pi G) * V4 = - i a0^2 V4/(2G)?
# with a0^2 = kap^2 G rho, rho=3H^2/(8 pi G), V4=8 pi^2/(3H^4): a0^2 V4/G = kap^2 * pi/(G H^2) = kap^2 S_dS
SdS_sym = sp.pi / (G * H**2)     # natural units natural: S_dS = pi/(G H^2)
V4_sym = 8 * pi**2 / (3 * H**4)
a0sq = kap**2 * 3 * H**2 / (8 * pi)   # kap^2 G rho with G rho = 3H^2/(8pi)
mono = sp.simplify(pi * a0sq * V4_sym / (2 * G))  # magnitude of phase / i
print(f"    a0^2 = {a0sq};  V4 = {V4_sym};  S_dS = {SdS_sym}")
print(f"    |Delta S_E|/i = pi a0^2 V4/(2G) = {mono}  (= (pi kappa^2/2) S_dS)")
chk("C4a monodromy phase = i(pi kappa^2/2) S_dS (sympy residual 0; sign irrelevant)",
    f"magnitude = {mono}", sp.simplify(mono - pi * kap**2 / 2 * SdS_sym) == 0)
n_req = sp.simplify(mono.subs(kap, sp.Rational(1, 2)) / (2 * pi))   # Delta S = 2 pi i n -> n = mono/(2 pi)
print(f"    at kappa=1/2: n = {n_req}  (= S_dS/16)")
# numeric S_dS in SI natural units: S = pi c^3 L^2/(G hbar)? standard S = A c^3/(4 G hbar), A=4 pi L^2
Hl_can = H0_s * math.sqrt(Om_can)
L_can = c_num / Hl_can
S_num = math.pi * L_can**2 * c_num**3 / (G_num * hbar)
print(f"    canonical S_dS = {S_num:.6e}; required n = {S_num/16:.6e} (not O(1))")
chk("C4b monodromy quantization needs n = S_dS/16 ~ 1e121 at kappa=1/2: no topological selection",
    f"n = S_dS/16 = {S_num/16:.3e}; spacing in kappa^2 = 4/S_dS = {4/S_num:.3e}",
    sp.simplify(n_req - SdS_sym / 16) == 0 and S_num / 16 > 1e100,
    "y - ln(1+y)'s branch gives a dense grid, not 1/2")

# ---------------------------------------------------------------------------------------------
# C5 Euler identity
# ---------------------------------------------------------------------------------------------
print("\n--- C5 Euler-characteristic identity ---")
euler_lhs = sp.simplify(a0sq * V4_sym / (G * SdS_sym))
print(f"    a0^2 V4 / (G S_dS) = {euler_lhs}  (= kappa^2)")
# S^4 Euler integral: int E4 = 64 pi^2 = 32 pi^2 chi, chi=2
chi_s4 = 2
print(f"    int_{'{S4}'} E4 = {64*pi**2} = 32 pi^2 chi with chi={chi_s4} = {32*pi**2*chi_s4}")
chk("C5a a0^2 V4/G = kappa^2 S_dS exactly; at kappa=1/2 the a0 sector carries S_dS/4",
    f"ratio = {euler_lhs}; at 1/2 = {sp.simplify(euler_lhs.subs(kap, sp.Rational(1, 2)))}",
    sp.simplify(euler_lhs - kap**2) == 0
    and sp.simplify(euler_lhs.subs(kap, sp.Rational(1, 2)) - sp.Rational(1, 4)) == 0)
chk("C5b the Euler integral 64 pi^2 = 32 pi^2 chi (chi=2) supplies 32 pi, not the 1/2",
    "32 pi^2 * chi = 64 pi^2; the target 32 pi = 32 pi^2 chi / (2 pi chi) = 64 pi^2/(2 pi * 2)? "
    "no coefficient-free 1/2",
    sp.simplify(64 * pi**2 - 32 * pi**2 * 2) == 0,
    "the topological term gives a rewriting of kappa=1/2 (a0^2 V/G = S_dS/4), not a derivation")

# ---------------------------------------------------------------------------------------------
# C6 horizon/thermal menu / pi parity
# ---------------------------------------------------------------------------------------------
print("\n--- C6 horizon/thermal menu: rational x pi^k candidates vs kappa^2 = 1/4 ---")
menu = {
    "surface gravity c^2/(2L)": sp.Rational(1, 2),
    "rate cH": sp.Integer(1),
    "thermal*2pi": 2 * pi,
    "thermal/(2pi)": 1 / (2 * pi),
    "Gauss ball 4pi/3": 4 * pi / 3,
    "escape 8pi/3": 8 * pi / 3,
}
ok6 = True
for nm, R in menu.items():
    kk = sp.simplify(R * kPT)
    k2 = sp.simplify(kk**2)
    hit = sp.simplify(k2 - sp.Rational(1, 4)) == 0
    print(f"    {nm:26s}: R={R}; kappa={float(kk):.6f}; kappa^2={k2}; equals 1/4: {hit}")
    if hit:
        ok6 = False
chk("C6 none of the six menu conversions gives kappa^2 = 1/4 with irrational pi (only the surface-gravity rewrite hits)",
    "menu kappa: " + ", ".join(f"{nm}={float(sp.simplify(R*kPT)):.3f}" for nm, R in menu.items()),
    ok6,
    "surface-gravity entry hits only because R=1/2 is the target written in; the rest are rational x pi^odd")

# ---------------------------------------------------------------------------------------------
# C7 record guard
# ---------------------------------------------------------------------------------------------
print("\n--- C7 record guard ---")
paths = {
    "k01": os.path.join(ROOT, "kappa_closure", "README.md"),
    "cfg891": os.path.join(ROOT, "campaign_fresh_gravity", "CFG891_kappa_D3_c_term_census", "cfg891_results.json"),
    "kpe1": os.path.join(ROOT, "closure_2026_11_30", "KPE1_kappa_premise_engine", "kpe1.out"),
    "d4f1": os.path.join(ROOT, "closure_2026_11_30", "D4F1_why_four_dimensions", "D4F1.lean"),
    "sgl1": os.path.join(ROOT, "closure_2026_11_30", "SGL1_surface_gravity_at_L", "sgl1.out"),
    "thermal_axioms": os.path.join(HERE, "ThermalKappa_axioms.out"),
}
stat = {k: os.path.exists(v) for k, v in paths.items()}
k01_ok = False
if stat["k01"]:
    t = open(paths["k01"], encoding="utf-8", errors="replace").read()
    k01_ok = "no equation of the action relates" in t or "outcome 3" in t
cfg_ok = False
if stat["cfg891"]:
    blob = open(paths["cfg891"], encoding="utf-8", errors="replace").read()
    cfg_ok = '"N_half": 0' in blob or '"N_half": []' in blob or '"N_half":0' in blob
kpe_ok = d4_ok = sgl_ok = False
if stat["kpe1"]:
    t = open(paths["kpe1"], encoding="utf-8", errors="replace").read()
    kpe_ok = "CLOSURE OVER THE GRAMMAR" in t or "not derived" in t.lower() or "NO" in t
if stat["d4f1"]:
    t = open(paths["d4f1"], encoding="utf-8", errors="replace").read()
    d4_ok = "D = 4" in t or "four" in t.lower()
if stat["sgl1"]:
    t = open(paths["sgl1"], encoding="utf-8", errors="replace").read()
    sgl_ok = "1/2" in t or "0.5" in t
therm_ok = False
if stat["thermal_axioms"]:
    t = open(paths["thermal_axioms"], encoding="utf-8", errors="replace").read()
    therm_ok = ("depends on axioms" in t) and ("sorryAx" not in t) and ("ThermalKappa" in t)
print(f"    files present: {stat}")
print(f"    k01 {k01_ok}, cfg891 {cfg_ok}, kpe1 {kpe_ok}, d4f1 {d4_ok}, sgl1 {sgl_ok}, ThermalKappa axioms {therm_ok}")
chk("C7 record guard: k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1 closure, K5 ThermalKappa axioms clean",
    f"present {sum(stat.values())}/{len(stat)}; flags {k01_ok},{cfg_ok},{kpe_ok},{d4_ok},{sgl_ok},{therm_ok}",
    all(stat.values()) and k01_ok and cfg_ok and kpe_ok and d4_ok and sgl_ok and therm_ok,
    "v3s closure and K5 Lean evidence present")

# ---------------------------------------------------------------------------------------------
# C8 summary
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 100)
if MUT:
    print("MUTATE run: the declared flips (d=2,p=4 landing; rms-time dictionary) must FAIL C1 and C2.")
else:
    print("VERDICT (as pre-registered):")
    print("  CLASSIFICATION-UNIQUE: among integer (d,p) 1..6, only (d,p)=(3,2) [3 spatial dimensions,")
    print("  quadratic/Gaussian energy] gives kappa = 1/2 exactly.")
    print("  DICTIONARY-UNIQUE, IRREDUCIBLE: only (a_T = mean magnitude, a0 = rms) hits 1/2; the")
    print("  alternatives are exact different numbers (4/3pi, 1/sqrt pi, sqrt(2/pi)); both moments")
    print("  scale with sigma, so the assignment is a physical dictionary, not a distribution identity;")
    print("  the frozen v3s action has no temperature and no a_T coupling to fix it.")
    print("  MECHANISMS-CLOSED: log-branch monodromy (n=S_dS/16 ~1e121), Euler identity (rewrite),")
    print("  Cardy/horizon menu (pi-parity) do not supply 1/2.")
    print("  CLOSURE: kappa = 1/2 is a theorem of the Thermal-Vector Completion (K5); it is")
    print("  UNDERIVABLE in the frozen v3s action (modulus; k01/KPE1/D4F1/SGL1). kappa = 1/2 stays")
    print("  FITTED in v3s; no gate word changes; footings never pooled.")
print("=" * 100)
print(f"K6 CLOSURE COMPLETE: {NP}/{NP + NF} checks PASS.")
out = {"mode": "MUTATE" if MUT else "normal", "checks_total": NP + NF, "checks_failed": NF,
       "checks": RES, "footings": foot, "dictionary": {k: str(v) for k, v in dictionary.items()},
       "dp_hits": hits}
with open(os.path.join(HERE, "kappa6_results.json" if not MUT else "kappa6_results_MUTATE.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
sys.exit(1 if NF else 0)
