#!/usr/bin/env python3
"""TTH1: the thermal-time clock. Frozen criteria: FROZEN_CRITERIA.md (committed alone first).

Modular flow normalisation (Bisognano-Wichmann): Killing/boost rapidity eta = 2 pi s (s = modular parameter,
KMS at inverse temperature 1 in s). Proper-time rate of the rapidity for an observer with Killing surface
gravity kappa_g and redshift |xi|: d eta/d tau = kappa_g / (c |xi|) -> ds/dtau = kappa_g / (2 pi c |xi|).
Thermal time hypothesis (Connes-Rovelli): T = (hbar/k_B) ds/dtau. Proposal: a_T = c ds/dtau.
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
KAPPA_TTH1_MUTATE=1: rapidity used as the clock (eta = s, the 2 pi dropped) -- declared mutation.
"""
import json, math, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = os.environ.get("KAPPA_TTH1_MUTATE") == "1"
NORM = 1 if MUTATE else 2 * sp.pi            # eta = NORM * s
checks = []
def check(name, ok, msg):
    checks.append((name, bool(ok))); print(f"[{'PASS' if ok else 'FAIL'}] {name} {msg}")
print("=" * 100); print(f"TTH1 thermal-time clock   MUTATE={MUTATE}   (eta = {NORM} s)"); print("=" * 100)

c, hb, kB, a, H, r, G, rho = sp.symbols("c hbar k_B a H r G rho", positive=True)
def dsdtau(kappa_g, xi):                    # kappa_g: surface gravity in acceleration units; xi: redshift factor
    return kappa_g / (c * xi) / NORM
Tth = lambda rate: hb / kB * rate             # thermal time hypothesis

# G1 Rindler wedge: Killing surface gravity normalised to the observer -> kappa_g = a, xi = 1
T_rindler = Tth(dsdtau(a, 1))
T_unruh = hb * a / (2 * sp.pi * c * kB)
check("Z0", sp.simplify(T_rindler - T_unruh) == 0, f"G1 Rindler: T = {sp.simplify(T_rindler)}  vs Unruh {T_unruh}")

# G2 de Sitter origin: kappa_g = cH, xi = 1
T_origin = Tth(dsdtau(c * H, 1))
T_gh = hb * H / (2 * sp.pi * kB)
check("Z1", sp.simplify(T_origin - T_gh) == 0, f"G2 dS origin: T = {sp.simplify(T_origin)}  vs Gibbons-Hawking {T_gh}")

# G3 static observer at radius r: xi = sqrt(1 - H^2 r^2), a = c H^2 r / sqrt(1 - H^2 r^2) (c^2 a_proper ... in SI: a = c^2 H^2 r/(c^2 ...))
u = sp.symbols("u", positive=True)          # u = H r / c in (0,1)
xi = sp.sqrt(1 - u ** 2)
a_static = c * H * u / xi                    # proper acceleration of static observer at H r / c = u
T_r = Tth(dsdtau(c * H, xi))
T_dl = hb * sp.sqrt(a_static ** 2 + c ** 2 * H ** 2) / (2 * sp.pi * c * kB)
diff3 = sp.simplify(sp.expand(T_r ** 2 - T_dl ** 2))
num3 = max(abs(float((T_r - T_dl).subs({c: 1, H: 1, hb: 1, kB: 1, u: uu}))) for uu in (0.01, 0.3, 0.7, 0.99))
check("Z2", diff3 == 0 and num3 < 1e-12, f"G3 Tolman/Deser-Levin: T_r^2 - T_DL^2 = {diff3}; max numeric |diff| on u in (0.01..0.99) = {num3:.1e}")

# TT1 / TT2
aT = c * dsdtau(c * H, 1)
alpha_TT1 = sp.simplify(aT / (c * H / (2 * sp.pi)))
alpha_TT2 = sp.simplify((c * H) / (c * H / (2 * sp.pi)))
check("Z3", alpha_TT1 == 1 and sp.simplify(alpha_TT2 - 2 * sp.pi) == 0, f"TT1 a_T = c ds/dtau = {sp.simplify(aT)}: alpha = {alpha_TT1};  TT2 geometric rate: alpha = {alpha_TT2}")

# kappa: H^2 = 8 pi G rho/3; a0 = a_T sqrt(3 pi/8); kappa = a0/(c sqrt(G rho))
Hsub = sp.sqrt(8 * sp.pi * G * rho / 3)
kappa = sp.simplify((aT * sp.sqrt(3 * sp.pi / 8)).subs(H, Hsub) / (c * sp.sqrt(G * rho)))
foot = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
cn = 2.99792458e8
Hn = {f: math.sqrt(8 * math.pi / 3) * 2 * v / cn for f, v in foot.items()}
a0n = {f: float((aT * sp.sqrt(3 * sp.pi / 8)).subs({c: cn, H: Hn[f]})) for f in foot}
check("Z4", sp.simplify(kappa - sp.Rational(1, 2)) == 0 and all(abs(a0n[f] / foot[f] - 1) < 1e-12 for f in foot),
      f"kappa = {kappa}; a0 from the clock: canonical {a0n['canonical']:.9e} (record {foot['canonical']:.9e}), alt {a0n['alt']:.9e} (record {foot['alt']:.9e})")

guards = [ok for n, ok in checks if n in ("Z0", "Z1", "Z2")]
word = "THERMAL-TIME-GIVES-ALPHA-ONE" if (all(guards) and alpha_TT1 == 1) else "THERMAL-TIME-FAILS"
check("Z5", word == "THERMAL-TIME-GIVES-ALPHA-ONE", f"verdict {word} (guards {guards}, alpha {alpha_TT1})")
wording = ("The vacuum's modular (thermal-time) clock, normalised by the KMS condition and checked against the Unruh, "
           "Gibbons-Hawking and Deser-Levin temperatures, runs at ds/dtau = k_B T_dS/hbar = H/(2 pi) at the de Sitter origin, "
           "so a_T = c ds/dtau gives alpha = 1 and kappa = 1/2 with no tuned number. The identification a_T = c ds/dtau "
           "(the a0 clock is the thermal-time clock) is a physical postulate, not derived from an action; it replaces the bare "
           "choice alpha = 1. No gate word moves; frozen v3s kappa = 1/2 FITTED.") if word == "THERMAL-TIME-GIVES-ALPHA-ONE" else ""
check("Z6", "physical postulate" in wording and "No gate word moves" in wording, f"wording: {wording or '(none: ' + word + ')'}")

npass = sum(ok for _, ok in checks)
print("=" * 100); print(f"TTH1: {npass}/{len(checks)} checks PASS   VERDICT {word}"); print("=" * 100)
json.dump(dict(mutate=MUTATE, verdict=word, alpha_TT1=str(alpha_TT1), alpha_TT2=str(alpha_TT2), kappa=str(kappa),
               a0_from_clock=a0n, H_Lambda=Hn, wording=wording, checks=dict(checks)),
          open(os.path.join(HERE, "tth1_results_MUTATE.json" if MUTATE else "tth1_results.json"), "w"), indent=1)
sys.exit(0 if npass == len(checks) else 1)
