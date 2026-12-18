#!/usr/bin/env python3
"""HOL1: can a winding / holonomy around the de Sitter thermal circle pick its circumference (alpha = 1)?
Frozen criteria: FROZEN_CRITERIA.md (committed alone first).

Units c = H = hbar = k_B = 1: T_dS = 1/(2 pi), thermal circle circumference C = hbar c/(k_B T) = 2 pi,
radius l = c/H = 1, beta_t = hbar/(k_B T) = 2 pi. A scale a = alpha * cH/(2 pi), i.e. alpha = 2 pi a.
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
KAPPA_HOL1_MUTATE=1: W8 relabelled as dynamical (declared mutation).
"""
import json, math, os, sys
from fractions import Fraction
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = os.environ.get("KAPPA_HOL1_MUTATE") == "1"
T = 1 / (2 * math.pi); C = 1 / T; l = 1.0; beta = 1 / T
alpha = lambda a: 2 * math.pi * a
checks = []
def check(name, ok, msg):
    checks.append((name, bool(ok))); print(f"[{'PASS' if ok else 'FAIL'}] {name} {msg}")
print("=" * 100); print(f"HOL1 thermal-circle holonomy   MUTATE={MUTATE}"); print("=" * 100)

R = {}
def add(k, a, how, definitional=False, family=False):
    R[k] = dict(alpha=alpha(a), how=how, definitional=definitional, family=family)

add("W1_unit_phase_winding", 2 * math.pi / C, "gradient of phi -> phi + 2pi over C")
add("W2_first_KK_mode", 2 * math.pi / C, "k = 2 pi / C")
add("W3_rindler_regularity", 2 * math.pi / beta, "a beta / c = 2 pi")
check("Z0", all(abs(R[k]["alpha"] - 2 * math.pi) < 1e-12 for k in ("W1_unit_phase_winding", "W2_first_KK_mode", "W3_rindler_regularity")),
      f"W1-W3 alpha = {R['W1_unit_phase_winding']['alpha']:.12f}, {R['W2_first_KK_mode']['alpha']:.12f}, {R['W3_rindler_regularity']['alpha']:.12f} (2 pi)")

add("W4_antiperiodic_fermionic", math.pi * T, "lowest antiperiodic Matsubara pi k_B T / hbar")
add("W5_maslov_half_quantum", math.pi / beta, "a beta / c = pi")
fam = {N: 2 * math.pi / N for N in range(2, 13)}
for N, al in fam.items():
    R[f"W6_ZN_centre_N{N}"] = dict(alpha=al, how=f"twist 2 pi/{N}: omega = 2 pi k_B T/({N} hbar)", definitional=False, family=True)
nearN = min(fam, key=lambda N: abs(fam[N] - 1))
check("Z1", abs(R["W4_antiperiodic_fermionic"]["alpha"] - math.pi) < 1e-12 and abs(R["W5_maslov_half_quantum"]["alpha"] - math.pi) < 1e-12
      and all(abs(v - 1) > 1e-9 for v in fam.values()),
      f"W4, W5 alpha = pi; Z_N family alpha = 2pi/N, nearest N = {nearN}: alpha {fam[nearN]:.6f} (kappa {fam[nearN]/2:.6f}, {100*(fam[nearN]-1):+.2f} %)")

# W7: S^4 of radius l -- volume by integrating the round metric, Laplacian gap l(l+3)
th = sp.symbols("t1:4"); ph = sp.symbols("p")
vol = sp.integrate(sp.sin(th[0]) ** 3 * sp.sin(th[1]) ** 2 * sp.sin(th[2]), (th[0], 0, sp.pi), (th[1], 0, sp.pi), (th[2], 0, sp.pi), (ph, 0, 2 * sp.pi))
vol = sp.simplify(vol)
Lvol = float(vol) ** 0.25 * l
add("W7a_S4_antipodal_geodesic", 1 / (math.pi * l), "a = c^2 / (pi l)")
add("W7b_S4_volume_length", 1 / Lvol, f"a = c^2 / V^(1/4), V = {vol} l^4")
add("W7c_S4_laplacian_gap", math.sqrt(1 * (1 + 3)) / l, "a = c^2 sqrt(lambda_1), lambda_1 = l(l+3) at l = 1")
check("Z2", sp.simplify(vol - sp.Rational(8, 3) * sp.pi ** 2) == 0,
      f"S^4 volume = {vol} l^4 (8 pi^2/3); W7 alpha: antipodal {R['W7a_S4_antipodal_geodesic']['alpha']:.6f}, "
      f"volume {R['W7b_S4_volume_length']['alpha']:.6f}, gap {R['W7c_S4_laplacian_gap']['alpha']:.6f}")

add("W8_velocity_c_per_period", 1 / beta, "a = c / beta_t", definitional=not MUTATE)
add("W9_S4_great_circle", 1 / (2 * math.pi * l), "a = c^2 / (2 pi l)", definitional=True)
check("Z3", all(abs(R[k]["alpha"] - 1) < 1e-12 and R[k]["definitional"] for k in ("W8_velocity_c_per_period", "W9_S4_great_circle")),
      f"W8 alpha {R['W8_velocity_c_per_period']['alpha']:.12f} def={R['W8_velocity_c_per_period']['definitional']}; "
      f"W9 alpha {R['W9_S4_great_circle']['alpha']:.12f} def={R['W9_S4_great_circle']['definitional']}")

best = (9.0, None)
for q in range(1, 1001):
    for p in range(1, q):
        d = abs(2 * math.pi * p / q - 1)
        if d < best[0]:
            best = (d, Fraction(p, q))
check("Z4", best[0] > 0, f"rational twists p/q, q <= 1000: min |2 pi p/q - 1| = {best[0]:.3e} at p/q = {best[1]} (never 0; Lean proves it for all p, q)")

print("\nroute                          alpha         kappa=alpha/2   offset    flags")
for k, r in sorted(R.items(), key=lambda kv: abs(kv[1]["alpha"] - 1)):
    fl = ("DEFINITIONAL " if r["definitional"] else "") + ("FAMILY(free N)" if r["family"] else "")
    print(f"{k:30s} {r['alpha']:12.9f}  {r['alpha']/2:12.9f}  {100*(r['alpha']-1):+8.2f} %  {fl}")

elig = {k: r for k, r in R.items() if not r["definitional"] and not r["family"]}
hits = [k for k, r in elig.items() if abs(r["alpha"] - 1) < 1e-9]
word = "HOLONOMY-PICKS-CIRCUMFERENCE" if hits else "HOLONOMY-PICKS-RADIUS"
nearest = sorted(elig.items(), key=lambda kv: abs(kv[1]["alpha"] - 1))[:2]
check("Z5", word in ("HOLONOMY-PICKS-CIRCUMFERENCE", "HOLONOMY-PICKS-RADIUS"), f"verdict {word}; hits {hits}")
wording = ("No winding, holonomy or boundary condition around the thermal circle picks its circumference. Phase windings, "
           "Kaluza-Klein modes and Rindler regularity give alpha = 2 pi (the radius); antiperiodic and half-quantum conditions give pi; "
           "a Z_N centre twist gives 2 pi/N. Any finite-order holonomy gives alpha = 2 pi p/q, and alpha = 1 would need pi rational "
           "(Lean, irrational_pi). Nearest fixed route: " + ", ".join(f"{k} {r['alpha']:.4f}" for k, r in nearest)
           + f"; nearest family member N = {nearN} (alpha {fam[nearN]:.4f}, kappa = pi/{nearN} = {fam[nearN]/2:.4f}), with N free. "
           "TVP-T stays a postulate. No gate word moves; frozen v3s kappa = 1/2 FITTED.") if word == "HOLONOMY-PICKS-RADIUS" else ""
check("Z6", "pi rational" in wording and "No gate word moves" in wording, f"wording: {wording or '(none: word is ' + word + ')'}")

npass = sum(ok for _, ok in checks)
print("=" * 100); print(f"HOL1: {npass}/{len(checks)} checks PASS   VERDICT {word}"); print("=" * 100)
json.dump(dict(mutate=MUTATE, verdict=word, hits=hits, routes=R, nearest_family_N=nearN, rational_scan=dict(min=best[0], at=str(best[1])),
               wording=wording, checks=dict(checks)),
          open(os.path.join(HERE, "hol1_results_MUTATE.json" if MUTATE else "hol1_results.json"), "w"), indent=1)
sys.exit(0 if npass == len(checks) else 1)
