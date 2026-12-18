#!/usr/bin/env python3
"""AFA1: can an action fix alpha = 1 (TVP-T)? Frozen criteria: FROZEN_CRITERIA.md (committed alone first).

alpha := a_T / (cH/2pi) for thermal-scale routes (type T); alpha_eq := a0 / (cH/2pi) / sqrt(3pi/8) for routes
that give the MOND scale directly (type D); type C is the TVP-1 normalisation coupling.
Units: c = H = hbar = k_B = 1, so T_dS = 1/(2pi) and cH/(2pi) = 1/(2pi).
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
KAPPA_AFA1_MUTATE=1: T6 (the hbar omega = kT definition) relabelled as dynamical (declared mutation).
"""
import json, math, os, sys
import sympy as sp
import mpmath as mp
from scipy import integrate, optimize

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = os.environ.get("KAPPA_AFA1_MUTATE") == "1"
mp.mp.dps = 30
T = 1 / (2 * math.pi)            # de Sitter temperature in units hbar = c = k_B = H = 1
UNIT = 1 / (2 * math.pi)         # cH/(2 pi)
R38 = math.sqrt(3 * math.pi / 8)
checks = []
def check(name, ok, msg):
    checks.append((name, bool(ok))); print(f"[{'PASS' if ok else 'FAIL'}] {name} {msg}")
print("=" * 100); print(f"AFA1 alpha from action   MUTATE={MUTATE}"); print("=" * 100)

routes = {}
def add(key, kind, alpha, how, definitional=False):
    routes[key] = dict(kind=kind, alpha=float(alpha), how=how, definitional=definitional)

# ---- type T: kinematic / horizon routes (computed from their formulas)
a_unruh = 2 * math.pi * T                             # Unruh: T_U = a/(2pi) = T_dS
add("T1_unruh_detector", "T", a_unruh / UNIT, "a with T_Unruh(a) = T_dS")
add("T2_horizon_surface_gravity", "T", 1.0 / UNIT, "kappa_g = cH")
add("T3_first_matsubara", "T", (2 * math.pi * T) / UNIT, "a = c * 2 pi k_B T/hbar")
a_dl = optimize.brentq(lambda a: a ** 2 - 1.0, 0.1, 10)  # a^2 = (cH)^2 crossover of sqrt(a^2 + c^2 H^2)
add("T4_deser_levin_crossover", "T", a_dl / UNIT, "a^2 = c^2 H^2 in T = sqrt(a^2+c^2H^2)/(2pi)")
check("Z1", all(abs(routes[k]["alpha"] - 2 * math.pi) < 1e-12 for k in routes),
      "T1-T4 alpha: " + ", ".join(f"{k.split('_')[0]} {v['alpha']:.12f}" for k, v in routes.items()) + f" (2pi = {2*math.pi:.12f})")

# ---- type T5: free-field spectral scales, closed form vs direct integration
z = lambda s: float(mp.zeta(s))
def bose(p):   # int_0^inf x^p/(e^x-1) dx
    return integrate.quad(lambda x: x ** p / math.expm1(x) if x > 0 else 0.0, 0, 200, limit=400)[0]
wien_cf = float(mp.findroot(lambda x: 3 * (1 - mp.e ** (-x)) - x, 2.8))
wien_num = optimize.brentq(lambda x: 3 * (1 - math.exp(-x)) - x, 1, 5)
t5 = {
    "T5a_wien_peak_omega": (wien_cf, wien_num),
    "T5b_mean_energy_per_quantum": (math.pi ** 4 / (30 * z(3)), bose(3) / bose(2)),
    "T5c_rms_wavenumber_phi": (math.sqrt(2 * math.pi ** 2 / 5), math.sqrt(bose(3) / bose(1))),
    "T5d_mean_wavenumber_phi2": (2 * z(3) / z(2), bose(2) / bose(1)),
    "T5e_mean_wavenumber_gradphi2": (4 * z(5) / z(4), bose(4) / bose(3)),
}
dev = max(abs(a - b) for a, b in t5.values())
for k, (cf, _) in t5.items():
    add(k, "T", cf, "hbar omega* = x k_B T, alpha = x (free massless thermal field)")
check("Z0", dev < 1e-9, f"T5 closed forms vs direct Bose integrals: max |diff| = {dev:.2e}")

add("T6_hbar_omega_eq_kT", "T", (T) / UNIT, "a = c k_B T/hbar (this IS TVP-T)", definitional=not MUTATE)

# ---- type D: direct MOND-scale routes
a, gN = sp.symbols("a g_N", positive=True)
F = sp.sqrt(a ** 2 + 1) - 1                            # vacuum-inertia force per mass, c = H = 1
lead = sp.series(F, a, 0, 3).removeO()                 # a^2/2
a0_D1 = sp.solve(sp.Eq(lead, gN), a)[0] ** 2 / gN      # a^2 = a0 g_N  ->  a0
a0_D1 = sp.simplify(a0_D1)
a0_D2 = sp.Rational(1, 6)
add("D1_vacuum_inertia_milgrom_type", "D", float(a0_D1) / UNIT / R38, "F = m[sqrt(a^2+c^2H^2) - cH], deep limit a0 = 2cH")
add("D2_verlinde_2017", "D", float(a0_D2) / UNIT / R38, "a_M = cH/6")
check("Z2", sp.simplify(a0_D1 - 2) == 0 and abs(routes["D2_verlinde_2017"]["alpha"] - math.sqrt(8 * math.pi / 27)) < 1e-12,
      f"D1 a0 = {a0_D1} cH (alpha_eq {routes['D1_vacuum_inertia_milgrom_type']['alpha']:.6f} = sqrt(128 pi/3) {math.sqrt(128*math.pi/3):.6f}); "
      f"D2 alpha_eq {routes['D2_verlinde_2017']['alpha']:.9f} = sqrt(8 pi/27) {math.sqrt(8*math.pi/27):.9f}")

# ---- type C: TVP-1 normalisation coupling
lam, sig = sp.symbols("lambda sigma", positive=True)
M1 = 2 * lam * sig * sp.sqrt(2 / sp.pi)                # first moment of |A| for A = lambda * (unit-variance Gaussian scale sigma)
alpha_C1 = M1 / (1 / (2 * sp.pi))
dA = sp.diff(alpha_C1, lam)
check("Z3", sp.simplify(dA) != 0, f"C1: alpha = {sp.simplify(alpha_C1)} depends on lambda (d alpha/d lambda = {sp.simplify(dA)}): a coupling, not fixed")
routes["C1_tvp1_normalisation"] = dict(kind="C", alpha=None, how="alpha proportional to the normalisation lambda", definitional=False)

check("Z4", len(routes) == 13 and all(v["alpha"] is None or math.isfinite(v["alpha"]) for v in routes.values()),
      f"{len(routes)} routes, all finite")

print("\nroute                              kind  alpha        offset from 1")
for k, v in sorted(routes.items(), key=lambda kv: (kv[1]["alpha"] is None, abs((kv[1]["alpha"] or 0) - 1))):
    al = "free (coupling)" if v["alpha"] is None else f"{v['alpha']:.9f}"
    off = "" if v["alpha"] is None else f"{100*(v['alpha']-1):+9.3f} %"
    flag = "  [DEFINITIONAL]" if v["definitional"] else ""
    print(f"{k:34s} {v['kind']:4s}  {al:15s} {off}{flag}")

eligible = {k: v for k, v in routes.items() if v["alpha"] is not None and not v["definitional"]}
hits = [k for k, v in eligible.items() if abs(v["alpha"] - 1) < 1e-9]
word = "ALPHA-ONE-DERIVED" if hits else "ALPHA-IS-A-CHOICE"
nearest = sorted(eligible.items(), key=lambda kv: abs(kv[1]["alpha"] - 1))[:3]
check("Z5", routes["T6_hbar_omega_eq_kT"]["definitional"] and word in ("ALPHA-ONE-DERIVED", "ALPHA-IS-A-CHOICE"),
      f"verdict {word} from the rule; T6 definitional flag: {routes['T6_hbar_omega_eq_kT']['definitional']}; hits {hits}")
wording = ("No action-level route tested fixes alpha = 1. Kinematic and horizon routes (Unruh detector, horizon surface gravity, "
           "Matsubara, Deser-Levin) all give alpha = 2 pi; the free thermal field's own spectral scales give 1.46 to 3.83; "
           "Milgrom-type vacuum inertia gives 11.6; the TVP-1 normalisation is a free coupling. The nearest is "
           + ", ".join(f"{k} {v['alpha']:.4f} ({100*(v['alpha']-1):+.2f} %)" for k, v in nearest)
           + ". alpha = 1 is TVP-T's choice (hbar omega = k_B T), not a consequence of any route tested. "
           "No gate word moves; frozen v3s kappa = 1/2 FITTED.") if word == "ALPHA-IS-A-CHOICE" else ""
check("Z6", "TVP-T's choice" in wording and "No gate word moves" in wording, f"wording: {wording or '(none: word is ' + word + ')'}")

npass = sum(ok for _, ok in checks)
print("=" * 100); print(f"AFA1: {npass}/{len(checks)} checks PASS   VERDICT {word}"); print("=" * 100)
json.dump(dict(mutate=MUTATE, routes=routes, verdict=word, hits=hits,
               nearest=[(k, v["alpha"]) for k, v in nearest], wording=wording, checks=dict(checks)),
          open(os.path.join(HERE, "afa1_results_MUTATE.json" if MUTATE else "afa1_results.json"), "w"), indent=1)
sys.exit(0 if npass == len(checks) else 1)
