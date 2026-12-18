#!/usr/bin/env python3
"""NRM1: what fixes the amplitude of the TVP field? Frozen criteria: FROZEN_CRITERIA.md (committed alone first).

Each route gives a0 (rms field = TVP-3 second moment) or a first moment M1 (then a0 = M1 sqrt(3pi/8)).
kappa = a0 / (c sqrt(G rho_Lambda)), with H^2 = 8 pi G rho_Lambda / 3. Symbolic in sympy; numbers on both
footings' H_Lambda (from the record's a0 at kappa = 1/2; footings never pooled).
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED.
KAPPA_NRM1_MUTATE=1: N8 (circumference rule = TVP-T restated) relabelled as dynamical (declared mutation).
"""
import json, math, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = os.environ.get("KAPPA_NRM1_MUTATE") == "1"
checks = []
def check(name, ok, msg):
    checks.append((name, bool(ok))); print(f"[{'PASS' if ok else 'FAIL'}] {name} {msg}")
print("=" * 100); print(f"NRM1 field amplitude from first principles   MUTATE={MUTATE}"); print("=" * 100)

c, G, hb, kB, H = sp.symbols("c G hbar k_B H", positive=True)
rho = 3 * H ** 2 / (8 * sp.pi * G)
kap_of = lambda a0: sp.simplify(a0 / (c * sp.sqrt(G * rho)))
T = hb * H / (2 * sp.pi * kB)                      # de Sitter temperature
V = sp.Rational(4, 3) * sp.pi * (c / H) ** 3        # horizon volume
g_from_u = lambda u: sp.sqrt(8 * sp.pi * G * u)     # |field| from field-energy density u = g^2/(8 pi G)
R38 = sp.sqrt(3 * sp.pi / 8)

# ---- Z0: dimensionless groups of (c, G, hbar, k_B, H) via dimension matrix (rows M, L, T, Theta)
#          c: L T^-1; G: M^-1 L^3 T^-2; hbar: M L^2 T^-1; k_B: M L^2 T^-2 Theta^-1; H: T^-1
Dm = sp.Matrix([[0, -1, 1, 1, 0], [1, 3, 2, 2, 0], [-1, -2, -1, -2, -1], [0, 0, 0, -1, 0]])
ns = Dm.nullspace()
v = ns[0] / ns[0][3] if len(ns) == 1 and ns[0][3] != 0 else (ns[0] / ns[0][1] if len(ns) == 1 else None)
Pi = G * hb * H ** 2 / c ** 5
ok0 = len(ns) == 1 and v is not None and list(v / v[1]) == [-5, 1, 1, 0, 2]
check("Z0", ok0, f"{len(ns)} dimensionless group: exponents (c,G,hbar,kB,H) = {list(v / v[1]) if v is not None else None} -> Pi = G hbar H^2/c^5")

routes = {}
def add(key, kind, a0, how, definitional=False):
    routes[key] = dict(kind=kind, a0=sp.simplify(a0), kappa=kap_of(a0), how=how, definitional=definitional)

u1 = 2 * sp.pi ** 2 / 30 * (kB * T) ** 4 / (hb * c) ** 3
add("N1_thermal_graviton_bath", "G-coupled", g_from_u(u1), "u = 2 (pi^2/30)(kT)^4/(hbar c)^3 at T_dS")
u2 = sp.Rational(3, 2) * kB * T / V
add("N2_one_mode_equipartition", "G-coupled", g_from_u(u2), "(3/2) k_B T_dS in one horizon volume")
add("N3_vacuum_energy_as_field", "G-coupled", g_from_u(rho * c ** 2), "u = rho_Lambda c^2")
N4bits = 4 * sp.pi * (c / H) ** 2 * c ** 3 / (G * hb)
add("N4_holographic_equipartition", "G-coupled", g_from_u(sp.Rational(1, 2) * N4bits * kB * T / V), "E = (1/2) N k_B T_dS, N = A c^3/(G hbar)")
M = c ** 3 / (2 * G * H)
add("N5_horizon_mass_as_field", "G-coupled", g_from_u(M * c ** 2 / V), "M = c^3/(2GH) spread over V")
add("N6_critical_sphere_edge", "geometric", G * M / (c / H) ** 2, "g = GM/R^2 at R = c/H")
add("N7_horizon_surface_gravity", "geometric", c * H, "kappa_g = cH")
lamT = hb * c / (kB * T)
add("N8_circumference_rule", "geometric", (c ** 2 / lamT) * R38, "c^2/M1 = hbar c/(k_B T_dS); a0 = M1 sqrt(3pi/8)", definitional=not MUTATE)
add("N9_radius_rule", "geometric", (c ** 2 / (lamT / (2 * sp.pi))) * R38, "c^2/M1 = hbar c/(2 pi k_B T_dS); a0 = M1 sqrt(3pi/8)")

check("Z1", sp.simplify(routes["N3_vacuum_energy_as_field"]["a0"] - sp.sqrt(3) * c * H) == 0
      and sp.simplify(routes["N5_horizon_mass_as_field"]["a0"] - sp.sqrt(3) * c * H) == 0,
      "N3 and N5 both give a0 = sqrt(3) c H exactly")

# exponent of Pi in F = a0/(cH)
def pi_exponent(a0):
    F = sp.simplify(a0 / (c * H))
    e = sp.Symbol("e")
    sol = [s for s in sp.solve(sp.Eq(sp.powsimp(sp.simplify(F / Pi ** e), force=True).diff(hb), 0), e)] if F.has(hb) else [0]
    return sp.nsimplify(sol[0]) if sol else None
for k, r in routes.items():
    r["pi_exp"] = pi_exponent(r["a0"])
    r["class"] = "PLANCK-SUPPRESSED" if r["pi_exp"] != 0 else "GEOMETRIC"

# footings: c sqrt(G rho_Lambda) = 2 a0_record; H_Lambda = sqrt(8 pi/3) * (2 a0_record)/c
cn, Gn, hbn = 2.99792458e8, 6.67430e-11, 1.054571817e-34
foot = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
Hn = {f: math.sqrt(8 * math.pi / 3) * 2 * a / cn for f, a in foot.items()}
for k, r in routes.items():
    r["kappa_num"] = {f: float(r["kappa"].subs({c: cn, G: Gn, hb: hbn, H: Hn[f]})) for f in foot}
supp = [k for k, r in routes.items() if r["class"] == "PLANCK-SUPPRESSED"]
check("Z2", set(supp) == {"N1_thermal_graviton_bath", "N2_one_mode_equipartition"}
      and all(routes[k]["pi_exp"] == sp.Rational(1, 2) for k in supp)
      and all(abs(math.log10(routes[k]["kappa_num"][f] / 0.5)) > 30 for k in supp for f in foot),
      "Planck-suppressed: " + ", ".join(f"{k} F ~ Pi^{routes[k]['pi_exp']}, log10(kappa/0.5) = "
                                       + "/".join(f"{math.log10(routes[k]['kappa_num'][f]/0.5):+.1f}" for f in foot) for k in supp))
geo = {k: r for k, r in routes.items() if r["class"] == "GEOMETRIC"}
half_geo = [k for k, r in geo.items() if sp.simplify(r["kappa"] - sp.Rational(1, 2)) == 0]
check("Z3", half_geo == ["N8_circumference_rule"], "geometric kappa: " + ", ".join(f"{k.split('_')[0]} {sp.nsimplify(r['kappa'])}" for k, r in geo.items()))
check("Z4", len(routes) == 9 and all(math.isfinite(x) and x > 0 for r in routes.values() for x in r["kappa_num"].values()),
      f"{len(routes)} routes x 2 footings, all finite")

print("\nroute                            class               kappa (exact)                     canonical          alt")
for k, r in routes.items():
    fl = "  [DEFINITIONAL]" if r["definitional"] else ""
    print(f"{k:32s} {r['class']:18s} {str(sp.nsimplify(r['kappa']))[:32]:32s}  {r['kappa_num']['canonical']:.6e}  {r['kappa_num']['alt']:.6e}{fl}")

elig = {k: r for k, r in routes.items() if not r["definitional"]}
hits = [k for k, r in elig.items() if sp.simplify(r["kappa"] - sp.Rational(1, 2)) == 0]
word = "NORMALISATION-FOUND" if hits else "NO-FIRST-PRINCIPLES-NORMALISATION"
check("Z5", routes["N8_circumference_rule"]["definitional"], f"verdict {word}; N8 definitional: {routes['N8_circumference_rule']['definitional']}; hits {hits}")
wording = ("No first-principles normalisation of the TVP field gives kappa = 1/2. Routes that keep hbar or G (thermal graviton "
           "bath, one-mode equipartition) are Planck-suppressed, kappa ~ 1e-61. Routes where hbar and G cancel give kappa = "
           "sqrt(8 pi) (vacuum energy / horizon mass as field energy), sqrt(16 pi) (holographic equipartition), sqrt(2 pi/3) "
           "(critical sphere), sqrt(8 pi/3) (surface gravity), pi (radius rule). Only N8, the circumference rule c^2/a = hbar c/(k_B T), "
           "gives 1/2, and N8 is TVP-T restated. No gate word moves; frozen v3s kappa = 1/2 FITTED.") if word == "NO-FIRST-PRINCIPLES-NORMALISATION" else ""
check("Z6", "TVP-T restated" in wording and "No gate word moves" in wording, f"wording: {wording or '(none: word is ' + word + ')'}")

npass = sum(ok for _, ok in checks)
print("=" * 100); print(f"NRM1: {npass}/{len(checks)} checks PASS   VERDICT {word}"); print("=" * 100)
json.dump(dict(mutate=MUTATE, verdict=word, hits=hits, wording=wording, checks=dict(checks), H_Lambda=Hn,
               routes={k: dict(kind=r["kind"], cls=r["class"], how=r["how"], definitional=r["definitional"], a0=str(r["a0"]),
                               kappa=str(sp.nsimplify(r["kappa"])), pi_exponent=str(r["pi_exp"]), kappa_num=r["kappa_num"]) for k, r in routes.items()}),
          open(os.path.join(HERE, "nrm1_results_MUTATE.json" if MUTATE else "nrm1_results.json"), "w"), indent=1)
sys.exit(0 if npass == len(checks) else 1)
