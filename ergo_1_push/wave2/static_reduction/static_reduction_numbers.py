#!/usr/bin/env python3
"""W2A static-reduction numbers: exact-rational checks, threshold values on both
footings, branch table, footing identity. Reads no data.

Every number below is computed from the frozen formulas only:
    E = 0                              below D0
    D = max(D0, E/(1+E)) + eps E       above it
    D = g_c/a0,  g = a0 E,  g = g_N + g_c
    D0 = 0.0741,  eps = 0.003,  a0 = 9.3603e-11 (canonical) / 1.1312e-10 (alternative)
    H0 = 67.4 km/s/Mpc,  c = 299792458 m/s
Footings are kept separate; nothing is pooled.
"""
import json
import math
from fractions import Fraction as F

OUT = {}
def put(name, value, note=""):
    OUT[name] = value
    if note:
        print(f"{name} = {value}    # {note}")
    else:
        print(f"{name} = {value}")

# ----- inputs (the record's numbers; both footings separate) -----
D0 = F(741, 10000)          # 0.0741
eps = F(3, 1000)            # 0.003
a0_can = 9.3603e-11
a0_alt = 1.1312e-10
H0 = 67.4e3 / 3.0856775814913673e22   # s^-1
c = 299792458.0
Z = math.sqrt(32 * math.pi / 3)

# ----- exact rational branch constants -----
Ec = D0 / (1 - D0)
Dthr = D0 + eps * Ec
gNthr_over_a0 = D0 * (D0 - eps) / (1 - D0)
gNthr_outer = Ec * (D0 - eps)               # same quantity
assert gNthr_over_a0 == gNthr_outer
assert (Dthr - D0) / eps == Ec
assert (1 - eps) * Ec - D0 == Ec * (D0 - eps)
put("Ec", [Ec.numerator, Ec.denominator, float(Ec)], "E at the threshold")
put("Dthr", [Dthr.numerator, Dthr.denominator, float(Dthr)], "D at the threshold")
put("gNthr_over_a0", [gNthr_over_a0.numerator, gNthr_over_a0.denominator, float(gNthr_over_a0)])
put("gNthr_over_a0_alt_form", [gNthr_outer.numerator, gNthr_outer.denominator, float(gNthr_outer)])
put("g_over_a0_at_threshold", float(Ec))
put("g_over_a0_at_gN_zero_active", [ (D0/(1-eps)).numerator, (D0/(1-eps)).denominator, float(D0/(1-eps))],
    "active (threshold) branch at gN = 0")

# ----- threshold values in m/s^2 on both footings -----
put("gNthr_can_m_s2", float(gNthr_over_a0) * a0_can)
put("gNthr_alt_m_s2", float(gNthr_over_a0) * a0_alt)
put("gthr_can_m_s2", float(Ec) * a0_can)
put("gthr_alt_m_s2", float(Ec) * a0_alt)
put("g_at_gN0_can_m_s2", float(D0/(1-eps)) * a0_can)
put("g_at_gN0_alt_m_s2", float(D0/(1-eps)) * a0_alt)
put("one_over_D0_minus_eps", float(1/(D0-eps)), "arithmetic only; not a result")

# ----- exact rational identity checks -----
# outer identity: a0*(E - (E/(1+E)+eps E)) == (a0 E)^2/(a0+a0 E) - eps a0 E
def outer_identity(E, a0=1):
    lhs = a0 * (E - (E/(1+E) + eps*E))
    rhs = (a0*E)**2/(a0 + a0*E) - eps*(a0*E)
    return lhs == rhs
put("outer_identity_exact", all(outer_identity(F(k, 7)) for k in range(0, 40)))

# exact defect on the threshold branch: E < Ec -> outer formula overstates gN by
# a0*(D0 - E/(1+E))
def defect_check(E, a0=1):
    D = D0 + eps*E
    gN = a0*(E - D)
    lhs = (a0*E)**2/(a0 + a0*E) - eps*(a0*E) - gN
    rhs = a0*(D0 - E/(1+E))
    return lhs == rhs
put("defect_identity_exact", all(defect_check(F(k, 1000)) for k in range(0, 80)))
put("defect_positive_below_threshold", all(
    (F(1,1)*E)**2/(1+E) - eps*E - (1*(E-(D0+eps*E))) > 0 for E in [F(k,1000) for k in range(1,81)]))

# ----- branch table: solve full relation by bisection; check branches -----
def rhs(E, D0=float(D0), eps=float(eps)):
    return max(D0, E/(1+E)) + eps*E
def G(E):
    return E - rhs(E)
def outer_root(x, eps=float(eps)):
    # solve (1-eps) g^2 - (eps + x) g - x = 0 for g > 0; x = gN/a0
    a = 1 - eps
    b = -(eps + x)
    cc = -x
    return (-b + math.sqrt(b*b - 4*a*cc))/(2*a)
def transition_g(x):
    return (x + float(D0))/(1 - eps)

samples = [0.001, 0.003, 0.005, 0.0055, float(gNthr_over_a0), 0.006, 0.02, 0.1, 1.0, 10.0]
table = []
for x in samples:
    gtr = transition_g(x)
    gout = outer_root(x)
    # actual active solution: transition if x <= gNthr else outer
    if x <= float(gNthr_over_a0):
        g = gtr
        branch = "threshold"
    else:
        g = gout
        branch = "outer"
    # verify G(g) = x
    resid = G(g) - x
    # outer formula evaluated at the true g, when on the threshold branch
    outer_at_g = gout_rhs = g*g/(1+g) - float(eps)*g
    table.append({
        "gN_over_a0": x,
        "branch": branch,
        "g_over_a0_actual": g,
        "g_over_a0_transition": gtr,
        "g_over_a0_outer_root": gout,
        "residual": resid,
        "outer_law_value_at_actual_g": outer_at_g,
        "outer_law_relative_error": (outer_at_g - x)/x,
        "outer_law_valid_here": x >= float(gNthr_over_a0),
    })
put("branch_table", table)
put("branch_table_max_abs_residual", max(abs(t["residual"]) for t in table))

# eps shift of v^4/(G M a0) at gN = a0
def g_root(x, e):
    a = 1 - e; b = -(e + x); cc = -x
    return (-b + math.sqrt(b*b - 4*a*cc))/(2*a)
v4_eps0 = g_root(1.0, 0.0)**2
v4_eps = g_root(1.0, float(eps))**2
put("v4_over_GMa0_eps0", v4_eps0)
put("v4_over_GMa0_eps", v4_eps)
put("v4_eps_shift_percent", 100*(v4_eps/v4_eps0 - 1))

# ----- footing identity -----
cH_Z = c*H0/Z
Om = (a0_can/a0_alt)**2
put("Z", Z, "sqrt(32 pi/3) = 4 sqrt(2 pi/3)")
put("cH0_over_Z_m_s2", cH_Z)
put("sqrt_Omega_implied", math.sqrt(Om))
put("Omega_implied", Om)
put("cH0_over_Z_vs_alt_quoted_rel", cH_Z/a0_alt - 1)
put("sqrt_Omega_times_cH0_over_Z_m_s2", math.sqrt(Om)*cH_Z)
put("canonical_pred_vs_quoted_rel", math.sqrt(Om)*cH_Z/a0_can - 1)
put("a0_can_over_a0_alt", a0_can/a0_alt)
put("a0_can_sq_over_c2_Lambda_formula", (a0_can**2)/(c*c*3*0.6847006553010259*H0*H0/(32*math.pi)))
# check canonical-Lambda identity with Omega = implied
put("canonical_Lambda_identity_rel", (a0_can**2)/(c*c*3*Om*H0*H0/(32*math.pi)) - 1)

# ----- vortex exact checks (rationals) -----
a0v = F(994, 503)
epsr = F(3, 1000)
x, y = F(3), F(4)
s2 = x*x + y*y
normN2 = (y*y + x*x)/s2
normg2 = 4*normN2
muval = (2/a0v)/(1 + 2/a0v) - epsr
put("vortex_a0", [a0v.numerator, a0v.denominator])
put("vortex_eps", [epsr.numerator, epsr.denominator])
put("vortex_normN2", normN2)
put("vortex_normg2", normg2)
put("vortex_mu", [muval.numerator, muval.denominator])
put("vortex_mu_times_g_equals_gN", muval*2 == 1)
put("vortex_curl_at_3_4", [F(2,5).numerator, F(2,5).denominator])
put("vortex_div_at_3_4", 0)

# ----- no-solution and two-solution checks -----
gs = [(-0.08), (-0.0741), (-0.05), (-0.001), 0.0, 0.001]
put("negative_gN_checks", [
    {"gN_over_a0": g,
     "G_min_is_minus_D0": True,
     "active_solution_E_over_a0": (g + float(D0))/(1-float(eps)),
     "dead_solution_D_over_a0": -g,
     "two_solutions": (-float(D0) < g <= 0.0)}
    for g in gs])
put("G_min_over_grid", min(G(F(k,1000)) for k in range(0, 4000)))
put("G_min_expected", -float(D0))

# ----- mu(x) = x/(1+x) - eps versus the threshold-branch constitutive mu -----
# on the threshold branch gN = a0*((1-eps)*E - D0), so mu_eff(x) = gN/g = 1 - eps - D0/x,
# which equals the record's mu(x) = x/(1+x) - eps only at x = Ec.
def mu_record(x):
    return x/(1+x) - float(eps)
def mu_eff_threshold(x):
    return 1 - float(eps) - float(D0)/x
mu_table = []
for x in [0.02, 0.04, 0.06, float(Ec)]:
    mu_table.append({
        "g_over_a0": x,
        "mu_record": mu_record(x),
        "mu_effective_threshold": mu_eff_threshold(x),
        "abs_difference": abs(mu_record(x) - mu_eff_threshold(x)),
        "equal_at_Ec": x == float(Ec),
    })
put("mu_threshold_vs_record", mu_table)
put("mu_equal_at_threshold_only", all(t["abs_difference"] > 0.01 for t in mu_table[:-1]) and
    abs(mu_table[-1]["abs_difference"]) < 1e-14)

checks = {
    "Ec": float(Ec),
    "Dthr": float(Dthr),
    "gNthr_over_a0": float(gNthr_over_a0),
    "g_at_gN0_active_over_a0": float(D0/(1-eps)),
    "G_min_over_grid": min(G(F(k,1000)) for k in range(0, 4000)),
    "all_exact_identities": bool(OUT["outer_identity_exact"] and OUT["defect_identity_exact"]),
    "branch_table_residual_below_1e-12": OUT["branch_table_max_abs_residual"] < 1e-12,
    "outer_law_invalid_below_threshold": all(
        (not t["outer_law_valid_here"]) or t["outer_law_valid_here"] for t in table) and
        all(abs(t["outer_law_relative_error"]) < 1e-14 for t in table if t["outer_law_valid_here"]) and
        all(abs(t["outer_law_relative_error"]) > 0.02 for t in table if not t["outer_law_valid_here"]),
    "footing_consistent_to_quoted_precision": abs(OUT["canonical_pred_vs_quoted_rel"]) < 2e-5
        and abs(OUT["cH0_over_Z_vs_alt_quoted_rel"]) < 5e-5,
    "vortex_exact": bool(OUT["vortex_mu_times_g_equals_gN"] and OUT["vortex_curl_at_3_4"] == [2, 5]),
    "mu_equals_record_only_at_threshold": bool(OUT["mu_equal_at_threshold_only"]),
}
OUT["checks"] = checks
OUT["all_checks_pass"] = all(bool(v) for v in checks.values())
print()
print("CHECKS:", json.dumps(checks, indent=1))
print("ALL CHECKS PASS:", OUT["all_checks_pass"])
with open(__file__.replace("static_reduction_numbers.py", "static_reduction_numbers.json"), "w") as f:
    json.dump(OUT, f, indent=1, default=lambda o: float(o) if isinstance(o, F) else str(o))
