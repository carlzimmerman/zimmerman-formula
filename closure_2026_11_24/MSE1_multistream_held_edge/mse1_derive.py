#!/usr/bin/env python3
"""MSE1 derivation (FROZEN_CRITERIA.md section 2, D1-D6; sha256 in FROZEN_SHA256.txt). sympy; every residual printed.
Usage: nice -n 19 python3 -I -B mse1_derive.py OUT.json [MUTATE]
MUTATE: the tension sign flipped in D1 (T -> -T); the inflow-only no-balance check D2 must then fail.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, json
import sympy as sp

OUT = sys.argv[1]; MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
LOG = []; RES = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def R(name, expr):
    e = sp.simplify(expr); RES[name] = str(e); P(f"  residual {name}: {e}"); return e

t = sp.symbols("t", real=True)
T, vmax = sp.symbols("T v_max", positive=True)
sgn = -1 if MUT else 1
P("MSE1 derive" + (" [MUTATE: tension sign flipped]" if MUT else "") + ". kappa = 1/2 FITTED; not theory closed.")

# D1 control volume: layer mass m(t), velocity V(t); two converting stream groups (outward v1 >= 0, inward v2 <= 0).
m = sp.Function("m")(t); V = sp.Function("V")(t)
Phi1, Phi2 = sp.symbols("Phi1 Phi2", nonnegative=True); v1, v2 = sp.symbols("v1 v2", real=True)
dm = Phi1 + Phi2
dmom = Phi1 * v1 + Phi2 * v2 - sgn * T                # d(mV)/dt: momentum brought in by converters minus tension
mdV = sp.expand(dmom - V * dm)                          # m dV/dt = d(mV)/dt - V dm/dt
P("D1 m dV/dt =", mdV)
R("D1_identity", mdV - (Phi1 * (v1 - V) + Phi2 * (v2 - V) - sgn * T))
stat = sp.Eq(Phi1 * (v1 - V) + Phi2 * (v2 - V), sgn * T)
P("D1 stationary balance:", stat)

# D2 inflow only (Phi1 = 0, v2 = -u2 <= 0, V >= 0): left side <= 0 < T
u2, Vp = sp.symbols("u2 Vp", nonnegative=True)
lhs_in = (Phi2 * (v2 - V)).subs({v2: -u2, V: Vp})
gap = sp.expand(lhs_in - sgn * T)
P("D2 inflow-only: Phi2 (v2 - V) - T =", gap, " (all terms <= 0 with T > 0 -> no balance)")
D2_ok = all(sp.ask(sp.Q.nonpositive(term), sp.Q.nonnegative(Phi2) & sp.Q.nonnegative(u2) & sp.Q.nonnegative(Vp) & sp.Q.positive(T)) for term in sp.Add.make_args(gap))
P("D2 every term nonpositive:", D2_ok)
RES["D2_inflow_only_cannot_balance"] = bool(D2_ok)
# D2' converted momentum deleted: delivered 0 -> -T
R("D2p_deleted", (0 - sgn * T) + sgn * T)

# D3 required flux: one outward group at v1 <= vmax, V >= 0: Phi1 >= T/vmax ; elastic: 2 Phi1 v1 = T
Phi_req = sp.solve(sp.Eq(Phi1 * vmax, T), Phi1)[0]; Phi_el = sp.solve(sp.Eq(2 * Phi1 * vmax, T), Phi1)[0]
P("D3 sticking requirement Phi_out =", Phi_req, "; elastic rebound requirement =", Phi_el)
R("D3_ratio", Phi_req / Phi_el - 2)

# D4 energy: kinetic energy in per area per time minus layer KE change minus tension work = dissipation
KE_in = sp.Rational(1, 2) * (Phi1 * v1**2 + Phi2 * v2**2)
dKE_layer = sp.Rational(1, 2) * dm * V**2 + V * (Phi1 * (v1 - V) + Phi2 * (v2 - V) - T)   # d(m V^2/2)/dt = V^2 dm/2 + m V dV/dt
# energy lost = KE brought in + work of the tension on the layer (-T V) - layer KE gain
Diss = sp.expand(KE_in - (sp.Rational(1, 2) * dm * V**2 + V * (Phi1 * (v1 - V) + Phi2 * (v2 - V) - T)) - T * V)
target = sp.Rational(1, 2) * (Phi1 * (v1 - V)**2 + Phi2 * (v2 - V)**2)
R("D4_dissipation", Diss - target)
# one stream at balance: D = T (v - V)/2 = T^2/(2 Phi)
vv, PhiS = sp.symbols("vv PhiS", positive=True)
Done = (sp.Rational(1, 2) * PhiS * (vv - V)**2).subs(V, vv - T / PhiS)
R("D4_one_stream", Done - T**2 / (2 * PhiS))
# Cauchy-Schwarz: (Sum Phi (v-V))^2 <= (Sum Phi)(Sum Phi (v-V)^2) -> D >= T^2/(2 Sum Phi); difference is a sum of squares
a1, a2 = sp.symbols("a1 a2", real=True)
cs = sp.expand((Phi1 + Phi2) * (Phi1 * a1**2 + Phi2 * a2**2) - (Phi1 * a1 + Phi2 * a2)**2)
R("D4_cauchy_schwarz", cs - Phi1 * Phi2 * (a1 - a2)**2)

# D5 the law is force-free on an interior held shell: push A(s) = s^2/(1-s)... in units a0 = 1: s^2/(1-s) - y = 0 at the root
s, y = sp.symbols("s y", positive=True)
root = (-y + sp.sqrt(y**2 + 4 * y)) / 2
R("D5_law_force_free", (root**2 / (1 - root) - y).subs(y, sp.Rational(3, 7)))
R("D5_law_root_equation", sp.expand(root**2 + root * y - y))

# D6 mass budget: Lambda = F_T/(v Qdot); edge run-out speed: Qp V_e = F/(v - V_e)
F, vk, Qp, Qdot = sp.symbols("F v_k Qp Qdot", positive=True); Ve = sp.symbols("V_e")
sols = sp.solve(sp.Eq(Qp * Ve * (vk - Ve), F), Ve)
Ve_small = sp.Min(*sols) if all(s_.is_real for s_ in sols) else sols[0]
P("D6 run-out roots:", sols)
Ve_lo = (vk - sp.sqrt(vk**2 - 4 * F / Qp)) / 2
R("D6_root_check", sp.expand(Qp * Ve_lo * (vk - Ve_lo) - F))
P("D6 small root V_e =", Ve_lo, "(real only if F <= Qp v_k^2/4)")

json.dump(dict(lane="MSE1", mutate=MUT, residuals=RES, Ve_small=str(Ve_lo), log=LOG), open(OUT, "w"), indent=1)
zero = all(RES[k] == "0" for k in RES if k.startswith(("D1", "D2p", "D3", "D4", "D5", "D6")))
P("ALL RESIDUALS ZERO:", zero, "; D2 inflow-only cannot balance:", RES["D2_inflow_only_cannot_balance"])
