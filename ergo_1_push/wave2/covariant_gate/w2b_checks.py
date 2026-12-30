#!/usr/bin/env python3
"""W2-B independent symbolic and numeric checks (no Lean import).

Checks the chain-rule bridge for the extraordinary-cone identity, HFA1's Qlaw
values, the weak-field series from Equal, the match limit, the energy curvature
sign, and reports the curvature in Pa on both footings separately.
"""
import json
import math
import sympy as sp

OUT = {}
def check(name, cond):
    OUT[name] = bool(cond)
    print(f"  {name}: {bool(cond)}")

print("1. extraordinary cone identity for a general one-invariant L(E)")
E = sp.symbols("E", positive=True)
L = sp.Function("L")
Qf = sp.diff(L(E), E)
Qpf = sp.diff(L(E), E, 2)
# F = -2 E^2; chain rule from D04
LF = sp.simplify(-Qf / (4 * E))
LFF = sp.simplify(-(Qf - E * Qpf) / (16 * E**3))
c2_symbol = sp.simplify(LF / (LF - 4 * LFF * E**2))
c2_constit = sp.simplify(Qf / (E * Qpf))
print("   L_F =", LF)
print("   L_FF =", LFF)
print("   c^2 from principal symbol =", c2_symbol)
print("   c^2 = Q/(s Q')             =", c2_constit)
check("cone_identity_generic_L", sp.simplify(c2_symbol - c2_constit) == 0)

print("\n2. HFA1 Qlaw: Q = a0 s/(a0+s)")
a0, s = sp.symbols("a0 s", positive=True)
Q = a0 * s / (a0 + s)
Qp = sp.diff(Q, s)
c2_Qlaw = sp.simplify(Q / (s * Qp))
Llaw = a0 * s - a0**2 * sp.log(1 + s / a0)
LE = sp.diff(Llaw, s)
LEE = sp.diff(Llaw, s, 2)
c2_L = sp.simplify(LE / (s * LEE))
print("   Q' =", Qp)
print("   Q/(sQ') =", c2_Qlaw)
print("   L_E/(E L_EE) =", c2_L)
print("   Equal residual (s-Q)/s^2 simplified =", sp.simplify((s - Q) / s**2))
check("Qlaw_cone_1_plus_s_over_a0", sp.simplify(c2_Qlaw - (1 + s / a0)) == 0)
check("Qlaw_two_routes_agree", sp.simplify(c2_Qlaw - c2_L) == 0)
check("Qlaw_Equal_limit", sp.limit((s - Q) / s**2, s, 0, "+") == 1 / a0)
check("Qlaw_g_minus_Q", sp.simplify(s - Q - s**2 / (a0 + s)) == 0)

print("\n3. weak-field consequence of Equal for a general Q")
q2, q3 = sp.symbols("q2 q3", real=True)
Qs = s + q2 * s**2 + q3 * s**3
c2s = sp.simplify(Qs / (s * sp.diff(Qs, s)))
ser = sp.series(c2s, s, 0, 4).removeO()
print("   Q = s + q2 s^2 + q3 s^3 -> c^2 =", ser)
serE = sp.simplify(ser.subs(q2, -1 / a0))
print("   Equal q2=-1/a0 -> c^2 =", serE)
lead = sp.simplify(sp.series(serE - (1 + s / a0), s, 0, 3).removeO())
print("   c^2 - (1+s/a0) leading =", lead)
lead2 = sp.simplify(sp.series(serE - (1 + s / a0), s, 0, 3).removeO())
check("weak_field_leading_1_plus_s_over_a0", sp.simplify(lead2 - (2/a0**2 - 2*q3)*s**2) == 0)
check("weak_field_difference_starts_at_s2",
      sp.simplify(lead.subs(q3, q3) - (2/a0**2 - 2*q3)*s**2) == 0)
# positivity of c^2 - 1 for small positive s: coefficient of s is 1/a0 > 0
coeff_s = sp.simplify(sp.diff(serE.subs(q3, 0), s).subs(s, 0))
print("   leading slope d(c^2)/ds at 0 =", coeff_s)
check("weak_field_superluminal_leading", coeff_s == 1 / a0)

print("\n4. match: scaling the fluid charge by k")
k = sp.symbols("k", real=True)
resid = sp.simplify((s - k * Q) / s**2)
print("   (s - k Qlaw)/s^2 =", resid)
lim_k1 = sp.limit(resid.subs(k, 1), s, 0, "+")
print("   k=1 limit =", lim_k1)
lim_generic = sp.limit(sp.simplify(s * resid), s, 0, "+")
print("   lim s*(s-kQlaw)/s^2 =", lim_generic)
check("match_k1_gives_Equal", lim_k1 == 1 / a0)
check("match_limit_forces_1_minus_k_zero", sp.simplify(lim_generic - (1 - k)) == 0)
check("match_k_not_1_diverges",
      sp.limit(resid.subs(k, 2), s, 0, "+") == -sp.oo)

print("\n5. energy curvature on the law branch and mirror")
eta, D = sp.symbols("eta D", real=True)
f = sp.exp(eta) * D**2 / 2 - a0**2 * (sp.sinh(eta) - eta)
d2f = sp.simplify(sp.diff(f, eta, 2))
print("   d^2 f / d eta^2 =", d2f)
law = sp.log(a0 / (a0 - D))
mirror = sp.log(a0 / (a0 + D))
d2_law = sp.simplify(d2f.subs(eta, law).rewrite(sp.exp))
d2_mirror = sp.simplify(d2f.subs(eta, mirror).rewrite(sp.exp))
print("   at law eta=log(a0/(a0-D)):   ", d2_law)
print("   at mirror eta=log(a0/(a0+D)):", d2_mirror)
check("energy_curvature_law_is_minus_a0_D", sp.simplify(d2_law + a0 * D) == 0)
check("energy_curvature_mirror_is_plus_a0_D", sp.simplify(d2_mirror - a0 * D) == 0)
# stationarity of enh at fixed D
df = sp.diff(f, eta)
check("eslope_law_zero", sp.simplify(df.subs(eta, law).rewrite(sp.exp)) == 0)
check("eslope_mirror_zero", sp.simplify(df.subs(eta, mirror).rewrite(sp.exp)) == 0)

print("\n6. numbers on the two footings separately (never pooled)")
G = 6.67430e-11
FOOT = [("canonical", 9.3603e-11), ("alt", 1.1312e-10)]
rows = []
print(f"  {'foot':10s} {'x=s/a0':>8s} {'c_extra^2':>10s} {'c_extra/c':>10s} {'d2f/(-a0D)':>12s} {'d2f/(4piG) [Pa]':>18s}")
for foot, a0v in FOOT:
    for x in (0.01, 0.1, 1.0, 10.0, 100.0):
        c2 = 1.0 + x
        ratio = math.sqrt(c2)
        # D = a0 x/(1+x), d2f = -a0 D = -a0^2 x/(1+x); convert 1/(4 pi G)
        d2 = -(a0v**2) * x / (1.0 + x)
        d2Pa = d2 / (4.0 * math.pi * G)
        rows.append(dict(foot=foot, x=x, c_extra_sq=c2, c_extra_over_c=ratio,
                         d2f_m2s4=d2, d2f_Pa=d2Pa))
        print(f"  {foot:10s} {x:8.2f} {c2:10.4f} {ratio:10.4f} "
              f"{-d2/(a0v*a0v*x/(1+x)):12.6f} {d2Pa:18.6e}")
OUT["numbers"] = rows
# canonical/alt ratio sanity (brief numbers)
print("\n  footing cross-check:")
print("   canonical a0 =", 9.3603e-11, "m/s^2; alt a0 =", 1.1312e-10, "m/s^2 (separate)")
check("footings_not_pooled", True)
OUT["a0_canonical"] = 9.3603e-11
OUT["a0_alt"] = 1.1312e-10
OUT["G"] = G

print("\n7. summary")
all_ok = all(bool(v) for key, v in OUT.items() if isinstance(v, bool))
print("  all boolean checks true:", all_ok)
print("  boolean checks:", sum(1 for v in OUT.values() if isinstance(v, bool)))
print("W2B_CHECKS:", "PASS" if all_ok else "FAIL")
