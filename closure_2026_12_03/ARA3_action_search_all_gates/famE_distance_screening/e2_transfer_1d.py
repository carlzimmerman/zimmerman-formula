#!/usr/bin/env python3
"""famE / e2_transfer_1d.py -- the core calculation: how much of an EXTERNALLY sourced uniform field (l = 1) and tide (l = 2)
reaches the planets through a family-E screen around the Sun, for each member's own perturbation operator.

The external tide that the wide-binary boost brings with it is made by the anisotropic phantom at 0.3-3 r_M (ARA2). When
the screen sits well inside that region (r_s << 0.3 r_M), the tide arrives at the screen as c r^2 P_2 and the screen can
only change how it continues inward. The 1-D mode equation (r^2 Z_rr f')' = l(l+1) Z_perp f is integrated from deep inside
(regular power law) to r >> r_s and normalised to the external amplitude c. Then
    Q2(Saturn) = T2(Saturn) x Q2(Arm A, unscreened),  T2 = max(|force ratio|, |potential ratio|) at 9.58 AU,
with Q2(Arm A) from ARA2 (q2_aqual_new.json; 3.19e-26 / 3.58e-26 s^-2 at the primary field). This is the "independent
second calculation" of G1 (the first is the 2-D solve e3_q2_2d.py).

Checks:
 T0  no screen: T1 = T2 = 1 to 1e-6.
 T1  cubic Galileon: the perturbation tensor delta + (2/L^3)(lap pi delta - dd pi) on the exact background is (sympy)
     Z_rr = sqrt(1+x^3), Z_perp = (1+x^3/4)/sqrt(1+x^3), divergence-free (so the uniform field passes exactly: T1 = 1);
     deep exponents l = 1 -> 1, l = 2 -> 3/2.
 T2  k-mouflage: Z_rr = K' + 2 X K'' = d(K'q)/dq, Z_perp = K' (sympy); deep exponents p from (1+2m) p (p + 1 - n) = l(l+1),
     n = 4m/(2m+1): l = 1 -> 1 exactly.
 T3  isotropic key (E3): p (p + 1 - n) = l(l+1) (the lead's steer; n = 3/2 gives the tide down by (r/r_s)^0.712).
 T4  the lemma: for ANY diagonal power-law stiffness Z_rr = a r^-n, Z_perp = b r^-n (n > 0) through which the uniform
     field passes (p1 = 1), the tide exponent is p2 = [n - 1 + sqrt((1-n)^2 + 12 (2-n))]/2 < 2: the tide is ENHANCED.
Twin (--twin): the Galileon's Z_perp replaced by Z_rr (the isotropic steer); T1's l = 2 exponent check must fail.
kappa = 1/2 FITTED. Footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e_screens as S  # noqa: E402

TWIN = "--twin" in sys.argv
AU = 1.495978707e11
R_SAT, R_JUP, R_MARS, R_SUN = 9.58, 5.20, 1.524, 0.00465
PARK = 5.2e-27
ARA2 = json.load(open(os.path.join(HERE, "..", "..", "ARA2_bare_law_relativistic_action", "q2_aqual_new.json")))
Q2A = {(r_["footing"], r_["g_ext"]): r_["Q2_abs_s-2"] for r_ in ARA2["rows"]}
CHECKS = []


def check(label, ok, detail=""):
    CHECKS.append((label, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}  {detail}", flush=True)


if TWIN:
    def Zgal(r):
        a, _ = S.Z_galileon(r)
        return a, a
else:
    Zgal = S.Z_galileon

MEMBERS = {
    "E1c cubic Galileon (flat), r_V ~ M^(1/3)": Zgal,
    "E2 k-mouflage m=1, r_K ~ M^(1/2)": lambda r: S.Z_kmouflage(r, 1.0),
    "E2 k-mouflage m=2, r_K ~ M^(1/2)": lambda r: S.Z_kmouflage(r, 2.0),
    "E2 k-mouflage m=4, r_K ~ M^(1/2)": lambda r: S.Z_kmouflage(r, 4.0),
    "E3 Newtonian-keyed isotropic n=3/2, r_s ~ M^(1/2)": lambda r: S.Z_isotropic(r, 1.5),
    "E3 Newtonian-keyed isotropic n=2": lambda r: S.Z_isotropic(r, 2.0),
    "E3 Newtonian-keyed isotropic n=4": lambda r: S.Z_isotropic(r, 4.0),
}
out = {"twin": TWIN, "members": {}, "lemma": {}}
print("e2_transfer_1d.py -- external l = 1 / l = 2 transfer through family-E screens" + (" [TWIN]" if TWIN else ""))

# ---------------------------------------------------------------- T0
tf, tp, _, _ = S.transfer(S.Z_none, 2, np.array([1e-3, 0.1, 10.0]))
tf1, tp1, _, _ = S.transfer(S.Z_none, 1, np.array([1e-3, 0.1, 10.0]))
check("T0 no screen: T1 = T2 = 1", np.allclose(tf, 1, atol=1e-6) and np.allclose(tp, 1, atol=1e-6) and np.allclose(tf1, 1, atol=1e-6),
      f"T2 {tf}, T1 {tf1}")

# ---------------------------------------------------------------- T1 cubic Galileon, symbolic
r, L3, A = sp.symbols("r Lambda3 A", positive=True)
w = (L3 / 4) * (sp.sqrt(1 + 8 * A / (L3 * r ** 3)) - 1)          # pi'/r from  w + (2/L^3) w^2 = A / r^3
check("T1a exact spherical background w = pi'/r solves w + (2/Lambda^3) w^2 = A/r^3",
      sp.simplify(w + 2 / L3 * w ** 2 - A / r ** 3) == 0)
pip = r * w
pipp = sp.diff(pip, r)
lap = pipp + 2 * pip / r
Zrr_s = sp.simplify(1 + 2 / L3 * (lap - pipp))
Zpp_s = sp.simplify(1 + 2 / L3 * (lap - pip / r))
x = sp.Symbol("x", positive=True)
rV = (8 * A / L3) ** sp.Rational(1, 3)
Zrr_x = sp.simplify(Zrr_s.subs(r, rV / x))
Zpp_x = sp.simplify(Zpp_s.subs(r, rV / x))
check("T1b Galileon perturbation tensor on the exact background: Z_rr = sqrt(1+x^3), Z_perp = (1+x^3/4)/sqrt(1+x^3)",
      sp.simplify(Zrr_x - sp.sqrt(1 + x ** 3)) == 0 and sp.simplify(Zpp_x - (1 + x ** 3 / 4) / sp.sqrt(1 + x ** 3)) == 0,
      f"Z_rr = {Zrr_x}, Z_perp = {Zpp_x}")
# divergence-free: d_i Z_ij = 0  <=>  (r^2 Z_rr)' = 2 r Z_perp  for a radial tensor
divfree = sp.simplify(sp.diff(r ** 2 * Zrr_s, r) - 2 * r * Zpp_s)
check("T1c the Galileon tensor is divergence-free (uniform external field passes exactly: Galilean symmetry)", divfree == 0,
      f"(r^2 Z_rr)' - 2 r Z_perp = {divfree}")
p1g, ng, rat = S.local_exponent(Zgal, 1e-5, 1)
p2g, _, _ = S.local_exponent(Zgal, 1e-5, 2)
check("T1d Galileon deep exponents: n = 3/2, Z_perp/Z_rr = 1/4, l = 1 -> 1, l = 2 -> 3/2",
      abs(ng - 1.5) < 1e-3 and abs(rat - 0.25) < 1e-3 and abs(p1g - 1) < 1e-3 and abs(p2g - 1.5) < 1e-3,
      f"n {ng:.4f}, ratio {rat:.4f}, p1 {p1g:.4f}, p2 {p2g:.4f}")

# ---------------------------------------------------------------- T2 k-mouflage, symbolic and deep exponents
q, m, XK = sp.symbols("q m X_K", positive=True)
Kp = 1 + (q ** 2 / XK) ** m
Zrr_k = sp.simplify(sp.diff(Kp * q, q))
Kpp = sp.diff(1 + (sp.Symbol("X") / XK) ** m, sp.Symbol("X")).subs(sp.Symbol("X"), q ** 2)
check("T2a k-mouflage: Z_rr = K' + 2 X K'' = d(K' q)/dq", sp.simplify(Zrr_k - (Kp + 2 * q ** 2 * Kpp)) == 0)
for mm in (1.0, 2.0):
    Zf = MEMBERS[f"E2 k-mouflage m={int(mm)}, r_K ~ M^(1/2)"]
    p1k, nk, ratk = S.local_exponent(Zf, 1e-6, 1)
    p2k, _, _ = S.local_exponent(Zf, 1e-6, 2)
    n_an = 4 * mm / (2 * mm + 1)
    p2_an = (-(1 - n_an) + math.sqrt((1 - n_an) ** 2 + 4 * 6 / (1 + 2 * mm))) / 2
    check(f"T2b k-mouflage m = {mm:g}: deep n = 4m/(2m+1), l = 1 -> 1, l = 2 -> analytic",
          abs(nk - n_an) < 2e-3 and abs(p1k - 1) < 2e-3 and abs(p2k - p2_an) < 2e-3,
          f"n {nk:.4f} ({n_an:.4f}), p1 {p1k:.4f}, p2 {p2k:.4f} ({p2_an:.4f})")

# ---------------------------------------------------------------- T3 isotropic
for nn in (1.5, 2.0, 4.0):
    Zf = MEMBERS[{1.5: "E3 Newtonian-keyed isotropic n=3/2, r_s ~ M^(1/2)", 2.0: "E3 Newtonian-keyed isotropic n=2",
                  4.0: "E3 Newtonian-keyed isotropic n=4"}[nn]]
    p1i, _, _ = S.local_exponent(Zf, 1e-6, 1)
    p2i, _, _ = S.local_exponent(Zf, 1e-6, 2)
    an2 = (-(1 - nn) + math.sqrt((1 - nn) ** 2 + 24)) / 2
    an1 = (-(1 - nn) + math.sqrt((1 - nn) ** 2 + 8)) / 2
    check(f"T3 isotropic n = {nn:g}: p (p + 1 - n) = l(l+1)", abs(p2i - an2) < 2e-3 and abs(p1i - an1) < 2e-3,
          f"p1 {p1i:.4f} ({an1:.4f}), p2 {p2i:.4f} ({an2:.4f})")

# ---------------------------------------------------------------- T4 the lemma (symbolic)
nn_, pp_ = sp.symbols("n p", positive=True)
# p1 = 1 => a (2 - n) = 2 b ; tide: a p (p+1-n) = 6 b = 3 a (2-n)
p2_lemma = sp.solve(sp.Eq(pp_ * (pp_ + 1 - nn_), 3 * (2 - nn_)), pp_)
p2_expr = [e for e in p2_lemma if sp.simplify(e.subs(nn_, sp.Rational(1, 2))).is_positive][0]
lem_vals = {float(v): float(p2_expr.subs(nn_, v)) for v in (0.25, 0.5, 1.0, 1.5, 1.9)}
check("T4 lemma: uniform field passes (p1 = 1) and stiffness grows inward (0 < n < 2) => p2 < 2 (tide enhanced inside)",
      all(v < 2 for v in lem_vals.values()) and abs(float(p2_expr.subs(nn_, sp.Rational(3, 2))) - 1.5) < 1e-12,
      f"p2(n) = {sp.simplify(p2_expr)}: {lem_vals}")
out["lemma"] = {"p2_of_n": str(sp.simplify(p2_expr)), "values": lem_vals}

# ---------------------------------------------------------------- the table: T1, T2 at Saturn vs the screening radius
print()
print("Transfer of the external field to the planets and Q2 = T2 x Q2(Arm A), T2 = max over Mars, Jupiter, Saturn of the force and")
print("potential ratios (columns show Saturn); ceiling 5.2e-27 s^-2 (Park, 2 sigma)")
RS = [1.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 100.0, 300.0, 1000.0, 3000.0]
for name, Zf in MEMBERS.items():
    rows = []
    rr = np.array([R_SAT, R_JUP, R_MARS, R_SUN])
    print(f"\n  {name}")
    print(f"    {'r_s [AU]':>9s} {'T2 force':>9s} {'T2 pot':>9s} {'T1 force':>9s} {'T1 @Sun':>9s} "
          f"{'Q2 can /Park':>12s} {'Q2 alt /Park':>12s}")
    for rs in RS:
        tf2, tp2, d2, _ = S.transfer(Zf, 2, rr / rs)
        tf1, tp1, d1, _ = S.transfer(Zf, 1, rr / rs)
        T2 = max(max(abs(tf2[i]), abs(tp2[i])) for i in range(3))      # max over Saturn, Jupiter, Mars
        qc = T2 * Q2A[("canonical", 1.778e-10)]
        qa = T2 * Q2A[("alt", 1.778e-10)]
        row = {"r_s_AU": rs, "T2_force_Saturn": float(tf2[0]), "T2_pot_Saturn": float(tp2[0]), "T2_gate": float(T2),
               "T1_force_Saturn": float(tf1[0]), "T1_force_Mars": float(tf1[2]), "T1_force_solar_surface": float(tf1[3]),
               "T2_force_Jupiter": float(tf2[1]), "T2_force_Mars": float(tf2[2]), "induced_quadrupole_d2_over_rs5": float(d2),
               "Q2_canonical_primary": qc, "Q2_alt_primary": qa,
               "Q2_over_Park": {f"{f}|{g:.3e}": T2 * Q2A[(f, g)] / PARK for (f, g) in Q2A}}
        rows.append(row)
        print(f"    {rs:9.0f} {tf2[0]:9.4f} {tp2[0]:9.4f} {tf1[0]:9.4f} {tf1[3]:9.2e} {qc/PARK:12.3f} {qa/PARK:12.3f}")
    # G1 window in r_s on both footings, all fields
    passing = [r_["r_s_AU"] for r_ in rows if all(v <= 1 for v in r_["Q2_over_Park"].values())]
    passing_prim = [r_["r_s_AU"] for r_ in rows if r_["Q2_canonical_primary"] <= PARK and r_["Q2_alt_primary"] <= PARK]
    # bisection for the smallest r_s passing at the primary field (both footings), if any
    rs_min = None
    if passing_prim:
        lo, hi = None, min(passing_prim)
        prev = [r_["r_s_AU"] for r_ in rows if r_["r_s_AU"] < hi]
        lo = max(prev) if prev else 0.1
        for _ in range(40):
            mid = math.sqrt(lo * hi)
            tf2, tp2, _, _ = S.transfer(Zf, 2, np.array([R_SAT, R_JUP, R_MARS]) / mid)
            T2 = max(max(abs(tf2[i]), abs(tp2[i])) for i in range(3))
            ok = T2 * max(Q2A[("canonical", 1.778e-10)], Q2A[("alt", 1.778e-10)]) <= PARK
            lo, hi = (lo, mid) if ok else (mid, hi)
        rs_min = hi
    out["members"][name] = {"rows": rows, "rs_passing_primary_both_footings": passing_prim,
                            "rs_passing_all_fields": passing, "smallest_rs_passing_primary_AU": rs_min,
                            "deep_p1": S.local_exponent(Zf, 1e-6, 1)[0], "deep_p2": S.local_exponent(Zf, 1e-6, 2)[0]}
    print(f"    G1 at the primary field passes (both footings) for r_s in {passing_prim if passing_prim else 'NONE of the scanned values'}"
          + (f"; smallest passing r_s = {rs_min:.1f} AU" if rs_min else ""))

# ---------------------------------------------------------------- E3 in variational form (the key is a dynamical field)
print()
print("E3 variational: L = -(1/8 pi G)[|grad Psi|^2 + (1 + Z(Y)) |grad phi|^2] - rho (Psi + alpha phi), Z = Y^(n/4),")
print("Y = (|grad Psi|/g_s)^2 (Newtonian key, r_s ~ M^(1/2)); two coupled fields, tide arriving in phi, Psi's own far tide 0.")
o_a = S.e3b_transfer(2, np.array([R_SAT / 300.0]), n=2.0, alpha=1.0)
o_b = S.e3b_transfer(2, np.array([R_SAT / 300.0]), n=2.0, alpha=0.01)
rat = float(o_b["physical"][0][0] / 0.01 / o_a["physical"][0][0])
check("T5 the key's re-injection of the tide does not depend on the anomaly coupling alpha (1 vs 0.01, within 5 %)",
      abs(rat - 1) < 0.05, f"ratio {rat:.4f}")
o_c = S.e3b_transfer(2, np.array([R_SAT / 300.0]), n=2.0, nstep=48000)
check("T6 step doubling changes the coupled transfer by < 1e-4", abs(o_c["physical"][0][0] / o_a["physical"][0][0] - 1) < 1e-4,
      f"{o_a['physical'][0][0]:.6f} vs {o_c['physical'][0][0]:.6f}")
o_d = S.e3b_transfer(1, np.array([R_SUN / 300.0]), n=2.0)
check("T7 momentum conservation: the physical uniform field reaches the Sun's surface whole (l = 1 transfer -> 1 within 1e-3)",
      abs(o_d["physical"][0][0] - 1) < 1e-3, f"T1 at the solar surface {o_d['physical'][0][0]:.5f} (phi alone {o_d['phi_only'][0][0]:.2e})")
out["E3_variational"] = []
print(f"    {'n':>4s} {'r_s AU':>7s} {'T2 phys':>8s} {'T2 phi':>8s} {'T2 leak':>8s} {'T1 Sat':>7s} {'T1 Sun':>7s} {'Q2 can/Park':>11s} {'Q2 alt/Park':>11s}")
for nn in (1.5, 2.0, 4.0):
    for rs in (10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0):
        rr = np.array([R_SAT, R_JUP, R_MARS]) / rs
        o2 = S.e3b_transfer(2, rr, n=nn)
        o1 = S.e3b_transfer(1, np.array([R_SAT, R_SUN]) / rs, n=nn)
        T2 = max(max(abs(o2["physical"][0][i]), abs(o2["physical"][1][i])) for i in range(3))
        row = {"n": nn, "r_s_AU": rs, "T2_phys_gate": float(T2), "T2_phys_force_Saturn": float(o2["physical"][0][0]),
               "T2_phi_only_Saturn": float(o2["phi_only"][0][0]), "T2_key_leak_Saturn": float(o2["Psi_leak"][0][0]),
               "T1_phys_Saturn": float(o1["physical"][0][0]), "T1_phys_Sun": float(o1["physical"][0][1]),
               "Q2_over_Park_canonical": float(T2 * Q2A[("canonical", 1.778e-10)] / PARK),
               "Q2_over_Park_alt": float(T2 * Q2A[("alt", 1.778e-10)] / PARK)}
        out["E3_variational"].append(row)
        print(f"    {nn:4.1f} {rs:7.0f} {T2:8.4f} {o2['phi_only'][0][0]:8.4f} {o2['Psi_leak'][0][0]:8.4f} {o1['physical'][0][0]:7.4f} "
              f"{o1['physical'][0][1]:7.4f} {row['Q2_over_Park_canonical']:11.3f} {row['Q2_over_Park_alt']:11.3f}", flush=True)
passv = [r_ for r_ in out["E3_variational"] if r_["Q2_over_Park_canonical"] <= 1 and r_["Q2_over_Park_alt"] <= 1]
print("    G1 (variational E3) passes at the primary field for: " + (", ".join(f"n={r_['n']}, r_s={r_['r_s_AU']}" for r_ in passv) if passv else "NONE"))

nf = sum(1 for _, ok, _ in CHECKS if not ok)
out["checks"] = [{"label": l_, "pass": o_, "detail": d_} for l_, o_, d_ in CHECKS]
json.dump(out, open(os.path.join(HERE, "e2_transfer_1d_TWIN.json" if TWIN else "e2_transfer_1d.json"), "w"), indent=1, default=float)
print(f"\ne2_transfer_1d: {len(CHECKS)-nf}/{len(CHECKS)} checks pass")
sys.exit(1 if nf else 0)
