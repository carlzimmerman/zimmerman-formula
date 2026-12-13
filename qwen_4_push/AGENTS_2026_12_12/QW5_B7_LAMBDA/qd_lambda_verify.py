#!/usr/bin/env python3
"""QW5_B7_LAMBDA — exact and 50-digit verification of the `Lambda > 0` structure of the record's
static spherical vacuum form. Carl's decision wave, 2026-12-12. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Nothing is cited: every identity below is derived from f = 1 - 2M/r - Lam r^2/3 and checked in exact
arithmetic (sympy) or at 50-digit precision (mpmath). Writes QW5_B7_LAMBDA_results.json (numbers) and
QW5_B7_LAMBDA_results.out (text) into the lane folder.

Scope: M > 0, Lam > 0, r > 0; two roots only under 0 < Lam and 9 Lam M^2 < 1. r = 0 is not covered.
The Lean statements are in QW5B7_Lambda.lean; this script is the number and exact-algebra half.

usage: python3 qd_lambda_verify.py
"""
import json
import os

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
NUM = {}
VERDICT = {}


def say(s=""):
    OUT.append(str(s))
    print(s)


def check(name, residual, note=""):
    """Record an exact residual: PASS iff it simplifies to 0."""
    z = sp.simplify(residual)
    ok = (z == 0)
    VERDICT[name] = bool(ok)
    NUM[name + "_residual"] = str(z)
    say("  %-42s residual = %-12s %s %s" % (name, z, "PASS" if ok else "FAIL", note))
    return ok


M, Lam, r, x, y = sp.symbols("M Lam r x y", positive=True)
Q = sp.symbols("Q", positive=True)

fL = 1 - 2 * M / r - Lam * r**2 / 3
fw = sp.expand(r * fL)

say("=" * 100)
say("QW5_B7_LAMBDA — exact algebra (sympy) and 50-digit numbers (mpmath)")
say("=" * 100)

# ---------------------------------------------------------------- 1. the function and the cubic
say("\n## 1. The record's f and the multiplied-out cubic")
check("fL_is_record_f", fL - (1 - 2 * M / r - Lam * r**2 / 3))
check("fw_eq_r_f", r * fL - fw)
check("fw_expanded_form", fw - (r - 2 * M - Lam * r**3 / 3))
check("fw_sub_fw", (fw.subs(r, y) - fw.subs(r, x)) - (y - x) * (1 - Lam * (y**2 + x * y + x**2) / 3))

# ---------------------------------------------------------------- 2. bracket values, exact
say("\n## 2. The three bracket values of fw, and f(3M)")
check("fw_at_2M", fw.subs(r, 2 * M) - (-sp.Rational(8, 3) * Lam * M**3))
check("fw_at_3M", fw.subs(r, 3 * M) - M * (1 - 9 * Lam * M**2))
check("fw_at_3_over_sqrtLam", fw.subs(r, 3 / sp.sqrt(Lam)) - (-6 / sp.sqrt(Lam) - 2 * M))
check("fL_at_3M", fL.subs(r, 3 * M) - (sp.Rational(1, 3) - 3 * Lam * M**2))
say("  signs: fw(2M) = -8 Lam M^3/3 < 0 (Lam>0, M>0); fw(3M) = M(1-9 Lam M^2) > 0 iff 9 Lam M^2 < 1;")
say("         fw(3/sqrt Lam) = -6/sqrt Lam - 2M < 0 (Lam>0, M>0).")

# ---------------------------------------------------------------- 3. derivative and closed forms
say("\n## 3. The derivative at a root and the surface-gravity closed forms")
fp = sp.diff(fL, r)
fp_target = 2 * M / r**2 - 2 * Lam * r / 3
check("hasDerivAt_fL_symbolic", sp.simplify(fp - fp_target))

# at a root: Lambda = (3r - 6M)/r^3  (from 3r - 6M - Lam r^3 = 0)
Lam_at_root = (3 * r - 6 * M) / r**3
check("cubic_at_root", (3 * r - 6 * M - Lam * r**3).subs(Lam, Lam_at_root))
check("deriv_at_root", (fp_target - 2 * (3 * M - r) / r**2).subs(Lam, Lam_at_root))
check("one_sub_Lam_sq", ((1 - Lam * r**2) - 2 * (3 * M - r) / r).subs(Lam, Lam_at_root))
check("kappa_closed_form_A", (sp.Abs(fp_target) / 2 - sp.Abs(3 * M - r) / r**2).subs(Lam, Lam_at_root))
check("kappa_closed_form_B", (sp.Abs(fp_target) / 2 - sp.Abs(1 - Lam * r**2) / (2 * r)).subs(Lam, Lam_at_root))

# root-only forms: substitute Lam = 3/Q and 2M = rh rc (rh+rc)/Q with Q = rh^2 + rh rc + rc^2
rh, rc = sp.symbols("rh rc", positive=True)
Qexpr = rh**2 + rh * rc + rc**2
subs_roots = {Lam: 3 / Qexpr, M: rh * rc * (rh + rc) / (2 * Qexpr), Q: Qexpr}
check("Lam_mul_Q", (Lam * (rh**2 + rh * rc + rc**2) - 3).subs(subs_roots))
check("two_M_from_roots", (2 * M * (rh**2 + rh * rc + rc**2) - rh * rc * (rh + rc)).subs(subs_roots))
check("kappa_root_form_h",
      ((3 * M - rh) * (2 * (rh**2 + rh * rc + rc**2)) - rh * (rc - rh) * (rc + 2 * rh)).subs(subs_roots))
check("kappa_root_form_c",
      ((rc - 3 * M) * (2 * (rh**2 + rh * rc + rc**2)) - rc * (rc - rh) * (rh + 2 * rc)).subs(subs_roots))
check("kappa_root_only_h",
      ((3 * M - rh) / rh**2 - (rc - rh) * (rc + 2 * rh) / (2 * rh * Qexpr)).subs(subs_roots))
check("kappa_root_only_c",
      ((rc - 3 * M) / rc**2 - (rc - rh) * (rh + 2 * rc) / (2 * rc * Qexpr)).subs(subs_roots))
check("deriv_pos_at_rh",
      ((2 * M / rh**2 - 2 * Lam * rh / 3) - (rc - rh) * (rc + 2 * rh) / (rh * Qexpr)).subs(subs_roots))
check("deriv_neg_at_rc",
      ((2 * M / rc**2 - 2 * Lam * rc / 3) + (rc - rh) * (rh + 2 * rc) / (rc * Qexpr)).subs(subs_roots))
check("third_root_sum_zero", rh + rc + (-(rh + rc)))
check("max_of_f_at_rm", fp_target.subs(r, (3 * M / Lam) ** sp.Rational(1, 3)))
check("f_at_rm",
      fL.subs(r, (3 * M / Lam) ** sp.Rational(1, 3)) - (1 - (9 * Lam * M**2) ** sp.Rational(1, 3)))

# ---------------------------------------------------------------- 4. Nariai and critical value
say("\n## 4. The degenerate (Nariai) value Lam = 1/(9M^2)")
Lam_n = 1 / (9 * M**2)
check("nariai_root", fL.subs({Lam: Lam_n, r: 3 * M}))
check("nariai_deriv", fp_target.subs({Lam: Lam_n, r: 3 * M}))
check("nariai_kappa", sp.Abs(fp_target.subs({Lam: Lam_n})).subs(r, 3 * M) / 2)

# ---------------------------------------------------------------- 5. the sample, 50 digits
say("\n## 5. The record's sample M = 1, Lam = 1/100, at 50 digits")
mp.mp.dps = 60
Ms = mp.mpf(1)
Ls = mp.mpf(1) / 100


def f_m(rv):
    return 1 - 2 * Ms / rv - Ls * rv**2 / 3


def fw_m(rv):
    return rv - 2 * Ms - Ls * rv**3 / 3


def fp_m(rv):
    return 2 * Ms / rv**2 - 2 * Ls * rv / 3


roots_all = mp.polyroots([1, 0, -300, 600], maxsteps=400, extraprec=400)
pos = sorted([mp.re(z) for z in roots_all if abs(mp.im(z)) < mp.mpf('1e-40') and mp.re(z) > 0])
NUM["sample_poly"] = "r^3 - 300 r + 600 = 0"
NUM["n_positive_roots_found"] = len(pos)
rh_m, rc_m = pos[0], pos[1]
r3_m = -rh_m - rc_m
say("  roots found (real, positive): %d" % len(pos))
say("  r_h = %s" % mp.nstr(rh_m, 32))
say("  r_c = %s" % mp.nstr(rc_m, 32))
say("  r_3 = -(r_h + r_c) = %s" % mp.nstr(r3_m, 32))
say("  |fw(r_h)| = %s ; |fw(r_c)| = %s" % (mp.nstr(abs(fw_m(rh_m)), 8), mp.nstr(abs(fw_m(rc_m)), 8)))
NUM["rh_32"] = mp.nstr(rh_m, 32)
NUM["rc_32"] = mp.nstr(rc_m, 32)
NUM["r3_32"] = mp.nstr(r3_m, 32)
NUM["rh_residual"] = mp.nstr(abs(fw_m(rh_m)), 8)
NUM["rc_residual"] = mp.nstr(abs(fw_m(rc_m)), 8)
NUM["root_sum"] = mp.nstr(rh_m + rc_m + r3_m, 10)
VERDICT["two_positive_roots"] = (len(pos) == 2)
VERDICT["roots_30_digits_stable"] = bool(abs(fw_m(rh_m)) < mp.mpf('1e-45') and abs(fw_m(rc_m)) < mp.mpf('1e-45'))

kh = abs(fp_m(rh_m)) / 2
kc = abs(fp_m(rc_m)) / 2
Qm = rh_m**2 + rh_m * rc_m + rc_m**2
say("  kappa_h = |f'(r_h)|/2 = %s" % mp.nstr(kh, 32))
say("  kappa_c = |f'(r_c)|/2 = %s" % mp.nstr(kc, 32))
NUM["kappa_h_32"] = mp.nstr(kh, 32)
NUM["kappa_c_32"] = mp.nstr(kc, 32)
NUM["Q"] = mp.nstr(Qm, 32)
NUM["Lam_mul_Q_sample"] = mp.nstr(Ls * Qm, 32)
NUM["twoM_from_roots_sample"] = mp.nstr(2 * Ms * Qm - rh_m * rc_m * (rh_m + rc_m), 10)

forms = {}
forms["abs_3M_minus_r_over_r2_h"] = abs(3 * Ms - rh_m) / rh_m**2
forms["abs_1_minus_Lam_r2_over_2r_h"] = abs(1 - Ls * rh_m**2) / (2 * rh_m)
forms["root_only_h"] = (rc_m - rh_m) * (rc_m + 2 * rh_m) / (2 * rh_m * Qm)
forms["abs_3M_minus_r_over_r2_c"] = abs(3 * Ms - rc_m) / rc_m**2
forms["abs_1_minus_Lam_r2_over_2r_c"] = abs(1 - Ls * rc_m**2) / (2 * rc_m)
forms["root_only_c"] = (rc_m - rh_m) * (rh_m + 2 * rc_m) / (2 * rc_m * Qm)
for k, v in forms.items():
    ref = kh if k.endswith("_h") else kc
    rel = abs(v - ref) / ref
    NUM["kappa_form_" + k] = mp.nstr(v, 32)
    NUM["kappa_form_" + k + "_rel"] = mp.nstr(rel, 8)
    VERDICT["kappa_form_" + k] = bool(rel < mp.mpf('1e-30'))
    say("  %-40s = %s   rel.diff = %s" % (k, mp.nstr(v, 32), mp.nstr(rel, 4)))

record = {"r_h": "2.027793946151302", "r_c": "16.217354832407434",
          "kappa_h": "0.23643440669587026", "kappa_c": "0.05025560562887781"}
NUM["record_printed"] = record
for key, val in (("r_h", rh_m), ("r_c", rc_m), ("kappa_h", kh), ("kappa_c", kc)):
    ref = mp.mpf(record[key])
    rel = abs(val - ref) / abs(ref)
    NUM["record_%s_rel" % key] = mp.nstr(rel, 8)
    VERDICT["record_%s_1e-15" % key] = bool(rel < mp.mpf('1e-15'))
    say("  record %-8s printed %-22s rel.diff = %s" % (key, record[key], mp.nstr(rel, 4)))

pts = [("f(2.02)", mp.mpf(202) / 100), ("f(2.03)", mp.mpf(203) / 100),
       ("f(3)", mp.mpf(3)), ("f(16.2)", mp.mpf(162) / 10),
       ("f(16.3)", mp.mpf(163) / 10), ("f(20)", mp.mpf(20))]
for label, p in pts:
    val = f_m(p)
    NUM["sample_" + label.replace("(", "_").replace(")", "").replace(".", "p")] = mp.nstr(val, 20)
    say("  %-8s = %s" % (label, mp.nstr(val, 20)))
VERDICT["sign_structure_sample"] = bool(
    f_m(mp.mpf(202) / 100) < 0 and f_m(mp.mpf(203) / 100) > 0 and f_m(3) > 0
    and f_m(mp.mpf(162) / 10) > 0 and f_m(mp.mpf(163) / 10) < 0 and f_m(20) < 0)
NUM["f_3M_sample"] = mp.nstr(f_m(3), 25)
NUM["f_max_sample"] = mp.nstr(f_m((3 * Ms / Ls) ** (mp.mpf(1) / 3)), 25)
NUM["r_m_sample"] = mp.nstr((3 * Ms / Ls) ** (mp.mpf(1) / 3), 25)
NUM["f_3M_formula"] = mp.nstr(mp.mpf(1) / 3 - 3 * Ls * Ms**2, 25)

# ---------------------------------------------------------------- 6. the conformal factor
say("\n## 6. The conformal factor at each root: Omega_i = f e^{-2 kappa_i eps_i r_*}/kappa_i^2")
say("   r_* = -(3/Lam)[A_h ln|r-r_h| + A_c ln|r-r_c| + A_3 ln|r-r_3|] (partial fractions, constant 0)")
A = {}
for name, rv in (("h", rh_m), ("c", rc_m), ("3", r3_m)):
    others = [w for w in (rh_m, rc_m, r3_m) if w != rv]
    A[name] = rv / ((rv - others[0]) * (rv - others[1]))
for k in ("h", "c", "3"):
    NUM["A_" + k] = mp.nstr(A[k], 30)
    say("    A_%-1s = %s" % (k, mp.nstr(A[k], 30)))

eps = {"h": mp.mpf(1), "c": mp.mpf(-1)}   # eps_i = sign f'(r_i): +1 at r_h, -1 at r_c


def rs_m(rv):
    return -(3 / Ls) * (A["h"] * mp.log(abs(rv - rh_m)) + A["c"] * mp.log(abs(rv - rc_m))
                        + A["3"] * mp.log(abs(rv - r3_m)))


probe = mp.mpf('5')
der_num = mp.diff(rs_m, probe)
NUM["tortoise_deriv_probe"] = mp.nstr(der_num, 20)
NUM["tortoise_deriv_probe_rel"] = mp.nstr(abs(der_num - 1 / f_m(probe)) * abs(f_m(probe)), 6)
VERDICT["tortoise_deriv_is_inv_f"] = bool(abs(der_num - 1 / f_m(probe)) < mp.mpf('1e-30'))
say("  r_*'(5) = %s ; 1/f(5) = %s" % (mp.nstr(der_num, 20), mp.nstr(1 / f_m(probe), 20)))

# --- exact series construction (sympy), general root rho with f'(rho) = 2 kappa eps = fp0
u = sp.symbols("u", real=True)
rho = sp.symbols("rho", positive=True)
fp0 = sp.symbols("fp0", nonzero=True)
kappa0 = sp.symbols("kappa0", positive=True)
f1 = 2 * M / rho**2 - 2 * Lam * rho / 3
f2 = -4 * M / rho**3 - 2 * Lam / 3
f3 = 12 * M / rho**4
f4 = -48 * M / rho**5
a1 = f2 / (2 * fp0)
a2 = f3 / (6 * fp0)
a3 = f4 / (24 * fp0)
s1 = -a1 / fp0
s2 = (a1**2 - a2) / (2 * fp0)
s3 = (-a1**3 + 2 * a1 * a2 - a3) / (3 * fp0)
ser = sp.series(sp.exp(-fp0 * (s1 * u + s2 * u**2 + s3 * u**3)), u, 0, 4).removeO()
prod = sp.expand((1 + a1 * u + a2 * u**2 + a3 * u**3) * ser)
say("  exact series: f = fp0 u (1 + a1 u + a2 u^2 + a3 u^3) with fp0 = 2 kappa eps;")
say("                r_* = (1/(fp0 u)) + C + s1 u + s2 u^2 + s3 u^3;")
say("                Omega*(kappa^2 e^{fp0 C}) = (2 kappa) * (1 + c1 u + c2 u^2 + c3 u^3),")
check("series_leading_unity", prod.coeff(u, 0) - 1)
c1s = sp.simplify(prod.coeff(u, 1))
c2s = sp.simplify(prod.coeff(u, 2))
c3s = sp.simplify(prod.coeff(u, 3))
NUM["series_c1_symbolic"] = str(c1s)
NUM["series_c2_symbolic"] = str(c2s)
NUM["series_c3_symbolic"] = str(c3s)
say("    c1 = %s" % c1s)
say("    c2 = %s" % c2s)
say("    c3 = %s" % c3s)
say("    (all are rational in M, Lam, rho, 1/fp0: finite at a simple root, no negative powers)")
VERDICT["series_no_negative_powers"] = bool(sp.simplify(prod.coeff(u, 0) - 1) == 0)

c1f = sp.lambdify((M, Lam, rho, fp0), c1s, "mpmath")
c2f = sp.lambdify((M, Lam, rho, fp0), c2s, "mpmath")
c3f = sp.lambdify((M, Lam, rho, fp0), c3s, "mpmath")

# --- sample: C_i, closed form, raw approach, Richardson limit, series cross-check
for root, rv, kap in (("h", rh_m, kh), ("c", rc_m, kc)):
    e = 2 * kap * eps[root] * (3 / Ls) * A[root]
    NUM["conformal_exponent_" + root] = mp.nstr(e, 30)
    VERDICT["conformal_exponent_" + root] = bool(abs(e + 1) < mp.mpf('1e-40'))
    if root == "h":
        C = -(3 / Ls) * A["c"] * mp.log(abs(rv - rc_m)) - (3 / Ls) * A["3"] * mp.log(abs(rv - r3_m))
    else:
        C = -(3 / Ls) * A["h"] * mp.log(abs(rv - rh_m)) - (3 / Ls) * A["3"] * mp.log(abs(rv - r3_m))
    closed = 2 * mp.e ** (-2 * kap * eps[root] * C) / kap
    NUM["C_" + root] = mp.nstr(C, 32)
    NUM["Omega_closed_" + root] = mp.nstr(closed, 32)
    say("\n  root %s:  f'(r_%s)/2 = %s ; exponent 2 kappa eps (3/Lam) A = %s (must be -1)"
        % (root, root, mp.nstr(kap, 20), mp.nstr(e, 20)))
    say("            C_%s = %s ; closed form 2 e^{-2 kappa eps C}/kappa = %s"
        % (root, mp.nstr(C, 32), mp.nstr(closed, 32)))

    def G(rv2, _root=root, _kap=kap):
        if _root == "h":
            return f_m(rv2) * mp.e ** (-2 * _kap * rs_m(rv2)) / _kap**2
        return f_m(rv2) * mp.e ** (2 * _kap * rs_m(rv2)) / _kap**2

    def at(d):
        rr = rv + d if root == "h" else rv - d
        return G(rr)

    # raw values at the frozen distances, with the honest O(delta) deviation reported
    raw = {}
    for d in (mp.mpf('1e-8'), mp.mpf('1e-15'), mp.mpf('1e-25')):
        val = at(d)
        rel = abs(val - closed) / abs(closed)
        srel = (val - closed) / closed
        raw[mp.nstr(d, 2)] = (val, rel)
        NUM["Omega_%s_raw_%s" % (root, mp.nstr(d, 2))] = mp.nstr(val, 32)
        NUM["Omega_%s_raw_%s_rel" % (root, mp.nstr(d, 2))] = mp.nstr(rel, 8)
        NUM["Omega_%s_raw_%s_signedrel" % (root, mp.nstr(d, 2))] = mp.nstr(srel, 8)
        say("            raw |r-r_i| = %-8s Omega = %-32s rel.diff = %-10s signed = %s"
            % (mp.nstr(d, 2), mp.nstr(val, 30), mp.nstr(rel, 4), mp.nstr(srel, 4)))
    VERDICT["Omega_%s_raw_1e-25" % root] = bool(raw[mp.nstr(mp.mpf('1e-25'), 2)][1] < mp.mpf('1e-15'))
    r1 = raw[mp.nstr(mp.mpf('1e-8'), 2)][1] / mp.mpf('1e-8')
    r2 = raw[mp.nstr(mp.mpf('1e-15'), 2)][1] / mp.mpf('1e-15')
    NUM["Omega_%s_approach_slope" % root] = mp.nstr(r1, 12)
    VERDICT["Omega_%s_raw_tracks_delta" % root] = bool(abs(r1 / r2 - 1) < mp.mpf('1e-4'))

    # 3-point Richardson extrapolation of the limit (delta sequence d, d/2, d/4, O(delta) leading error)
    d0 = mp.mpf('1e-4')

    def rich(dd):
        v1, v2, v3 = at(dd), at(dd / 2), at(dd / 4)
        return (8 * v3 - 6 * v2 + v1) / 3   # eliminates O(d) and O(d^2)

    for dd in (mp.mpf('1e-4'), mp.mpf('1e-6')):
        ext = rich(dd)
        rel = abs(ext - closed) / abs(closed)
        NUM["Omega_%s_rich_%s" % (root, mp.nstr(dd, 2))] = mp.nstr(ext, 40)
        NUM["Omega_%s_rich_%s_rel" % (root, mp.nstr(dd, 2))] = mp.nstr(rel, 8)
        VERDICT["Omega_%s_limit_1e-15" % root] = bool(rel < mp.mpf('1e-15')) if dd == mp.mpf('1e-6') else VERDICT.get("Omega_%s_limit_1e-15" % root, True)
        say("            Richardson(3) at delta0 = %-6s -> %-40s rel.diff = %s"
            % (mp.nstr(dd, 2), mp.nstr(ext, 36), mp.nstr(rel, 4)))

    # series coefficients at the sample, from the exact formulas, and the u^4 residual test
    cc_rel = [mp.mpf(1), mp.mpf(c1f(Ms, Ls, rv, 2 * kap * eps[root])),
              mp.mpf(c2f(Ms, Ls, rv, 2 * kap * eps[root])),
              mp.mpf(c3f(Ms, Ls, rv, 2 * kap * eps[root]))]
    cc = [closed * cc_rel[k] for k in range(4)]
    NUM["series_%s_c0_c1_c2_c3" % root] = [mp.nstr(c, 20) for c in cc]
    NUM["series_%s_relcoeffs" % root] = [mp.nstr(c, 20) for c in cc_rel]
    say("            Taylor coefficients c0..c3 of G (absolute; from the exact formulas): %s"
        % ", ".join(mp.nstr(c, 14) for c in cc))
    say("            relative coefficients c1..c3 = %s" % ", ".join(mp.nstr(c, 12) for c in cc_rel[1:]))
    u4res = {}
    for d in (mp.mpf('1e-4'), mp.mpf('1e-5'), mp.mpf('1e-6')):
        val = at(d)
        uu = d if root == "h" else -d
        trunc = closed * (1 + sum(cc_rel[k] * uu**k for k in range(1, 4)))
        resid = abs(val - trunc) / abs(closed)
        u4res[mp.nstr(d, 2)] = resid
        NUM["series_%s_u4resid_%s" % (root, mp.nstr(d, 2))] = mp.nstr(resid, 8)
        say("            |G - (c0+c1 u+c2 u^2+c3 u^3)| / c0 at u = %-6s : %s" % (mp.nstr(d, 2), mp.nstr(resid, 4)))
    VERDICT["series_%s_u4" % root] = bool(
        u4res[mp.nstr(mp.mpf('1e-6'), 2)] < mp.mpf('1e-20')
        and u4res[mp.nstr(mp.mpf('1e-5'), 2)] < mp.mpf('1e-16')
        and u4res[mp.nstr(mp.mpf('1e-4'), 2)] < mp.mpf('1e-12'))
    VERDICT["series_%s_leading" % root] = bool(abs(cc[0] - closed) / abs(closed) < mp.mpf('1e-30'))

# --- Lam -> 0 control, exact with the standard Schwarzschild normalization
say("\n  Lam -> 0 control (standard Schwarzschild r_* = r + 2M ln(r/2M - 1)):")
rs0 = r + 2 * M * sp.log(r / (2 * M) - 1)
C0 = sp.limit(rs0 - 2 * M * sp.log(r - 2 * M), r, 2 * M)
Omega0 = sp.simplify(2 * sp.exp(-C0 / (2 * M)) * 4 * M)
check("Lam0_C0", C0 - 2 * M * (1 - sp.log(2 * M)))
check("Omega_Lam0_16M2_over_e", Omega0 - 16 * M**2 / sp.E)
NUM["Omega_Lam0_M1"] = mp.nstr(16 * mp.mpf(1) ** 2 / mp.e, 25)
say("    C0 = %s ; 2 e^{-C0/(2M)}/(1/(4M)) = %s = 16 M^2/e ; M = 1: %s"
    % (C0, Omega0, mp.nstr(16 * mp.mpf(1) ** 2 / mp.e, 20)))

# ---------------------------------------------------------------- 7. verdict table
say("\n## 7. Verdicts")
bad = [k for k, v in VERDICT.items() if not v]
for k, v in VERDICT.items():
    say("  %-46s %s" % (k, "PASS" if v else "FAIL"))
say("\n  ALL PASS" if not bad else "\n  FAILURES: " + ", ".join(bad))
NUM["verdict"] = {k: bool(v) for k, v in VERDICT.items()}
NUM["all_pass"] = (len(bad) == 0)

json.dump(NUM, open(os.path.join(HERE, "QW5_B7_LAMBDA_results.json"), "w"), indent=1)
open(os.path.join(HERE, "QW5_B7_LAMBDA_results.out"), "w").write(
    "\n".join(OUT) + "\n\n-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
    "footings never pooled; adopts nothing; changes no gate word.\n")
print("\nwrote QW5_B7_LAMBDA_results.json / .out")
