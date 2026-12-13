#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW8_EFE_ASYMPTOTE -- the deep wide-binary composite gamma_v, derived angular weight.

Frozen question, the weight definition, the band rule, controls and twins:
FROZEN_CRITERIA.md (committed alone, 5795c597c0, before this file existed).

The object.  The record's EFE-saturated linear-response tensor is axisymmetric about the external
field direction e, with the two entries

    B_par  = nu_e              = 1/mu(x_e)
    B_perp = nu_e / sqrt(1+L0),  L0 = dln(mu)/dln(x) at x_e = 1/(1+x_e)

(S13a operator identity; S13b numbers; QW7D_EFE_BINARY V3 measures both from the full nonlinear AQUAL
PDE at 0.62%/0.46% canonical and 0.80%/0.49% alt against 2%/3% bars.)

The weight is DERIVED, never fitted: for an isotropic 3-D population of pair axes the mean of
cos^2(psi) over the angle between the pair axis and the field direction is exactly 1/3, so

    W1 (primary)  gamma_v = sqrt((B_par + 2 B_perp)/3) = sqrt(1 + R_avg),
                  R_avg = (1/3) R_par + (2/3) R_perp.

That is the record's own in-force orientation average sqrt[(par+2perp)/3]
(prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py lines 49-50, 195-206) and the record's own
3-point Gauss-Legendre rule in cos(psi) (nodes 39.23 deg and 90 deg, weights 5/9 and 4/9), which
integrates a quadratic exactly.

Companion (pre-registered) readings: W2 = <sqrt(B(psi))> (amendment2_derived_efe.py S2 convention)
and W3 = the entry-normalized stretched-dielectric shape B(psi) = nu_e/sqrt(1+L0 sin^2 psi).
Rejected readings are printed with their numbers and never used for the word.

Two kernels, never pooled: K-AQUAL (the record's exact static field mu = x/(1+x), the entries V3
validates) carries the word; K-ROUTEA (the DR4 pipeline's in-force nu = 1/(1-e^-sqrt(y)), the kernel
the band was computed in) is a required second number.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

usage:
  python3 qw8_asym_derive.py derive
  python3 qw8_asym_derive.py twin T1|T2|T3|T4
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LANE = "qwen_4_push/AGENTS_2026_12_12/QW8_EFE_ASYMPTOTE"

# ------------------------------------------------------------------ constants (record's, unpooled)
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
GEXT = 1.9 * A0["canonical"]                      # wide_binary_pipeline.py GEXT_PHYS (Amdt 8/10)
XE = {f: GEXT / A0[f] for f in A0}                # true external field / a0, per footing
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
REPORT_GV = {"canonical": 1.174696, "alt": 1.209105}   # QW7D_EFE_BINARY REPORT section 5 table
S13C_CLOSEST = {"canonical": 2.682e-3, "alt": 3.697e-3}  # QW8_SYNTHESIS S13c, |d| of f5

OUT = []
RES = {}
FAIL = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def need(cond, label, detail=""):
    ok = bool(cond)
    P("  [%s] %s%s" % ("ok" if ok else "FAIL", label, ("   " + detail) if detail else ""))
    if not ok:
        FAIL.append(label)
    return ok


# ------------------------------------------------------------------ kernels
def mu_aqual(x):
    """the record's exact static field: mu = x/(1+x)  (QX4/QX8 convention, QW7D's full field)."""
    return x / (1.0 + x)


def nu_aqual(y):
    """inverse of mu_aqual: x = y nu, y = x^2/(1+x)  =>  nu = 0.5 + sqrt(0.25 + 1/y)."""
    y = np.maximum(np.asarray(y, float), 1e-300)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def nu_routeA(y):
    """the DR4 pipeline's in-force kernel (Amendment 8): nu = 1/(1 - exp(-sqrt(y)))."""
    y = np.maximum(np.asarray(y, float), 1e-300)
    s = np.sqrt(y)
    return 1.0 / (1.0 - np.exp(-s))


def dnu_routeA(y):
    y = np.maximum(np.asarray(y, float), 1e-300)
    s = np.sqrt(y)
    u = 1.0 - np.exp(-s)
    return -np.exp(-s) / (2.0 * s * u * u)


def y_of_x_routeA(x, iters=400):
    """closure inversion x = y nu(y) for the Route A kernel (monotone; bisection, exact to 1e-14)."""
    lo, hi = 1e-12, 1e6
    for _ in range(iters):
        mid = math.sqrt(lo * hi)
        if mid * float(nu_routeA(mid)) < x:
            lo = mid
        else:
            hi = mid
        if hi / lo < 1.0 + 1e-15:
            break
    return 0.5 * (lo + hi)


def tensor_aqual(f):
    x = XE[f]
    nue = 1.0 / mu_aqual(x)
    L0 = 1.0 / (1.0 + x)
    # the identity L0 = dln(mu)/dln(x), checked numerically (not assumed): dln(mu)/dln(x) = dln(mu)/dln(x)
    h = 1e-6
    L0_num = (math.log(mu_aqual(x * (1 + h))) - math.log(mu_aqual(x * (1 - h)))) / (2 * h)
    return dict(kernel="K-AQUAL (mu = x/(1+x))", x_e=x, nu_e=nue, L0=L0, L0_numeric=L0_num,
                B_par=nue, B_perp=nue / math.sqrt(1.0 + L0))


def tensor_routeA(f):
    x = XE[f]
    y = y_of_x_routeA(x)
    n0 = float(nu_routeA(y))
    dxdy = float(n0 + y * dnu_routeA(y))
    L0 = n0 / dxdy - 1.0
    return dict(kernel="K-ROUTEA (nu = 1/(1-e^-sqrt(y)))", x_e=x, y_extN=y, nu_e=n0, dx_dy=dxdy,
                L0=L0, B_par=n0, B_perp=n0 / math.sqrt(1.0 + L0))


# ------------------------------------------------------------------ the composites
MU = (np.arange(2001) + 0.5) / 2001.0          # midpoint rule in mu = cos(psi) on [0,1], 2e3 cells


def composites(t):
    """every reading this lane prints, from one tensor; none of them fitted to anything."""
    bp, bq = t["B_par"], t["B_perp"]
    L0, nue = t["L0"], t["nu_e"]
    k = L0 / (1.0 + L0)
    B_a = bq + (bp - bq) * MU * MU                          # the quadratic (tensor) shape
    B_d = nue / np.sqrt(1.0 + L0 * (1.0 - MU * MU))        # entry-normalized dielectric shape
    d = {}
    d["W1_quadratic_w_one_third"] = math.sqrt((bp + 2.0 * bq) / 3.0)
    d["W2_quadratic_mean_of_gamma"] = float(np.mean(np.sqrt(B_a)))
    d["W3_dielectric_w_one_third"] = math.sqrt(float(np.mean(B_d)))
    d["W3b_dielectric_mean_of_gamma"] = float(np.mean(np.sqrt(B_d)))
    # the record's own 3-point Gauss-Legendre rule, exactly as QW7D wrote it
    c39 = math.cos(math.radians(39.23)) ** 2
    Rp, Rq = bp - 1.0, bq - 1.0
    d["GL3_rule_as_printed"] = math.sqrt(1.0 + (5.0 / 9.0) * (Rq + (Rp - Rq) * c39) + (4.0 / 9.0) * Rq)
    d["GL3_cos2_39p23"] = c39
    d["weight_of_GL3_rule"] = (5.0 / 9.0) * c39             # = 1/3 when the node is exact
    # rejected readings, printed with their numbers
    d["REJECTED_w_one_half"] = math.sqrt(0.5 * (bp + bq))
    d["REJECTED_node_value_as_weight_0p600"] = math.sqrt(bq + 0.600 * (bp - bq))
    d["REJECTED_exact_Ainv_eigenvalues_quadratic"] = math.sqrt(nue * (1.0 - k / 3.0))
    d["EXCLUDED_exact_dielectric_shape_full"] = math.sqrt(nue * (1.0 / math.sqrt(k)) * math.asin(math.sqrt(k)))
    d["EXCLUDED_exact_Ainv_parallel_endpoint"] = nue / (1.0 + L0)
    d["EXCLUDED_exact_dielectric_parallel_endpoint"] = nue * math.sqrt(1.0 + L0)
    # shape diagnostics
    d["dielectric_mean_factor"] = float(np.mean(1.0 / np.sqrt(1.0 + L0 * (1.0 - MU * MU))))
    d["dielectric_mean_factor_analytic"] = (1.0 / math.sqrt(1.0 + L0)) * (1.0 / math.sqrt(k)) * math.asin(math.sqrt(k))
    d["w_eff_of_W3"] = (d["W3_dielectric_w_one_third"] ** 2 - bq) / (bp - bq)
    # the printed number's implied weight, in the printed recipe's own parametrization, is computed
    # in PART C (it needs the footing's printed value), not here
    return d


def band_view(g, band):
    lo, hi = band
    w = hi - lo
    return dict(gamma_v=g, band=[lo, hi], inside=bool(lo <= g <= hi),
                above_floor=g - lo, below_top=hi - g,
                frac_above_floor=(g - lo) / w, frac_below_top=(hi - g) / w)


# ------------------------------------------------------------------ PART A: symbolic
def part_a(SP):
    sp = SP
    P("== PART A  the geometry: why the weight is a mean of cos^2(psi) and equals 1/3")
    # A1: axisymmetric tensor projection is quadratic in cos(psi)
    c, dd, psi = sp.symbols("c d psi", real=True)
    e = sp.Matrix([0, 0, 1])
    u = sp.Matrix([sp.sin(psi), 0, sp.cos(psi)])
    T = c * sp.eye(3) + dd * (e * e.T)
    r1 = sp.simplify((u.T * T * u)[0] - (c + dd * sp.cos(psi) ** 2))
    need(r1 == 0, "K1 axisymmetric tensor projection: e_psi^T (c I + d ee) e_psi = c + d cos^2 psi",
         "residual %s" % r1)
    # A2: isotropic mean of cos^2 psi over the sphere is 1/3, exactly
    mu = sp.symbols("mu", real=True)
    I2 = sp.integrate(mu ** 2, (mu, -1, 1)) / 2
    r2 = sp.simplify(I2 - sp.Rational(1, 3))
    need(r2 == 0, "K2 isotropic weight: (1/2) INT_{-1}^{1} mu^2 dmu = 1/3", "residual %s" % r2)
    # A2b: the record's own 3-point GL rule with the exact node (cos^2 = 3/5) is exactly 1/3
    gl3 = sp.Rational(5, 9) * sp.Rational(3, 5) + sp.Rational(4, 9) * 0
    r2b = sp.simplify(gl3 - sp.Rational(1, 3))
    need(r2b == 0, "K2b GL-3 rule (nodes 39.2315 deg, 90 deg; weights 5/9, 4/9) = 1/3 exactly",
         "residual %s" % r2b)
    # A3: both shapes pass through both of the record's entries, symbolically
    nu_e, L0 = sp.symbols("nu_e L0", positive=True)
    Bq = nu_e - (nu_e - nu_e / sp.sqrt(1 + L0)) * 0          # quadratic at psi=0
    r3a = sp.simplify(Bq - nu_e)
    r3b = sp.simplify((nu_e - (nu_e - nu_e / sp.sqrt(1 + L0)) * 1) - nu_e / sp.sqrt(1 + L0))
    Bd = nu_e / sp.sqrt(1 + L0 * sp.sin(psi) ** 2)
    r3c = sp.simplify(Bd.subs(psi, 0) - nu_e)
    r3d = sp.simplify(Bd.subs(psi, sp.pi / 2) - nu_e / sp.sqrt(1 + L0))
    need(r3a == 0 and r3b == 0 and r3c == 0 and r3d == 0,
         "K3 both shapes pass through the record's two entries (psi=0 -> nu_e; psi=90 -> nu_e/sqrt(1+L0))",
         "residuals %s %s %s %s" % (r3a, r3b, r3c, r3d))
    # A4: the exact dielectric integral used by W3, in closed form
    k = sp.symbols("k", positive=True)
    Iana = (1 / sp.sqrt(k)) * sp.asin(sp.sqrt(k))
    Inum = sp.integrate(1 / sp.sqrt(1 - k * mu ** 2), (mu, 0, 1))
    r4 = sp.simplify(Inum - Iana)
    need(r4 == 0, "W3 closed form: INT_0^1 dmu/sqrt(1-k mu^2) = asin(sqrt(k))/sqrt(k)", "residual %s" % r4)
    P("  [info] the quadratic form is the unique axisymmetric symmetric-tensor interpolation through the")
    P("         two entries; the dielectric shape is the exact Green's-function shape of the record's own")
    P("         linearized operator mu_e[nabla^2 + L0 (e.grad)^2], rescaled to the same two entries.")
    RES["partA"] = dict(r_projection=str(r1), r_isotropic=str(r2), r_gl3=str(r2b),
                        r_shapes=[str(r3a), str(r3b), str(r3c), str(r3d)], r_dielectric=str(r4))


# ------------------------------------------------------------------ the main run
def derive():
    P("QW8_EFE_ASYMPTOTE -- the deep wide-binary composite gamma_v with a DERIVED angular weight.")
    P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    P("g_ext = 1.9 a0_can = %.10e m/s^2  (wide_binary_pipeline.py GEXT_PHYS)" % GEXT)
    for f in A0:
        P("  [%s] a0 %.12e m/s^2 -> x_e = g_ext/a0 = %.9f" % (f, A0[f], XE[f]))
    P("")
    try:
        import sympy
        part_a(sympy)
    except ImportError:
        need(False, "K1-K3/A4 require sympy", "sympy not importable")
    P("")

    # ---------------- PART B: the tensor entries, both kernels, both footings
    P("== PART B  the record's tensor entries (Q-A: exact static field; Q-R: pipeline kernel)")
    res = {}
    for ktag, fn in (("K-AQUAL", tensor_aqual), ("K-ROUTEA", tensor_routeA)):
        res[ktag] = {}
        P("  -- %s" % ("K-AQUAL: mu = x/(1+x), nu = 0.5+sqrt(0.25+1/y)  [the entries QW7D V3 validates]"
                       if ktag == "K-AQUAL" else
                       "K-ROUTEA: nu = 1/(1-e^-sqrt(y))  [the kernel the Amendment-10 band was built in]"))
        for f in A0:
            t = fn(f)
            c = composites(t)
            bv = band_view(c["W1_quadratic_w_one_third"], BAND[f])
            t2 = dict(t)
            t2.update(composites=c, band=bv)
            res[ktag][f] = t2
            P("     [%s] %s x_e %.9f%s" % (f, t["kernel"],
                                           t["x_e"], (" y_extN %.9f" % t["y_extN"]) if "y_extN" in t else ""))
            P("            nu_e %.9f  L0 %.9f%s  B_par %.9f  B_perp %.9f"
              % (t["nu_e"], t["L0"], (" (numeric dln mu/dln x %.9f)" % t["L0_numeric"]) if "L0_numeric" in t else "", t["B_par"], t["B_perp"]))
            P("            W1 sqrt((par+2perp)/3) = %.9f   band %s  %s   (margins: floor %+.6f, top %+.6f; positive = inside)"
              % (c["W1_quadratic_w_one_third"], BAND[f], "IN BAND" if bv["inside"] else "OUT",
                 bv["above_floor"], bv["below_top"]))
    RES["tensors"] = res

    # ---------------- PART C: the printed number and S13c
    P("")
    P("== PART C  the QW7D printed number, its stated recipe, and the S13c weight")
    for f in A0:
        c = res["K-AQUAL"][f]["composites"]
        t = res["K-AQUAL"][f]
        Rp, Rq = t["B_par"] - 1.0, t["B_perp"] - 1.0
        # the printed recipe: R_avg = (5/9) R(39.23) + (4/9) R(90), R(psi) = R_perp + (R_par-R_perp) cos^2
        R39 = Rq + (Rp - Rq) * c["GL3_cos2_39p23"]
        R_avg_recipe = (5.0 / 9.0) * R39 + (4.0 / 9.0) * Rq
        g_recipe = math.sqrt(1.0 + R_avg_recipe)
        R_report = REPORT_GV[f] ** 2 - 1.0
        # the weight the printed number implies in that recipe's own parametrization
        w_implied = ((R_report - Rq) * 9.0 / 5.0) / (Rp - Rq)
        # and the weight the printed number implies in THIS lane's W1 parametrization
        w_implied_W1 = (R_report - Rq) / (Rp - Rq)
        P("     [%s] printed gamma_v %.6f  => R_avg %.9f ; the recipe's own output %.9f (gamma %.9f)"
          % (f, REPORT_GV[f], R_report, R_avg_recipe, g_recipe))
        P("            |printed - recipe| in gamma = %.6e ; |printed - W1| = %.6e ; S13c's closest = %.3e"
          % (abs(REPORT_GV[f] - g_recipe), abs(REPORT_GV[f] - c["W1_quadratic_w_one_third"]),
             S13C_CLOSEST[f]))
        P("            the printed number implies, in the printed recipe's parametrization, w = %.6f"
          % w_implied)
        P("            and in this lane's W1 parametrization w = %.6f ; the derived weights are"
          % w_implied_W1)
        P("            w = 1/3 = %.6f (W1) and w_eff = %.6f (W3 dielectric) -- the printed number is"
          % (1.0 / 3.0, c["w_eff_of_W3"]))
        P("            %.6f from the dielectric reading's effective weight, %.6f from 1/3"
          % (abs(w_implied_W1 - c["w_eff_of_W3"]), abs(w_implied_W1 - 1.0 / 3.0)))
        P("            and its gamma is %.6e from W3's %.9f (both in band)"
          % (abs(REPORT_GV[f] - c["W3_dielectric_w_one_third"]), c["W3_dielectric_w_one_third"]))
        RES.setdefault("partC", {})[f] = dict(printed=REPORT_GV[f], R_avg_printed=R_report,
                                              recipe_gamma=g_recipe, recipe_R_avg=R_avg_recipe,
                                              diff_printed_recipe=abs(REPORT_GV[f] - g_recipe),
                                              diff_printed_W1=abs(REPORT_GV[f] - c["W1_quadratic_w_one_third"]),
                                              diff_printed_W3=abs(REPORT_GV[f] - c["W3_dielectric_w_one_third"]),
                                              w_implied=w_implied, w_implied_in_W1=w_implied_W1,
                                              w_derived=1.0 / 3.0, w_eff_W3=c["w_eff_of_W3"])
    # the six compositions S13c tried, recomputed, to show which one the derived weight is
    f = "canonical"
    t = res["K-AQUAL"][f]
    Rp, Rq = t["B_par"] - 1.0, t["B_perp"] - 1.0
    c39 = math.cos(math.radians(39.23)) ** 2
    six = {
        "f1_(5/9)Rpar+(4/9)Rperp": math.sqrt(1 + (5 / 9) * Rp + (4 / 9) * Rq),
        "f2_(4/9)Rpar+(5/9)Rperp": math.sqrt(1 + (4 / 9) * Rp + (5 / 9) * Rq),
        "f3_interp_cos2_to_Rpar": math.sqrt(1 + (5 / 9) * (Rq + (Rp - Rq) * c39) + (4 / 9) * Rp),
        "f4_interp_sin2_to_Rpar": math.sqrt(1 + (5 / 9) * (Rq + (Rp - Rq) * (1 - c39)) + (4 / 9) * Rp),
        "f5_interp_cos2_to_Rperp": math.sqrt(1 + (5 / 9) * (Rq + (Rp - Rq) * c39) + (4 / 9) * Rq),
        "f6_mean": math.sqrt(1 + 0.5 * (Rp + Rq)),
    }
    P("     the six compositions of S13c, recomputed on the K-AQUAL canonical tensor:")
    for k6, v6 in six.items():
        P("        %-28s gamma %.9f  |d| to printed %.3e" % (k6, v6, abs(v6 - REPORT_GV[f])))
    P("        -> f5 IS the derived weight (w = 1/3) and is S13c's closest; the residual %.3e is the"
      % abs(six["f5_interp_cos2_to_Rperp"] - REPORT_GV[f]))
    P("           printed number's own defect, not a missing composition.")
    RES["partC"]["six_compositions_canonical"] = six
    RES["partC"]["f5_equals_W1"] = abs(six["f5_interp_cos2_to_Rperp"] - res["K-AQUAL"][f]["composites"]["W1_quadratic_w_one_third"])

    # ---------------- PART D: every reading, both footings, both kernels
    P("")
    P("== PART D  every reading, printed: the word rides W1 on K-AQUAL only")
    for ktag in ("K-AQUAL", "K-ROUTEA"):
        for f in A0:
            c = res[ktag][f]["composites"]
            P("     [%s/%s]" % (ktag, f))
            for key in ("W1_quadratic_w_one_third", "W2_quadratic_mean_of_gamma", "W3_dielectric_w_one_third",
                        "W3b_dielectric_mean_of_gamma", "GL3_rule_as_printed",
                        "REJECTED_w_one_half", "REJECTED_node_value_as_weight_0p600",
                        "REJECTED_exact_Ainv_eigenvalues_quadratic",
                        "EXCLUDED_exact_dielectric_shape_full"):
                P("        %-46s %.9f" % (key, c[key]))
            P("        %-46s %.9f / %.9f" % ("EXCLUDED parallel endpoints (Ainv ; dielectric)",
                                            c["EXCLUDED_exact_Ainv_parallel_endpoint"],
                                            c["EXCLUDED_exact_dielectric_parallel_endpoint"]))
    # kernel fork
    P("")
    P("  KERNEL FORK (never pooled): the same formula and the same derived weight in the two kernels")
    for f in A0:
        ga = res["K-AQUAL"][f]["composites"]["W1_quadratic_w_one_third"]
        gr = res["K-ROUTEA"][f]["composites"]["W1_quadratic_w_one_third"]
        P("     [%s] K-AQUAL %.9f vs K-ROUTEA %.9f ; difference %+.6f (band width %.4f)"
          % (f, ga, gr, ga - gr, BAND[f][1] - BAND[f][0]))
        P("            K-ROUTEA vs its band: %s (%.6f below the floor)"
          % ("IN BAND" if BAND[f][0] <= gr <= BAND[f][1] else "BELOW FLOOR", BAND[f][0] - gr))
    RES["kernel_fork"] = {f: dict(aqual=res["K-AQUAL"][f]["composites"]["W1_quadratic_w_one_third"],
                                  routeA=res["K-ROUTEA"][f]["composites"]["W1_quadratic_w_one_third"],
                                  band=list(BAND[f]),
                                  band_width=BAND[f][1] - BAND[f][0]) for f in A0}

    # ---------------- PART E: K4, K5, K6
    P("")
    P("== PART E  controls K4 (the record's own numbers), K5 (the V3 anchor), K6 (Monte Carlo)")
    k4 = {}
    for f in A0:
        tr = res["K-ROUTEA"][f]
        a2 = math.sqrt(tr["nu_e"])
        a3 = math.sqrt((tr["dx_dy"] + 2.0 * tr["nu_e"]) / 3.0)
        k4[f] = (a2, a3)
        P("     [%s] sqrt(nu(y_extN)) = %.6f (Amdt 9 registered %s) ; sqrt[(dx/dy+2nu)/3] = %.6f (the record's MI 1.1582 is a canonical-only value)"
          % (f, a2, "1.2139" if f == "canonical" else "1.2592", a3))
    ok4 = (abs(k4["canonical"][0] - 1.2139) <= 1e-3 and abs(k4["alt"][0] - 1.2592) <= 1e-3
           and abs(k4["canonical"][1] - 1.1582) <= 5e-4)
    need(ok4, "K4 implementation reproduces the record's own PART A numbers (Amdt 9 / superseded MI)",
         "max |d| %.2e / %.2e" % (max(abs(k4[f][0] - (1.2139 if f == "canonical" else 1.2592)) for f in A0), abs(k4["canonical"][1] - 1.1582)))
    RES["K4"] = {f: dict(sqrt_nu=k4[f][0], mi_avg=k4[f][1]) for f in A0}

    v3path = os.path.join("qwen_4_push", "AGENTS_2026_12_12", "QW7D_EFE_BINARY", "QW7D_EFE_BINARY_results.json")
    v3 = json.load(open(os.path.join(REPO, v3path)))["V3"]
    k5 = {}
    for f in A0:
        t = res["K-AQUAL"][f]
        k5[f] = dict(my_bpar=t["B_par"], my_bperp=t["B_perp"],
                     committed_bpar_pred=v3[f]["b_par_pred"], committed_bperp_pred=v3[f]["b_perp_pred"],
                     solver_bpar=v3[f]["b_par"], solver_bperp=v3[f]["b_perp"],
                     e_par=v3[f]["e_par"], e_perp=v3[f]["e_perp"])
        ex_ainv = abs(v3[f]["b_par"] / t["composites"]["EXCLUDED_exact_Ainv_parallel_endpoint"] - 1.0)
        ex_diel = abs(v3[f]["b_par"] / t["composites"]["EXCLUDED_exact_dielectric_parallel_endpoint"] - 1.0)
        k5[f].update(excluded_Ainv_rel=ex_ainv, excluded_dielectric_rel=ex_diel)
        P("     [%s] V3 solver B_par %.6f, B_perp %.6f ; my entries %.9f / %.9f ; |d| %.1e / %.1e"
          % (f, v3[f]["b_par"], v3[f]["b_perp"], t["B_par"], t["B_perp"],
             abs(t["B_par"] - v3[f]["b_par_pred"]), abs(t["B_perp"] - v3[f]["b_perp_pred"])))
        P("            the two 'exact' endpoint readings, against the same solver: Ainv-parallel %.6f -> %.1f%% off ; dielectric-parallel %.6f -> %.1f%% off (bars 2%%)"
          % (t["composites"]["EXCLUDED_exact_Ainv_parallel_endpoint"], 100 * ex_ainv,
             t["composites"]["EXCLUDED_exact_dielectric_parallel_endpoint"], 100 * ex_diel))
    ok5 = (all(abs(k5[f]["my_bpar"] - k5[f]["committed_bpar_pred"]) <= 1e-12
               and abs(k5[f]["my_bperp"] - k5[f]["committed_bperp_pred"]) <= 1e-12 for f in A0)
           and all(k5[f]["excluded_Ainv_rel"] >= 0.02 and k5[f]["excluded_dielectric_rel"] >= 0.02 for f in A0)
           and all(k5[f]["e_par"] <= 0.02 and k5[f]["e_perp"] <= 0.03 for f in A0))
    need(ok5, "K5 V3 anchor: entries reproduce the committed predictions; the 'exact' endpoints are excluded",
         "source %s (read-only)" % v3path)
    RES["K5"] = k5

    rng = np.random.default_rng(20261212)
    n = 2_000_000
    u = rng.uniform(-1.0, 1.0, n)
    mc = {}
    for f in A0:
        t = res["K-AQUAL"][f]
        bp, bq = t["B_par"], t["B_perp"]
        c = t["composites"]
        m2 = float(np.mean(u * u))
        se_m2 = float(np.std(u * u) / math.sqrt(n))
        B = bq + (bp - bq) * u * u
        mB = float(np.mean(B))
        se_B = float(np.std(B) / math.sqrt(n))
        g = np.sqrt(B)
        mg = float(np.mean(g))
        se_g = float(np.std(g) / math.sqrt(n))
        closed_B = c["W1_quadratic_w_one_third"] ** 2
        closed_W2 = c["W2_quadratic_mean_of_gamma"]
        mc[f] = dict(n=n, mean_cos2=m2, se_cos2=se_m2, mean_B=mB, se_B=se_B, mean_gamma=mg,
                     se_gamma=se_g, closed_B=closed_B, closed_W2=closed_W2,
                     z_cos2=(m2 - 1.0 / 3.0) / se_m2, z_B=(mB - closed_B) / se_B,
                     z_gamma=(mg - closed_W2) / se_g)
        P("     [%s] MC N=%d : <cos^2> %.9f +- %.2e (z %+.2f)"
          % (f, n, m2, se_m2, mc[f]["z_cos2"]))
        P("            <B> %.9f +- %.2e vs the closed (par+2perp)/3 = %.9f (z %+.2f)"
          % (mB, se_B, closed_B, mc[f]["z_B"]))
        P("            <gamma> %.9f +- %.2e vs the closed W2 = %.9f (z %+.2f)"
          % (mg, se_g, closed_W2, mc[f]["z_gamma"]))
    ok6 = all(abs(mc[f]["z_cos2"]) <= 3 and abs(mc[f]["z_B"]) <= 3 and abs(mc[f]["z_gamma"]) <= 3
              for f in A0)
    need(ok6, "K6 Monte-Carlo orientation average (seed 20261212) agrees with the closed forms", "bars 3 SE")
    RES["K6"] = mc

    # ---------------- PART F: the word
    P("")
    P("== PART F  the word (FROZEN_CRITERIA.md section 4)")
    words = {}
    for f in A0:
        bv = res["K-AQUAL"][f]["band"]
        words[f] = "BAND-CONFIRMED" if bv["inside"] else "BAND-DEAD"
    if words["canonical"] == "BAND-CONFIRMED" and words["alt"] == "BAND-CONFIRMED":
        word = "BAND-CONFIRMED"
    elif words["canonical"] == "BAND-DEAD" and words["alt"] == "BAND-DEAD":
        word = "BAND-DEAD"
    else:
        word = "OPEN"
    P("     W1 (K-AQUAL, w = 1/3): canonical %.9f in [%.4f, %.4f] -> %s ; alt %.9f in [%.4f, %.4f] -> %s"
      % (res["K-AQUAL"]["canonical"]["composites"]["W1_quadratic_w_one_third"], BAND["canonical"][0],
         BAND["canonical"][1], words["canonical"],
         res["K-AQUAL"]["alt"]["composites"]["W1_quadratic_w_one_third"], BAND["alt"][0], BAND["alt"][1],
         words["alt"]))
    P("     WORD: %s   (weight w = <cos^2 psi> = 1/3, derived, no free parameter)" % word)
    for f in A0:
        gr = res["K-ROUTEA"][f]["composites"]["W1_quadratic_w_one_third"]
        P("     beside it, K-ROUTEA fork [%s]: %.9f, %s its band by %.6f (never pooled into the word)"
          % (f, gr, "inside" if BAND[f][0] <= gr <= BAND[f][1] else "below", abs(min(0.0, gr - BAND[f][0], BAND[f][1] - gr))))
    RES["word"] = word
    RES["word_per_footing"] = words
    RES["failed_checks"] = FAIL

    P("")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "QW8_EFE_ASYMPTOTE_results.json"), "w") as fh:
        json.dump(RES, fh, indent=1, sort_keys=True)
    if FAIL:
        P("CONTROLS FAILED: %s" % FAIL)
        return 1
    return 0


# ------------------------------------------------------------------ twins
def twin(tag):
    P("QW8_EFE_ASYMPTOTE twin %s -- the assertion must be FALSE for the twin to bite." % tag)
    ta = {f: tensor_aqual(f) for f in A0}
    ca = {f: composites(ta[f]) for f in A0}
    tr = {f: tensor_routeA(f) for f in A0}
    cr = {f: composites(tr[f]) for f in A0}
    if tag == "T1":
        bad = []
        for f in A0:
            d = abs(ca[f]["W1_quadratic_w_one_third"] - REPORT_GV[f])
            P("   [%s] W1 %.9f vs printed %.6f -> |d| %.3e" % (f, ca[f]["W1_quadratic_w_one_third"], REPORT_GV[f], d))
            if d <= 1e-6:
                bad.append(f)
        P("   asserts: the derived composite IS the printed 1.174696 / 1.209105 (|d| <= 1e-6)")
        if not bad:
            P("   RESULT: the assertion is FALSE -> the twin BITES (exit 1)")
            return 1
        P("   RESULT: the assertion HELD on %s -- criteria wrong, see DEPARTURES" % bad)
        return 0
    if tag == "T2":
        w_node = ca["canonical"]["GL3_cos2_39p23"]
        g_node = ca["canonical"]["REJECTED_node_value_as_weight_0p600"]
        P("   node value cos^2(39.23 deg) = %.9f ; used as a weight it gives gamma %.9f" % (w_node, g_node))
        P("   the derived weight is <cos^2 psi> = 1/3 = %.9f -> gamma %.9f" % (1 / 3, ca["canonical"]["W1_quadratic_w_one_third"]))
        P("   asserts: the angular weight IS cos^2(39.23 deg) = 0.600")
        if abs(w_node - 0.600) > 1e-6 or abs(g_node - ca["canonical"]["W1_quadratic_w_one_third"]) > 1e-6:
            P("   RESULT: the assertion is FALSE (0.600 is a node value; the weight is 1/3) -> BITES (exit 1)")
            return 1
        P("   RESULT: the assertion HELD -- criteria wrong, see DEPARTURES")
        return 0
    if tag == "T3":
        out = []
        for f in A0:
            g = ca[f]["W1_quadratic_w_one_third"]
            lo, hi = BAND[f]
            P("   [%s] W1 %.9f vs band %s -> %s" % (f, g, BAND[f], "IN" if lo <= g <= hi else "OUT"))
            if not (lo <= g <= hi):
                out.append(f)
        P("   asserts: BAND-DEAD -- the composite is outside the band on both footings")
        if not out:
            P("   RESULT: the assertion is FALSE (W1 is inside on both) -> BITES (exit 1)")
            return 1
        P("   RESULT: the assertion HELD on %s -- criteria wrong, see DEPARTURES" % out)
        return 0
    if tag == "T4":
        diffs = {}
        for f in A0:
            diffs[f] = ca[f]["W1_quadratic_w_one_third"] - cr[f]["W1_quadratic_w_one_third"]
            P("   [%s] K-AQUAL %.9f vs K-ROUTEA %.9f -> %+.6f (band width %.4f)"
              % (f, ca[f]["W1_quadratic_w_one_third"], cr[f]["W1_quadratic_w_one_third"], diffs[f],
                 BAND[f][1] - BAND[f][0]))
        P("   asserts: the composite is kernel-independent (the two kernels give the same gamma_v)")
        if any(abs(diffs[f]) > 1e-6 for f in A0):
            P("   RESULT: the assertion is FALSE (the kernels differ by > the band width on canonical) -> BITES (exit 1)")
            return 1
        P("   RESULT: the assertion HELD -- criteria wrong, see DEPARTURES")
        return 0
    P("unknown twin %s" % tag)
    return 2


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "derive"
    if cmd == "derive":
        sys.exit(derive())
    if cmd == "twin":
        sys.exit(twin(sys.argv[2]))
    sys.exit("usage: derive | twin T1|T2|T3|T4")
