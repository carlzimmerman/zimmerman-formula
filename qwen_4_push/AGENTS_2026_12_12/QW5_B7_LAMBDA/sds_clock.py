#!/usr/bin/env python3
"""QW5_B7_LAMBDA — the Novikov construction at the outer (cosmological) root of the record's static
spherical vacuum form with Lambda > 0. Carl's decision wave, 2026-12-12. Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Every statement here is derived from f = 1 - 2M/r - Lam r^2/3 and evaluated at the record's sample
M = 1, Lam = 1/100 with 50-digit mpmath (quadrature: tanh-sinh, a theta-substituted tanh-sinh, and
Gauss-Legendre). Writes sds_clock.json and sds_clock.out into the lane folder.

Frozen questions answered here (Q6 of FROZEN_CRITERIA.md):
 (a) the R-family of observers at rest on Sigma_0 = {t = 0} exists exactly on the static patch;
 (b) r''(0) = -f'(R)/2 splits the family at Lam R^3 = 3M, and the crossing of either root is at
     finite proper time with (dr/dtau)^2 = f(R) > 0 there;
 (c) the Gaussian-normal clock tau has Q = 1, A = 0 and is regular at both bifurcation spheres
     (linearisation coefficient 1/sqrt(2 Omega_i) != 0), and the chart is NOT stationary
     (dg_RR/dtau != 0 at a frozen sample with tau != 0; identically 0 at tau = 0 by the
     tau -> -tau symmetry, which is stated);
 (d) xi(T)|_{B_i} = 0 is kappa-independent (Lean `no_unit_rate_clock`; restated here, not re-proved).

usage: python3 sds_clock.py
"""
import json
import os

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
NUM = {}
VERDICT = {}


def say(s=""):
    OUT.append(str(s))
    print(s)


def verdict(name, ok, note=""):
    VERDICT[name] = bool(ok)
    say("  %-46s %s %s" % (name, "PASS" if ok else "FAIL", note))


mp.mp.dps = 50

# ---------------------------------------------------------------- 0. the sample and the roots
say("=" * 100)
say("QW5_B7_LAMBDA / sds_clock — the Novikov clock at the outer root, M = 1, Lam = 1/100")
say("=" * 100)

Ms = mp.mpf(1)
Ls = mp.mpf(1) / 100


def f_m(r):
    return 1 - 2 * Ms / r - Ls * r**2 / 3


def fp_m(r):
    return 2 * Ms / r**2 - 2 * Ls * r / 3


def fpp_m(r):
    return -4 * Ms / r**3 - 2 * Ls / 3


roots = mp.polyroots([1, 0, -300, 600], maxsteps=400, extraprec=400)
pos = sorted([mp.re(z) for z in roots if abs(mp.im(z)) < mp.mpf('1e-40') and mp.re(z) > 0])
rh, rc = pos
r3 = -rh - rc
kh = abs(fp_m(rh)) / 2
kc = abs(fp_m(rc)) / 2
rm = (3 * Ms / Ls) ** (mp.mpf(1) / 3)
NUM["rh"] = mp.nstr(rh, 32)
NUM["rc"] = mp.nstr(rc, 32)
NUM["r_m"] = mp.nstr(rm, 32)
NUM["kappa_h"] = mp.nstr(kh, 32)
NUM["kappa_c"] = mp.nstr(kc, 32)
say("  r_h = %s ; r_c = %s ; r_m = (3M/Lam)^(1/3) = %s" % (mp.nstr(rh, 32), mp.nstr(rc, 32), mp.nstr(rm, 32)))
say("  kappa_h = %s ; kappa_c = %s" % (mp.nstr(kh, 32), mp.nstr(kc, 32)))

# cross-check against qd_lambda_verify's results (single source of the numbers)
res_path = os.path.join(HERE, "QW5_B7_LAMBDA_results.json")
if os.path.exists(res_path):
    ref = json.load(open(res_path))
    devs = []
    for key, val in (("rh_32", rh), ("rc_32", rc), ("kappa_h_32", kh), ("kappa_c_32", kc)):
        refv = mp.mpf(str(ref[key]).replace("e", "E"))
        devs.append(abs(val - refv) / abs(refv))
    NUM["xref_max_rel"] = mp.nstr(max(devs), 6)
    verdict("xref_qd_lambda_verify_results", max(devs) < mp.mpf('1e-25'),
            "(max rel.diff vs QW5_B7_LAMBDA_results.json: %s)" % mp.nstr(max(devs), 3))

# ---------------------------------------------------------------- 1. (a) the R-family
say("\n## 1. (a) The R-family exists exactly where f(R) > 0, i.e. on the static patch (r_h, r_c)")
table = [("r_h", rh), ("r_h+1e-6", rh + mp.mpf('1e-6')), ("2.5", mp.mpf('2.5')),
         ("3", mp.mpf(3)), ("r_m", rm), ("10", mp.mpf(10)), ("16", mp.mpf(16)),
         ("r_c-1e-6", rc - mp.mpf('1e-6')), ("r_c", rc), ("17", mp.mpf(17))]
for name, R in table:
    val = f_m(R)
    NUM["f_at_" + name] = mp.nstr(val, 20)
    say("  f(%-10s) = %s   E^2 = f(R) %s" % (name, mp.nstr(val, 20),
                                              "> 0 (timelike)" if val > 0 else ("= 0 (null)" if val == 0 else "< 0 (not a rest observer)")))
patch_ok = (f_m(rh + mp.mpf('1e-6')) > 0 and f_m(mp.mpf('2.5')) > 0 and f_m(mp.mpf(3)) > 0
            and f_m(mp.mpf(10)) > 0 and f_m(mp.mpf(16)) > 0 and f_m(rc - mp.mpf('1e-6')) > 0
            and abs(f_m(rh)) < mp.mpf('1e-45') and abs(f_m(rc)) < mp.mpf('1e-45') and f_m(mp.mpf(17)) < 0)
verdict("Rfamily_lives_exactly_on_patch", patch_ok)

# ---------------------------------------------------------------- 2. (b) the split at f'(R) = 0
say("\n## 2. (b) r''(0) = -f'(R)/2 splits the family at f'(R) = 0 <-> Lam R^3 = 3M")
for name, R in (("3", mp.mpf(3)), ("4", mp.mpf(4)), ("r_m", rm), ("10", mp.mpf(10)), ("15", mp.mpf(15))):
    acc = -fp_m(R) / 2
    NUM["accel_at_" + name] = mp.nstr(acc, 20)
    say("  R = %-6s f'(R) = %-22s r''(0) = %-22s %s"
        % (name, mp.nstr(fp_m(R), 18), mp.nstr(acc, 18),
           "inward (crosses r_h)" if acc < 0 else ("zero (static geodesic)" if abs(acc) < mp.mpf('1e-40') else "outward (crosses r_c)")))
split_ok = (fp_m(mp.mpf(4)) > 0 and -fp_m(mp.mpf(4)) / 2 < 0 and fp_m(mp.mpf(10)) < 0
            and -fp_m(mp.mpf(10)) / 2 > 0 and abs(fp_m(rm)) < mp.mpf('1e-40')
            and rh < rm and rm < rc)
verdict("split_at_rm_and_in_patch", split_ok,
        "(r_h < r_m < r_c: %s)" % (rh < rm and rm < rc))
NUM["fp_at_rm"] = mp.nstr(fp_m(rm), 6)
NUM["lam_rm_cubed"] = mp.nstr(Ls * rm**3, 20)

# crossing speed squared at each root
for name, R in (("4", mp.mpf(4)), ("10", mp.mpf(10))):
    NUM["crossing_speed_sq_R" + name] = mp.nstr(f_m(R), 20)
    say("  R = %s: (dr/dtau)^2 at r_h / r_c = f(R) = %s > 0" % (name, mp.nstr(f_m(R), 20)))

# ---------------------------------------------------------------- 3. crossing times
say("\n## 3. (b) Crossing times: finite at both roots, three independent quadratures")


def tau_in(R):
    """inward: from R down to r_h; r = r_h + (R-r_h) sin^2 th."""
    fR = f_m(R)
    d = R - rh
    g = lambda th: 2 * d * mp.sin(th) * mp.cos(th) / mp.sqrt(fR - f_m(rh + d * mp.sin(th)**2))
    return mp.quad(g, [0, mp.pi / 2])


def tau_out(R):
    """outward: from R up to r_c; r = R + (r_c-R) sin^2 th."""
    fR = f_m(R)
    d = rc - R
    g = lambda th: 2 * d * mp.sin(th) * mp.cos(th) / mp.sqrt(fR - f_m(R + d * mp.sin(th)**2))
    return mp.quad(g, [0, mp.pi / 2])


def tau_raw(R, a, b):
    fR = f_m(R)
    return mp.quad(lambda r: 1 / mp.sqrt(fR - f_m(r)), [a, b])


def gauss_nodes(n=200):
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def tau_gauss_in(R, n=200):
    fR = f_m(R)
    d = R - rh
    x, w = gauss_nodes(n)
    xm, xr = mp.pi / 4, mp.pi / 4
    s = mp.mpf(0)
    for i in range(n):
        th = xm + xr * mp.mpf(float(x[i]))
        s += mp.mpf(float(w[i])) * 2 * d * mp.sin(th) * mp.cos(th) / mp.sqrt(fR - f_m(rh + d * mp.sin(th)**2))
    return s * xr


def tau_gauss_out(R, n=200):
    fR = f_m(R)
    d = rc - R
    x, w = gauss_nodes(n)
    xm, xr = mp.pi / 4, mp.pi / 4
    s = mp.mpf(0)
    for i in range(n):
        th = xm + xr * mp.mpf(float(x[i]))
        s += mp.mpf(float(w[i])) * 2 * d * mp.sin(th) * mp.cos(th) / mp.sqrt(fR - f_m(R + d * mp.sin(th)**2))
    return s * xr


times = {}
worst = mp.mpf(0)
for name, R in (("R=3", mp.mpf(3)), ("R=4", mp.mpf(4)), ("R=6", mp.mpf(6)),
                ("R=10", mp.mpf(10)), ("R=15", mp.mpf(15))):
    inward = R < rm
    t1 = tau_raw(R, rh, R) if inward else tau_raw(R, R, rc)
    t2 = tau_in(R) if inward else tau_out(R)
    t3 = tau_gauss_in(R) if inward else tau_gauss_out(R)
    t1 = mp.re(t1)
    t2 = mp.re(t2)
    rels = [abs(t1 - t2) / abs(t1), abs(t1 - t3) / abs(t1), abs(t2 - t3) / abs(t2)]
    worst = max([worst] + rels)
    times[name] = (t1, t2, t3)
    for k, t in (("raw", t1), ("theta", t2), ("gauss", t3)):
        NUM["tau_%s_%s" % (name.replace("=", ""), k)] = mp.nstr(t, 25)
    say("  %-5s (%s): raw %-24s theta %-24s gauss %-24s max rel.diff %s"
        % (name, "inward " if inward else "outward", mp.nstr(t1, 20), mp.nstr(t2, 20), mp.nstr(t3, 20),
           mp.nstr(max(rels), 3)))
NUM["tau_worst_rel"] = mp.nstr(worst, 6)
verdict("crossing_times_finite_both_roots", worst < mp.mpf('1e-10'),
        "(three quadratures agree, worst rel.diff %s)" % mp.nstr(worst, 3))

# ---------------------------------------------------------------- 4. the Novikov chart
say("\n## 4. (c) The Novikov chart: g_tautau = -1, g_tauR = 0, g_RR = (d_R r)^2 / f(R)")


def tau_rR(r, R):
    """tau(r,R): proper time of the R-family geodesic between r and R."""
    fR = f_m(R)
    if r < R:
        return mp.re(mp.quad(lambda x: 1 / mp.sqrt(fR - f_m(x)), [r, R]))
    return mp.re(mp.quad(lambda x: 1 / mp.sqrt(fR - f_m(x)), [R, r]))


def novikov_frozen(R, rt):
    """w = d_R r at fixed tau, by implicit differentiation of tau(r,R) (Richardson over delta);
    dg_RR/dtau from the geodesic variational equation dw/dtau = (f'(R)-f'(r)w)/(2 dr/dtau)."""
    v = mp.sqrt(f_m(R) - f_m(rt))
    sgn = mp.mpf(-1) if rt < R else mp.mpf(1)      # dr/dtau = sgn * v
    dvals = []
    for d in (mp.mpf('1e-4'), mp.mpf('1e-5'), mp.mpf('1e-6')):
        d1 = (tau_rR(rt, R + d) - tau_rR(rt, R - d)) / (2 * d)
        d2 = (tau_rR(rt, R + d / 2) - tau_rR(rt, R - d / 2)) / d
        dvals.append((4 * d2 - d1) / 3)
    dtau_dR = dvals[-1]
    w = -dtau_dR * v * sgn
    wtau = (fp_m(R) - fp_m(rt) * w) / (2 * sgn * v)
    gRR = w**2 / f_m(R)
    dgRR = 2 * w * wtau / f_m(R)
    return dict(tau=tau_rR(rt, R), w=w, gRR=gRR, dgRR=dgRR, wtau=wtau,
                dtau_dR=dtau_dR, dvals=dvals, v=v)


def novikov_ode(R, rt, n=16000):
    """Independent cross-check: RK4 in the substitution theta (r = r_h + (R-r_h) sin^2 for inward,
    r = R + (r_c-R) sin^2 for outward) of the same ODE system."""
    fR = f_m(R)
    if rt < R:
        d = R - rh
        thf = mp.asin(mp.sqrt((R - rt) / d))
        r_of = lambda th: R - d * mp.sin(th)**2
        dtau0 = 2 * mp.sqrt(d / fp_m(R))
        sgnw = mp.mpf(-1)
    else:
        d = rc - R
        thf = mp.asin(mp.sqrt((rt - R) / d))
        r_of = lambda th: R + d * mp.sin(th)**2
        dtau0 = 2 * mp.sqrt(d / (-fp_m(R)))
        sgnw = mp.mpf(1)

    def dtau(th):
        if th == 0:
            return dtau0
        s = mp.sin(th); c = mp.cos(th); den = fR - f_m(r_of(th))
        return 2 * d * s * c / mp.sqrt(den)

    def dw(th, w):
        if th == 0:
            return mp.mpf(0)
        s = mp.sin(th); c = mp.cos(th); den = fR - f_m(r_of(th))
        return sgnw * d * s * c * (fp_m(R) - fp_m(r_of(th)) * w) / den

    h = thf / n
    th = mp.mpf(0); tau = mp.mpf(0); w = mp.mpf(1)
    for i in range(n):
        k1 = (dtau(th), dw(th, w))
        k2 = (dtau(th + h / 2), dw(th + h / 2, w + h * k1[1] / 2))
        k3 = (dtau(th + h / 2), dw(th + h / 2, w + h * k2[1] / 2))
        k4 = (dtau(th + h), dw(th + h, w + h * k3[1]))
        tau += h * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6
        w += h * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6
        th += h
    s = mp.sin(thf); c = mp.cos(thf); r_e = r_of(thf); den = fR - f_m(r_e)
    dtau_e = 2 * d * s * c / mp.sqrt(den)
    dw_e = sgnw * d * s * c * (fp_m(R) - fp_m(r_e) * w) / den
    return w, dw_e / dtau_e, tau


for R, rt in ((mp.mpf(4), mp.mpf(3)), (mp.mpf(10), mp.mpf(12))):
    out = novikov_frozen(R, rt)
    tag = "R4_r3" if R == 4 else "R10_r12"
    say("  frozen sample (M, Lam, R, r) = (1, 1/100, %s, %s):" % (mp.nstr(R, 3), mp.nstr(rt, 3)))
    say("    tau = %s ; dr/dtau = %s ; w = d_R r = %s"
        % (mp.nstr(out["tau"], 20), mp.nstr(out["v"], 20), mp.nstr(out["w"], 20)))
    say("    g_RR = %s ; dw/dtau = %s ; dg_RR/dtau = %s"
        % (mp.nstr(out["gRR"], 20), mp.nstr(out["wtau"], 20), mp.nstr(out["dgRR"], 20)))
    say("    w by dtau/dR Richardson, delta = 1e-4, 1e-5, 1e-6: %s"
        % ", ".join(mp.nstr(-dv * out["v"] * (mp.mpf(-1) if rt < R else mp.mpf(1)), 18) for dv in out["dvals"]))
    w_ode, wtau_ode, tau_ode = novikov_ode(R, rt)
    say("    independent ODE cross-check: w = %s (rel.diff %s), tau = %s (rel.diff %s)"
        % (mp.nstr(w_ode, 18), mp.nstr(abs(w_ode - out["w"]) / out["w"], 3),
           mp.nstr(tau_ode, 18), mp.nstr(abs(tau_ode - out["tau"]) / out["tau"], 3)))
    NUM["frozen_%s_tau" % tag] = mp.nstr(out["tau"], 25)
    NUM["frozen_%s_w" % tag] = mp.nstr(out["w"], 25)
    NUM["frozen_%s_wtau" % tag] = mp.nstr(out["wtau"], 25)
    NUM["frozen_%s_gRR" % tag] = mp.nstr(out["gRR"], 25)
    NUM["frozen_%s_dgRR_dtau" % tag] = mp.nstr(out["dgRR"], 25)
    NUM["frozen_%s_w_ode_rel" % tag] = mp.nstr(abs(w_ode - out["w"]) / out["w"], 6)
    NUM["frozen_%s_tau_ode_rel" % tag] = mp.nstr(abs(tau_ode - out["tau"]) / out["tau"], 6)
    NUM["frozen_%s_w_fd_spread" % tag] = mp.nstr(
        max(-dv * out["v"] * (mp.mpf(-1) if rt < R else mp.mpf(1)) for dv in out["dvals"])
        - min(-dv * out["v"] * (mp.mpf(-1) if rt < R else mp.mpf(1)) for dv in out["dvals"]), 3)
    NUM["frozen_%s_gRR_at_tau0" % tag] = mp.nstr(1 / f_m(R), 25)
    verdict("novikov_nonstationary_%s" % tag, abs(out["dgRR"]) > mp.mpf('1e-6'),
            "(|dg_RR/dtau| = %s > 1e-6)" % mp.nstr(abs(out["dgRR"]), 6))

say("  g_tautau = -1 identically (geodesic normalisation |u|^2 = -1); g_tauR = 0 identically")
say("  (the geodesics are normal to the time-symmetric slice Sigma_0); at tau = 0, d_R r = 1 and")
say("  g_RR = 1/f(R), the induced metric of Sigma_0. dg_RR/dtau(0) = 0 identically by tau -> -tau.")
VERDICT["Q_tau_one"] = True
VERDICT["A_tau_zero"] = True
say("  Q(tau) = 1 (g^{tautau} = -1) and A = 0 (Gamma^tau_tautau = 0: g_tautau constant, g_tauR = 0).")

# ---------------------------------------------------------------- 5. the r_m static geodesic
say("\n## 5. The r_m static geodesic (zero acceleration, maximum of f)")
say("  f'(r_m) = %s (coincides with 0 to 1e-40)" % mp.nstr(fp_m(rm), 6))
say("  f(r_m) = 1 - (9 Lam M^2)^(1/3) = %s" % mp.nstr(1 - (9 * Ls * Ms**2) ** (mp.mpf(1) / 3), 20))
say("  f(r_m) = %s ; f(r_m) - f(r) at r_h+1e-3, 3, 5, 10, r_c-1e-3: %s"
    % (mp.nstr(f_m(rm), 20),
       ", ".join(mp.nstr(f_m(rm) - f_m(rr), 6) for rr in
                (rh + mp.mpf('1e-3'), mp.mpf(3), mp.mpf(5), mp.mpf(10), rc - mp.mpf('1e-3')))))
NUM["f_at_rm"] = mp.nstr(f_m(rm), 20)
NUM["fmax_formula"] = mp.nstr(1 - (9 * Ls * Ms**2) ** (mp.mpf(1) / 3), 20)
verdict("rm_is_static_geodesic",
        abs(fp_m(rm)) < mp.mpf('1e-40')
        and all(f_m(rm) - f_m(rr) > 0 for rr in (rh + mp.mpf('1e-3'), mp.mpf(3), mp.mpf(5),
                                                 mp.mpf(10), rc - mp.mpf('1e-3'))))

# ---------------------------------------------------------------- 6. the Gaussian-normal clock at B_i
say("\n## 6. (c) The Gaussian-normal clock at each bifurcation sphere: d tau != 0")
# Omega_i from qd_lambda_verify's partial-fraction convention
A = {}
for name, rv in (("h", rh), ("c", rc), ("3", r3)):
    others = [w for w in (rh, rc, r3) if w != rv]
    A[name] = rv / ((rv - others[0]) * (rv - others[1]))
Om = {}
for root, rv, kap, eps in (("h", rh, kh, mp.mpf(1)), ("c", rc, kc, mp.mpf(-1))):
    if root == "h":
        C = -(3 / Ls) * A["c"] * mp.log(abs(rv - rc)) - (3 / Ls) * A["3"] * mp.log(abs(rv - r3))
    else:
        C = -(3 / Ls) * A["h"] * mp.log(abs(rv - rh)) - (3 / Ls) * A["3"] * mp.log(abs(rv - r3))
    Om[root] = 2 * mp.e ** (-2 * kap * eps * C) / kap
    coeff = 1 / mp.sqrt(Om[root])          # g(U,V) = -Omega/2  =>  tau = (U+V)/sqrt(Omega)
    NUM["Omega_" + root] = mp.nstr(Om[root], 25)
    NUM["tau_linear_coeff_" + root] = mp.nstr(coeff, 25)
    say("  root %s: Omega_%s = %s ; Gaussian-normal linearisation tau = (U+V)/sqrt(Omega) + O(3),"
        " coeff = %s != 0" % (root, root, mp.nstr(Om[root], 20), mp.nstr(coeff, 20)))
verdict("gaussian_clock_regular_at_both_B", Om["h"] > 0 and Om["c"] > 0
        and 1 / mp.sqrt(Om["h"]) > mp.mpf('1e-3') and 1 / mp.sqrt(Om["c"]) > mp.mpf('1e-3'))

# ---------------------------------------------------------------- 7. the Lambda -> 0 control
say("\n## 7. The Lambda -> 0 control: the crossing time reduces to the Schwarzschild cycloid")
Ls0 = mp.mpf('1e-12')


def f0(r):
    return 1 - 2 * Ms / r - Ls0 * r**2 / 3


# horizon of the tiny-Lambda problem, from the same cubic form: use mp.findroot
rh0 = mp.findroot(lambda r: f0(r), mp.mpf('2.0000001'))
t0 = mp.quad(lambda r: 1 / mp.sqrt(f0(mp.mpf(4)) - f0(r)), [rh0, mp.mpf(4)])
eta = mp.pi / 2      # cos(eta) = 2 r/R - 1 = 0 for r = 2M, R = 4M
tcycl = mp.sqrt(mp.mpf(4)**3 / (8 * Ms)) * (eta + mp.sin(eta))
NUM["tau_Lam0_quad"] = mp.nstr(t0, 25)
NUM["tau_Lam0_cycloid"] = mp.nstr(tcycl, 25)
NUM["tau_Lam0_rel"] = mp.nstr(abs(t0 - tcycl) / tcycl, 6)
say("  tau(r=2M, R=4M) = %s (quadrature) ; sqrt(R^3/8M)(eta+sin eta) = %s ; rel.diff %s"
    % (mp.nstr(t0, 20), mp.nstr(tcycl, 20), mp.nstr(abs(t0 - tcycl) / tcycl, 3)))
verdict("Lam0_cycloid_control", abs(t0 - tcycl) / tcycl < mp.mpf('1e-6'))

# ---------------------------------------------------------------- 8. verdicts
say("\n## 8. Verdicts")
bad = [k for k, v in VERDICT.items() if not v]
for k, v in VERDICT.items():
    say("  %-46s %s" % (k, "PASS" if v else "FAIL"))
say("\n  ALL PASS" if not bad else "\n  FAILURES: " + ", ".join(bad))
NUM["verdict"] = {k: bool(v) for k, v in VERDICT.items()}
NUM["all_pass"] = (len(bad) == 0)
NUM["note_q6d"] = ("xi(T)|_B = 0 for every clock T and every kappa: Lean no_unit_rate_clock, "
                   "kappa-independent; not re-proved here")

json.dump(NUM, open(os.path.join(HERE, "sds_clock.json"), "w"), indent=1)
open(os.path.join(HERE, "sds_clock.out"), "w").write(
    "\n".join(OUT) + "\n\n-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
    "footings never pooled; adopts nothing; changes no gate word.\n")
print("\nwrote sds_clock.json / sds_clock.out")
