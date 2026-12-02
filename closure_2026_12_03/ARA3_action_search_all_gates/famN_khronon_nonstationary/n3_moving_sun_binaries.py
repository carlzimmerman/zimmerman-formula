#!/usr/bin/env python3
"""ARA3 family N, step N3 -- numbers in SI: the moving Sun's Q2, moving wide binaries, the binned shape (POST HOC).

The Gaia DR4 wide-binary fit carried no registered label when this was written. The DR4 numbers used in part B are read
from ARA5's committed output (closure_2026_12_03/ARA5_dr4_shape_test/ara5.json, commit d7a7e0faa8, hash printed); that
part is POST HOC, information only, beside the frozen gates, never a gate. kappa = 1/2 FITTED. Footings never pooled.
Rule 6 stays ADOPTED. Adopts nothing.

Inputs (each sourced in RESULT.md): record SI constants (ARA2 ara2_derive.py / q2_aqual_new.py); static Q2 of ARA2
(q2_aqual_new.json, hash printed); speeds of the Sun through the khronon: >= 220 km/s (the record's frozen value for the
Galactic rotation, AS3 / AZ37) and 369.82 km/s (CMB dipole, PROVISIONAL); local charge (khronon density) at most
0.1 Msun/pc^3 (the record's upper local density, AS3 README line 41).

Model for the transfer (reduced, WKB; n2_linear_response.py L1 with an isotropic m): every element of the khronon
medium is an oscillator, d^2 drho_T/dt^2 + w_p^2 drho_T = w_p^2 chi_s drho_b. A point mass M moving at v leaves the line
charge lambda(d) = chi_s M (w_p/v) sin(w_p d/v) at distance d behind it. By Gauss the orientation-averaged radial pull at
separation s is the charge inside s: T(eps) = 1 - cos(eps), eps = w_p s / v, relative to the static chi_s M.
Two choices of w_p: AMBIENT (self-consistent for the moving branch: the local charge rho_amb with the Galactic field's m),
and GENEROUS (the static halo's own rate, sqrt(2 G M/r^3) max(1, (g_N/a0)^(1/4)), an upper bound on how fast the
khronon around a star could respond at all; n2 W1).
Parts: T transfer (checks C1 Gauss vs direct quadrature, C2 small-eps slope 2, C3 the analytic wake vs a direct ODE
integration of the oscillator); M Mach numbers; S the moving Sun's Q2; W moving binaries per registered bin and the
binned shape (POST HOC); R a binary at rest in the khronon (hypothetical) and the rotation sub-effect.
Twin T3 (--twin T3): the wake uses cos in place of sin (wrong impulse response); C2 and C3 must fail.
Usage: python3 n3_moving_sun_binaries.py [--twin T3]
"""
import hashlib
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TWIN = sys.argv[sys.argv.index("--twin") + 1] if "--twin" in sys.argv else None
CHECKS, FACTS = [], {}
T0 = time.time()


def check(label, ok, detail=""):
    CHECKS.append({"label": label, "pass": bool(ok), "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}   {detail}", flush=True)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


print("famN n3_moving_sun_binaries.py -- the DR4 wide-binary fit carried no registered label; part B is POST HOC."
      + (f"  TWIN {TWIN}" if TWIN else ""))

# ------------------------------------------------------------------ constants (the record's values)
G = 6.67430e-11
MSUN = 1.98892e30
GM_SUN = G * MSUN
AU = 1.495978707e11
PC = 3.0856775814913673e16
KAU = 1e3 * AU
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GEXT = 1.778e-10
PARK = 5.2e-27
V_ROT = 220e3            # the record's frozen Galactic-rotation speed (AS3, AZ37); lower bound for the khronon at rest
V_CMB = 369.82e3         # CMB dipole speed, PROVISIONAL
V_REL_MIN = 10e3         # conservative floor on relative speeds of local disc stars (dispersions are 20-40 km/s)
RHO_AMB = 0.1 * MSUN / PC ** 3   # the record's upper local density (AS3 README line 41)
BINS = [(2, 3), (3, 5), (5, 7), (7, 10), (10, 15), (15, 20), (20, 30)]
MASSES = (1.0, 2.5)

q2_path = os.path.join(ROOT, "closure_2026_12_03/ARA2_bare_law_relativistic_action/q2_aqual_new.json")
ara5_path = os.path.join(ROOT, "closure_2026_12_03/ARA5_dr4_shape_test/ara5.json")
q2 = json.load(open(q2_path))
ara5 = json.load(open(ara5_path))
FACTS["inputs"] = {"q2_aqual_new.json": sha(q2_path), "ara5.json": sha(ara5_path)}
print(f"  inputs: q2_aqual_new.json sha256 {sha(q2_path)[:16]}; ara5.json sha256 {sha(ara5_path)[:16]} (read-only)")
Q2_STATIC = {r["footing"]: r["Q2_abs_s-2"] for r in q2["rows"] if r["g_ext"] == GEXT}
MU_E = {r["footing"]: (r["mu_e"], r["L_e"]) for r in q2["rows"] if r["g_ext"] == GEXT}


# ------------------------------------------------------------------ kernel (Arm A, AQUAL form), for the Galactic-field m's
def kernel(x):
    x = mp.mpf(x)
    lo, hi = (mp.sqrt(1 + 4 * x) - 1) / 2, mp.sqrt(x) + 1
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid * mid / (-mp.expm1(-mid)) < x:
            lo = mid
        else:
            hi = mid
    t = (lo + hi) / 2
    E = mp.exp(-t)
    mu = 1 - E
    dxdt = (2 * t * (1 - E) - t * t * E) / (1 - E) ** 2
    L = (E / dxdt) * x / mu
    dfdt = (2 * t * E * (1 - E) - t * t * E * (1 - E) - t * t * E * E) / (1 - E) ** 2
    return float(mu), float(L), float(1 - mu), float(dfdt / dxdt)


# ------------------------------------------------------------------ T: transfer of a point source moving through the medium
print("\nT  transfer (reduced oscillator model)")


def wake(kd):
    return math.cos(kd) if TWIN == "T3" else math.sin(kd)


def T_gauss(eps):
    """charge inside s (s = 1) of the analytic wake k*wake(k d), k = eps."""
    return quad(lambda d: eps * wake(eps * d), 0, 1, limit=400)[0]


def T_direct(eps):
    """orientation average of the radial pull at s = 1 from the line charge, by direct quadrature over angle and d."""
    def avg_radial(d):
        f = lambda u: (1 + d * u) / (1 + 2 * d * u + d * d) ** 1.5 / 2
        if abs(d - 1) < 1e-9:
            return 0.5
        return quad(f, -1, 1, limit=200)[0]
    lo = quad(lambda d: eps * wake(eps * d) * avg_radial(d), 0, 1 - 1e-7, limit=400)[0]
    hi = quad(lambda d: eps * wake(eps * d) * avg_radial(d), 1 + 1e-7, 1 + 40.0 / max(eps, 0.05), limit=800)[0]
    return lo + hi


rows_T = []
for eps in (0.01, 0.1, 0.5, 2.0):
    tg, td = T_gauss(eps), T_direct(eps)
    rows_T.append((eps, tg, td))
    print(f"  [info] eps = {eps:5.2f}: Gauss {tg:.6e}, direct {td:.6e}, 1 - cos(eps) = {1 - math.cos(eps):.6e}")
check("C1 Gauss (charge inside s) equals the direct orientation average of the radial pull (4 values of eps)",
      all(abs(tg - td) <= 2e-3 * max(abs(tg), 1e-12) + 1e-9 for _, tg, td in rows_T))
e1, e2 = 1e-3, 2e-3
slope = math.log(T_gauss(e2) / T_gauss(e1)) / math.log(e2 / e1)
FACTS["small_eps_slope"] = slope
check("C2 hypersonic limit: T(eps) ~ eps^2/2 (log-log slope 2 at eps = 1e-3)", abs(slope - 2) < 0.01, f"slope {slope:.4f}")
# C3: direct ODE of the oscillator driven by a narrow pulse: x'' + w^2 x = w^2 chi * pulse(t), w = chi = 1
tw = 0.01
pulse = lambda tt: math.exp(-0.5 * (tt / tw) ** 2) / (tw * math.sqrt(2 * math.pi))
ode = solve_ivp(lambda tt, yv: [yv[1], -yv[0] + pulse(tt)], (-0.2, 6.0), [0.0, 0.0], max_step=tw / 10, rtol=1e-10, atol=1e-13,
                dense_output=True)
tt = np.linspace(0.5, 6.0, 12)
err = max(abs(ode.sol(t_)[0] - wake(t_)) for t_ in tt)
check("C3 the analytic wake equals the oscillator's impulse response from a direct ODE integration (t = 0.5..6/w_p)",
      err < 2e-3, f"max difference {err:.1e}")

# ------------------------------------------------------------------ M: Mach numbers
print("\nM  speeds")
mach = {}
for f, a0 in FOOT.items():
    rM = math.sqrt(GM_SUN / a0)
    vflat = (GM_SUN * a0) ** 0.25
    mu, L, mperp, mpar = kernel(GEXT / a0)
    wp_perp = math.sqrt(4 * math.pi * G * RHO_AMB * (1 / mperp - 1))
    wp_par = math.sqrt(4 * math.pi * G * RHO_AMB * (1 / mpar - 1))
    mach[f] = {"r_M_AU": rM / AU, "v_flat_ms": vflat, "mu_e": mu, "L_e": L, "m_perp": mperp, "m_par": mpar,
               "wp_amb_perp": wp_perp, "wp_amb_par": wp_par}
    print(f"  [info] {f:9s} r_M = {rM/AU:7.0f} AU, (G M_sun a0)^1/4 = {vflat:6.1f} m/s, Mach at 220 km/s = {V_ROT/vflat:6.0f}, "
          f"at 369.8 km/s = {V_CMB/vflat:6.0f}; ambient w_p (perp, par) = {wp_perp:.2e}, {wp_par:.2e} s^-1")
check("M0 the Galactic-field kernel values match ARA2's q2_aqual_new.json (mu_e, L_e) to 1e-3 on both footings",
      all(abs(mach[f]["mu_e"] - MU_E[f][0]) < 1e-3 and abs(mach[f]["L_e"] - MU_E[f][1]) < 1e-3 for f in FOOT),
      "; ".join(f"{f}: mu {mach[f]['mu_e']:.4f} vs {MU_E[f][0]:.4f}, L {mach[f]['L_e']:.4f} vs {MU_E[f][1]:.4f}" for f in FOOT))
FACTS["mach"] = mach


def v_gen(M_msun, r, a0):
    """generous response speed of the khronon around a star: w r with w^2 = 2 G M/r^3 max(1, sqrt(g_N/a0)) (n2 W1)."""
    gN = G * M_msun * MSUN / r ** 2
    return math.sqrt(2 * G * M_msun * MSUN / r) * max(1.0, (gN / a0) ** 0.25)


def T_of(eps):
    return 1 - math.cos(eps) if eps < 1e-2 else T_gauss(eps)


# ------------------------------------------------------------------ S: the moving Sun
print("\nS  the moving Sun (G1 quantity Q2)")
sun = {}
for f, a0 in FOOT.items():
    rM = math.sqrt(GM_SUN / a0)
    T_sun = max(T_of(v_gen(1.0, x * rM, a0) / V_ROT) for x in np.logspace(math.log10(0.3), math.log10(3.0), 25))
    q_remnant = Q2_STATIC[f] * 10 * T_sun            # x10 for log and angular factors of the anisotropic part (estimate)
    q_amb = 10 * 4 * math.pi * G * RHO_AMB            # ambient charge plus its focused wake, <= 10 x 4 pi G rho_amb (estimate)
    q_tot = q_remnant + q_amb
    sun[f] = {"Q2_static": Q2_STATIC[f], "T_sun_generous": T_sun, "Q2_remnant_bound": q_remnant, "Q2_ambient_bound": q_amb,
              "Q2_moving_bound": q_tot, "over_park": q_tot / PARK}
    print(f"  [info] {f:9s} static |Q2| = {Q2_STATIC[f]:.3e} ({Q2_STATIC[f]/PARK:.2f} x Park); moving at >= 220 km/s: "
          f"generous T <= {T_sun:.2e}, remnant <= {q_remnant:.1e}, ambient <= {q_amb:.1e}, total <= {q_tot:.1e} s^-2 "
          f"= {q_tot/PARK:.1e} x Park")
FACTS["sun"] = sun
check("S1 moving Sun: |Q2| bound below the Park two-sigma bound on both footings (the static branch's 6.13x / 6.89x does "
      "not describe a Sun moving through the khronon)", all(v["Q2_moving_bound"] < PARK for v in sun.values()))

# ------------------------------------------------------------------ W: moving binaries, per registered bin; shape POST HOC
print("\nW  moving wide binaries per registered separation bin")
meas = [r["ratio"] for r in ara5["K3"]["rows"]]
sig = [r["sig_med"] for r in ara5["K3"]["rows"]]
binsW = []
for i, (lo, hi) in enumerate(BINS):
    row = {"bin_kAU": [lo, hi]}
    for f, a0 in FOOT.items():
        Tg = max(T_of(v_gen(Mm, s * KAU, a0) / V_ROT) for Mm in MASSES for s in (lo, hi))
        mperp, mpar = mach[f]["m_perp"], mach[f]["m_par"]
        wpa = max(mach[f]["wp_amb_perp"], mach[f]["wp_amb_par"])
        Ta = T_of(wpa * hi * KAU / V_ROT)
        Tr = max(T_of(v_gen(Mm, s * KAU, a0) / V_REL_MIN) for Mm in MASSES for s in (lo, hi))
        rb_static = ara5["rb"][f]["M1_ArmA"]["rb"][i]
        row[f] = {"T_generous_220": Tg, "T_ambient_220": Ta, "T_generous_10kms": Tr, "rb_static_ArmA": rb_static,
                  "rb_moving_bound": rb_static * Tg, "delta_rb": rb_static * Tg - rb_static}
    binsW.append(row)
print("  bin kAU   T_gen(220)  T_amb(220)  T_gen(10 km/s)   r_b static (can/alt)   r_b moving <= (can/alt)   measured")
for i, row in enumerate(binsW):
    c_, a_ = row["canonical"], row["alt"]
    print(f"  {BINS[i][0]:>3}-{BINS[i][1]:<3}  {c_['T_generous_220']:.2e}    {c_['T_ambient_220']:.1e}     "
          f"{c_['T_generous_10kms']:.2e}        {c_['rb_static_ArmA']:+.3f} / {a_['rb_static_ArmA']:+.3f}"
          f"          {c_['rb_moving_bound']:.1e} / {a_['rb_moving_bound']:.1e}      {meas[i]:+.3f} +- {sig[i]:.3f}")
FACTS["bins"] = binsW
check("W1 at >= 220 km/s through the khronon every bin's transfer is below 1e-3 on both footings (moving binaries read "
      "Newtonian; Arm A's registered band needs at least 0.85 of the static boost)",
      all(row[f]["T_generous_220"] < 1e-3 for row in binsW for f in FOOT))


def chi2(pred, smc=None):
    """ARA5's chi2_0 (ara5.py chi2s): registered error and the model's Monte-Carlo error in quadrature."""
    smc = smc or [0.0] * 7
    return sum((m_ - p_) ** 2 / (s_ ** 2 + q_ ** 2) for m_, p_, s_, q_ in zip(meas, pred, sig, smc))


shape = {}
for f in FOOT:
    st = ara5["rb"][f]["M1_ArmA"]["rb"]
    mv = [row[f]["rb_moving_bound"] for row in binsW]
    toward = ["toward" if abs(m_ - v_) < abs(m_ - s_) else "away" for m_, v_, s_ in zip(meas, mv, st)]
    smc = ara5["rb"][f]["M1_ArmA"]["sig_mc"]
    smc_mv = [q_ * row[f]["T_generous_220"] for q_, row in zip(smc, binsW)]
    shape[f] = {"chi2_static_ArmA": chi2(st, smc), "chi2_moving": chi2(mv, smc_mv), "chi2_newton": chi2([0.0] * 7),
                "ara5_chi2_M1": ara5["rb"][f]["M1_ArmA"]["chi2_0"], "ara5_chi2_M0": ara5["rb"][f]["M0_Newton"]["chi2_0"],
                "per_bin": toward,
                "pulls_static": [(m_ - s_) / e_ for m_, s_, e_ in zip(meas, st, sig)],
                "pulls_moving": [(m_ - v_) / e_ for m_, v_, e_ in zip(meas, mv, sig)]}
    print(f"  [POST HOC] {f:9s} chi2 (7 bins, registered errors): static Arm A {shape[f]['chi2_static_ArmA']:.2f} "
          f"(ARA5 {shape[f]['ara5_chi2_M1']:.2f}); moving khronon {shape[f]['chi2_moving']:.2f} (ARA5 Newton "
          f"{shape[f]['ara5_chi2_M0']:.2f}); per bin: {' '.join(toward)}")
FACTS["shape_post_hoc"] = shape
check("W2 chi2 code reproduces ARA5's printed chi2_0 for Arm A and Newton within 0.2 on both footings",
      all(abs(shape[f]["chi2_static_ArmA"] - shape[f]["ara5_chi2_M1"]) < 0.2 and abs(shape[f]["chi2_newton"] -
          shape[f]["ara5_chi2_M0"]) < 0.2 for f in FOOT))

# ------------------------------------------------------------------ R: a binary at rest in the khronon (hypothetical)
print("\nR  binary at rest in the khronon (hypothetical) and the rotation sub-effect of moving binaries")
rest = []
for lo, hi in BINS:
    s = math.sqrt(lo * hi) * KAU
    Mt = 2.0 * MSUN
    Om = math.sqrt(G * Mt * 1.2 / s ** 3)             # orbital rate with a boost about 1.2
    w_perp = math.sqrt(G * (Mt / 2) / s ** 3)         # the khronon's rate around one star at distance s (n2 W1)
    w_par = math.sqrt(2 * G * (Mt / 2) / s ** 3)
    vorb = Om * s
    rest.append({"s_kAU": s / KAU, "Omega_over_w_perp": Om / w_perp, "Omega_over_w_par": Om / w_par,
                 "v_orb_kms": vorb / 1e3, "v_orb_over_220": vorb / V_ROT})
    print(f"  [info] s = {s/KAU:5.1f} kAU: Omega/w_perp = {Om/w_perp:.2f}, Omega/w_par = {Om/w_par:.2f} (order unity: "
          f"transonic); v_orb = {vorb/1e3:.3f} km/s = {vorb/V_ROT:.1e} of 220 km/s")
FACTS["binary_at_rest"] = rest
check("R1 a binary at rest in the khronon orbits at about the khronon's own response rate (0.5 < Omega/w < 3 in every "
      "bin): order-unity, unsolved here (Flanagan 2023 Sec. V)",
      all(0.5 < r["Omega_over_w_perp"] < 3 and 0.5 < r["Omega_over_w_par"] < 3 for r in rest))
check("R2 for binaries moving at >= 220 km/s the orbital motion is below 5e-3 of the bulk motion in every bin",
      all(r["v_orb_over_220"] < 5e-3 for r in rest))

# ------------------------------------------------------------------ X: a common transfer factor (any khronon couplings)
print("\nX  one transfer factor T shared by the Sun and the binaries (same bulk speed to ~20 %, orbital motion < 5e-3)")
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}   # Arm A's registered band (ARA3 FROZEN_CRITERIA G2)
window = {}
for f in FOOT:
    t_g1 = PARK / Q2_STATIC[f]                       # G1 needs Q2_static x T <= Park
    t_g2 = (BAND[f][0] - 1) / (BAND[f][1] - 1)       # G2 needs (gamma - 1) x T >= lower edge, most lenient static = upper edge
    window[f] = {"T_max_for_G1": t_g1, "T_min_for_G2": t_g2, "empty": t_g1 < t_g2}
    print(f"  [info] {f:9s} G1 needs T <= {t_g1:.3f}; G2 needs T >= {t_g2:.3f} (lenient): window "
          f"{'EMPTY' if t_g1 < t_g2 else 'open'}")
FACTS["common_transfer_window"] = window
check("X1 with one transfer factor for Q2 and the boost, the G1 and G2 windows do not overlap on either footing",
      all(v["empty"] for v in window.values()))

FACTS["runtime_s"] = round(time.time() - T0, 1)
out = {"twin": TWIN, "facts": FACTS, "checks": CHECKS}
json.dump(out, open(os.path.join(HERE, f"n3_moving_sun_binaries{'_TWIN_' + TWIN if TWIN else ''}.json"), "w"), indent=1)
nfail = sum(not cc["pass"] for cc in CHECKS)
print(f"\nruntime {time.time() - T0:.1f} s")
if TWIN:
    print("RESULT (twin):", "bites (a check fails)" if nfail else "DOES NOT BITE")
    sys.exit(0 if nfail else 1)
print("RESULT:", "all checks PASS" if nfail == 0 else f"{nfail} check(s) FAIL")
sys.exit(0 if nfail == 0 else 1)
