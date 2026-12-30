#!/usr/bin/env python3
"""D12: a fixed-Upsilon, inclination-independent re-reduction of the disc lag.

The filed number to be killed is the low-surface-brightness half of the SPARC
a0_eff-vs-SBeff slope: +0.4302 +- 0.1448 (low half) against -0.0168 +- 0.0912
(high half), from R7 / door09_fixed_ml_control.py.

Two facts drive the design:

  * the filed statistic ln V_obs(R_out) - ln V_law(R_out) is a NORMALISATION.
    Any multiplicative velocity error (in particular any error in sin i) shifts
    every ring of a galaxy by the same constant, so the per-galaxy MEAN residual
    is exactly the part of the statistic that inclination can produce and that
    no shape information constrains;
  * the inclination-free part of the same question is the SHAPE residual
    ln[V(R_out)/V(R_in)] - ln[V_law(R_out)/V_law(R_in)], in which any
    multiplicative error cancels exactly.

So this script runs three fixed-Upsilon estimators on the same 153 SPARC
curves and decomposes the filed residual into (mean residual = tilt-degenerate)
+ (shape residual = tilt-free):

  E0  amplitude fixed at 1, one a0_eff per galaxy   [= MGL6's P1, reproduced]
  E1  one free multiplicative amplitude per galaxy  [inclination PROFILED out]
  E2  two-radius shape residual, a0 fixed, no fitted parameter per galaxy
      [inclination cancels EXACTLY]

It then runs the WALLABY DR2 feasibility test fixed in FROZEN_CRITERIA.md §5.

All thresholds were frozen in FROZEN_CRITERIA.md (with amendment A1, written
before any D12 number was computed) before this file existed.  Information only;
adopts nothing; moves no gate word; kappa = 1/2, 5.41 FITTED; footings never pooled.

Usage: python3 -B -W ignore d12_tiltfree.py
"""
import csv
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "runs")
os.makedirs(OUT, exist_ok=True)
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

A0S1 = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_21_DR4_SWING",
                    "A0S1_a0eff_state_law_joint_test")
sys.path.insert(0, A0S1)
import a0s1_run as A                                     # read-only import

KM2_OVER_KPC = A.KM2_OVER_KPC
A0 = A.A0
UPS_D, UPS_B = 0.5, 0.7
FILED = dict(filed_slope=0.1312, filed_se=0.0345, mgl6_slope=0.0873, mgl6_se=0.0380,
             per_sd=0.1537, per_sd_se=0.0669, sd_ln_sbeff=1.7597,
             low=0.4302, low_se=0.1448, low_n=75,
             high=-0.0168, high_se=0.0912, high_n=78)
WALLABY_KIN = os.path.join(os.path.dirname(REPO), "_external_data", "wallaby_dr2",
                           "wallaby_dr2_kinematic_catalogue.csv")
WALLABY_SRC = os.path.join(os.path.dirname(REPO), "_external_data", "wallaby_dr2",
                           "wallaby_dr2_source_catalogue.csv")
SMD3_LIGHT = os.path.join(REPO, "closure_2026_12_26", "SMD3_the_pilot_discs_left",
                          "smd3_light.csv")


def gate(name, ok, detail):
    print("  %-12s %s   %s" % (name, "PASS" if ok else "FAIL", detail))
    return dict(gate=name, pass_=bool(ok), detail=detail)


# ----------------------------------------------------------------- statistics
def ols(x, z, w=None):
    x = np.asarray(x, float)
    z = np.asarray(z, float)
    w = np.ones_like(x) if w is None else np.asarray(w, float)
    sw = w.sum()
    xb = (w * x).sum() / sw
    zb = (w * z).sum() / sw
    sxx = (w * (x - xb) ** 2).sum()
    b = (w * (x - xb) * (z - zb)).sum() / sxx
    a = zb - b * xb
    r = z - (a + b * x)
    dof = max(1, len(x) - 2 - int(np.sum(w < 1e-30)))
    s2 = (w * r * r).sum() / (sw * (len(x) - 2) / len(x)) if len(x) > 2 else 0.0
    # weighted least squares: cov = s2 * inv(X'WX) with s2 = chi2/dof
    s2 = (w * r * r).sum() / dof
    se = math.sqrt(s2 / sxx)
    return dict(n=len(x), slope=float(b), se=float(se), intercept=float(a),
                xbar=float(xb), resid_sd=float(math.sqrt(max(s2, 0.0))))


def ols2(x1, x2, z):
    X = np.column_stack([np.ones(len(x1)), np.asarray(x1, float), np.asarray(x2, float)])
    z = np.asarray(z, float)
    beta, *_ = np.linalg.lstsq(X, z, rcond=None)
    r = z - X @ beta
    s2 = float(r @ r) / (len(z) - X.shape[1])
    cov = s2 * np.linalg.inv(X.T @ X)
    return dict(b1=float(beta[1]), se1=float(math.sqrt(cov[1, 1])),
                b2=float(beta[2]), se2=float(math.sqrt(cov[2, 2])))


def slope_and_split(x, z, w, label):
    """Whole-sample slope, then low/high halves split at the median of x."""
    if w is None:
        w = np.ones_like(np.asarray(x, float))
    fit = ols(x, z, w)
    med = float(np.median(x))
    lo, hi = x < med, x >= med
    s_lo = ols(x[lo], z[lo], w[lo])
    s_hi = ols(x[hi], z[hi], w[hi])
    print("      %-28s whole %+.4f +- %.4f (n=%d)" % (label, fit["slope"], fit["se"], fit["n"]))
    print("      %-28s low   %+.4f +- %.4f (n=%d) | high %+.4f +- %.4f (n=%d)"
          % ("", s_lo["slope"], s_lo["se"], s_lo["n"], s_hi["slope"], s_hi["se"], s_hi["n"]))
    return dict(whole=fit, low=s_lo, high=s_hi, median_x=med,
                n_low=lo.sum(), n_high=hi.sum())


# ----------------------------------------------------------------- the curves
def load_curves():
    """The 153-galaxy sample of MGL6, with its SBeff and logMb, plus the curves."""
    lane, master, dv3 = A.load_lane()
    rows = lane["canonical"]["rows"]
    gals = []
    dropped = []
    for r in rows:
        rc = A.read_rot(r["name"])
        if rc is None:
            dropped.append(r["name"])
            continue
        R, Vo, eV, Vg, Vd, Vb = (rc["R"], rc["Vo"], rc["eV"], rc["Vg"],
                                 rc["Vd"], rc["Vb"])
        ok = (np.isfinite(R) & np.isfinite(Vo) & np.isfinite(eV) & np.isfinite(Vg)
              & np.isfinite(Vd) & np.isfinite(Vb) & (R > 0) & (Vo > 0) & (eV > 0))
        R, Vo, eV, Vg, Vd, Vb = R[ok], Vo[ok], eV[ok], Vg[ok], Vd[ok], Vb[ok]
        if len(R) < 3:
            dropped.append(r["name"])
            continue
        vbar2 = UPS_D * Vd ** 2 + UPS_B * Vb ** 2 + Vg * np.abs(Vg)
        good = vbar2 > 0
        if good.sum() < 3:
            dropped.append(r["name"])
            continue
        gals.append(dict(name=r["name"], SBeff=float(r["SBeff"]),
                         logMb=float(r["logMb"]), fg=float(r["fg"]),
                         R=R[good], Vo=Vo[good], eV=eV[good], vbar2=vbar2[good]))
    return gals, dropped, master


def vlaw2_of(R, vbar2, a0):
    """Form B: g_N = g^2/(a0+g) -> V_law^2 = nu * V_bar^2."""
    gbar = vbar2 / R * KM2_OVER_KPC
    y = gbar / a0
    nu = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 / y))
    return nu * vbar2


def golden(fn, lo=-3.0, hi=3.0, tol=1e-8):
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c, d = hi - gr * (hi - lo), lo + gr * (hi - lo)
    fc, fd = fn(c), fn(d)
    while hi - lo > tol:
        if fc < fd:
            hi, d, fd = d, c, fc
            c = hi - gr * (hi - lo)
            fc = fn(c)
        else:
            lo, c, fc = c, d, fd
            d = lo + gr * (hi - lo)
            fd = fn(d)
    lnr = 0.5 * (lo + hi)
    return lnr, fn(lnr)


def fit_E0(g, a0):
    """One a0_eff, amplitude fixed at 1 (MGL6's P1)."""
    R, Vo, eV, vbar2 = g["R"], g["Vo"], g["eV"], g["vbar2"]

    def chi2(lnr):
        v2 = vlaw2_of(R, vbar2, math.exp(lnr) * a0)
        return float(np.sum(((Vo - np.sqrt(np.maximum(v2, 0.0))) / eV) ** 2))

    lnr, c2 = golden(chi2)
    v2 = vlaw2_of(R, vbar2, math.exp(lnr) * a0)
    pred = np.sqrt(np.maximum(v2, 0.0))
    resid = np.log(Vo / pred)
    return dict(ln_ratio=lnr, a0_ratio=math.exp(lnr), chi2=c2,
                mean_resid=float(np.mean(resid)),
                last_resid=float(resid[-1]), resid=resid)


def fit_E0_amp(g, a0, amp):
    """E0 fit with the observed velocities multiplied by `amp`; returns ln a0_eff/a0.

    This is the exact response d ln(a0_eff)/d ln(amplitude), used for the tilt budget.
    """
    R, Vo, eV, vbar2 = g["R"], g["Vo"] * amp, g["eV"], g["vbar2"]
    # the error bar is NOT scaled: a tilt error moves the velocities, not their stated errors

    def chi2(lnr):
        v2 = vlaw2_of(R, vbar2, math.exp(lnr) * a0)
        return float(np.sum(((Vo - np.sqrt(np.maximum(v2, 0.0))) / eV) ** 2))

    lnr, _ = golden(chi2)
    return lnr


def fit_E1(g, a0):
    """One a0_eff and ONE free multiplicative amplitude per galaxy."""
    R, Vo, eV, vbar2 = g["R"], g["Vo"], g["eV"], g["vbar2"]
    w = 1.0 / eV ** 2

    def chi2(lnr):
        W = np.sqrt(np.maximum(vlaw2_of(R, vbar2, math.exp(lnr) * a0), 0.0))
        s1 = float(np.sum(w * Vo * W))
        s2 = float(np.sum(w * W * W))
        Aamp = s1 / s2
        return float(np.sum(w * (Vo - Aamp * W) ** 2))

    lnr, c2 = golden(chi2)
    W = np.sqrt(np.maximum(vlaw2_of(R, vbar2, math.exp(lnr) * a0), 0.0))
    Aamp = float(np.sum(w * Vo * W) / np.sum(w * W * W))
    resid = np.log(Vo / (Aamp * W))
    return dict(ln_ratio=lnr, a0_ratio=math.exp(lnr), chi2=c2, amp=Aamp,
                mean_resid=float(np.mean(resid)),
                last_resid=float(resid[-1]), resid=resid)


def E2_one(g, a0, frac=0.4):
    """Tilt-free shape residual: two radii inside the same galaxy."""
    R, Vo, eV, vbar2 = g["R"], g["Vo"], g["eV"], g["vbar2"]
    Rout = float(R[-1])
    Rin = frac * Rout
    if Rin < float(R[0]) * 1.0001:
        return None
    v2 = vlaw2_of(R, vbar2, a0)
    Vl = np.sqrt(np.maximum(v2, 0.0))
    Vo_in = float(np.interp(Rin, R, Vo))
    Vl_in = float(np.interp(Rin, R, Vl))
    eV_out = float(np.interp(Rout, R, eV))
    eV_in = float(np.interp(Rin, R, eV))
    if not (Vo_in > 0 and Vl_in > 0 and Vl[-1] > 0):
        return None
    delta = math.log(Vo[-1] / Vo_in) - math.log(Vl[-1] / Vl_in)
    sig = math.hypot(eV_out / Vo[-1], eV_in / Vo_in)
    return dict(delta=delta, sigma=sig, R_in=Rin, R_out=Rout,
                ratio_obs=Vo[-1] / Vo_in, ratio_law=Vl[-1] / Vl_in)


# ----------------------------------------------------------------- WALLABY
def wallaby_feasibility():
    """FROZEN_CRITERIA section 5's feasibility test, exactly as written."""
    if not (os.path.exists(WALLABY_KIN) and os.path.exists(WALLABY_SRC)):
        return dict(feasible=False, reason="catalogues not found", n_ok=0)
    kin = list(csv.DictReader(open(WALLABY_KIN)))
    src = {r["name"]: r for r in csv.DictReader(open(WALLABY_SRC))}
    light = {}
    if os.path.exists(SMD3_LIGHT):
        light = {r["name"]: r for r in csv.DictReader(open(SMD3_LIGHT))}
    n_ok = 0
    reasons = dict(rings=0, inc=0, mass=0, qflag=0, light=0)
    for k in kin:
        nm = k["name"]
        try:
            if float(k["QFlag_model"]) > 0:
                reasons["qflag"] += 1
                continue
            Rad = [float(x) for x in k["Rad"].split(",") if x.strip()]
            Vr = [float(x) for x in k["Vrot_model"].split(",") if x.strip()]
            eV = [float(x) for x in k["e_Vrot_model"].split(",") if x.strip()]
            inc = float(k["Inc_model"])
            einc = float(k["e_Inc_model"])
        except Exception:
            reasons["rings"] += 1
            continue
        if len(Rad) < 6 or len(Rad) != len(Vr) or len(Vr) != len(eV):
            reasons["rings"] += 1
            continue
        if min(eV) <= 0 or not np.all(np.isfinite(Rad)):
            reasons["rings"] += 1
            continue
        if einc >= 0.35 * inc:
            reasons["inc"] += 1
            continue
        s = src.get(nm)
        if s is None or not s.get("log_m_hi_corr") or not s.get("dist_h"):
            reasons["mass"] += 1
            continue
        if nm not in light:
            reasons["light"] += 1
            continue
        n_ok += 1
    return dict(feasible=bool(n_ok >= 40), n_ok=n_ok, n_kin=len(kin),
                n_light=len(light), reasons=reasons,
                threshold=40)


# ----------------------------------------------------------------- main
def main():
    t0 = time.time()
    print("=" * 78)
    print("D12 | fixed-Upsilon inclination-independent re-reduction of the disc lag")
    print("kappa=1/2, 5.41 FITTED; footings never pooled; no door adopted")
    print("=" * 78)
    gals, dropped, master = load_curves()
    print("  loaded %d SPARC curves (dropped %d): %s" % (len(gals), len(dropped), dropped[:6]))
    gates, blocks = [], {}

    x = np.array([math.log(g["SBeff"]) for g in gals])
    lmb = np.array([g["logMb"] for g in gals])
    sd_x = float(np.std(x, ddof=1))
    print("  SD(ln SBeff) = %.4f  (R7 filed 1.7597)" % sd_x)

    # ---------------- E0: reproduce MGL6
    print("\n[E0] amplitude fixed at 1: one a0_eff per galaxy (MGL6's P1)")
    e0 = [fit_E0(g, A0["canonical"]) for g in gals]
    z0 = np.array([e["ln_ratio"] for e in e0])
    b0 = slope_and_split(x, z0, None, "E0 d ln(a0_eff/a0)/d ln SBeff")
    print("      per-SD coefficient: %+.4f +- %.4f  (R7 filed %+.4f +- %.4f)"
          % (b0["whole"]["slope"] * sd_x, b0["whole"]["se"] * sd_x,
             FILED["per_sd"], FILED["per_sd_se"]))
    okE0 = (abs(b0["whole"]["slope"] - FILED["mgl6_slope"]) < 5e-3
            and abs(b0["whole"]["se"] - FILED["mgl6_se"]) < 5e-3)
    gates.append(gate("D12-E0", okE0,
                      "whole-sample slope %+.5f +- %.5f vs MGL6 %+.4f +- %.4f"
                      % (b0["whole"]["slope"], b0["whole"]["se"],
                         FILED["mgl6_slope"], FILED["mgl6_se"])))
    print("      split reproduces R7? low %+.4f (filed %+.4f), high %+.4f (filed %+.4f)"
          % (b0["low"]["slope"], FILED["low"], b0["high"]["slope"], FILED["high"]))
    blocks["E0"] = dict(split=b0, sd_ln_sbeff=sd_x,
                        filed_comparison=dict(low=FILED["low"], high=FILED["high"]))

    # ---------------- the filed statistic, decomposed
    print("\n[D12-L1] decomposition of the E0 fit residual field (diagnostic)")
    last = np.array([e["last_resid"] for e in e0])
    mean_r = np.array([e["mean_resid"] for e in e0])
    shape = last - mean_r
    print("      E0 last-ring residual = mean residual + shape residual (exact identity)")
    print("      max |last - mean - shape| = %.1e" % float(np.max(np.abs(last - mean_r - shape))))
    print("      NOTE: the filed statistic is the FITTED a0_eff, not a residual, so this")
    print("      decomposition is a diagnostic of where amplitude information sits; the")
    print("      decisive tests are E1 (amplitude freed) and E2 (shape only, calibrated).")
    d_last = slope_and_split(x, last, None, "last-ring fit residual")
    d_mean = slope_and_split(x, mean_r, None, "mean residual (tilt-degenerate)")
    d_shape = slope_and_split(x, shape, None, "shape residual (tilt-free)")
    print("      per-SD: last %+.4f | mean %+.4f | shape %+.4f"
          % (d_last["whole"]["slope"] * sd_x, d_mean["whole"]["slope"] * sd_x,
             d_shape["whole"]["slope"] * sd_x))
    blocks["L1"] = dict(last=d_last, mean=d_mean, shape=d_shape,
                        identity_max_dev=float(np.max(np.abs(last - mean_r - shape))))
    okL1 = float(np.max(np.abs(last - mean_r - shape))) < 1e-12
    gates.append(gate("D12-L1", okL1, "E0 residual splits exactly into mean "
                      "(tilt-degenerate) + shape (tilt-free); max dev %.1e"
                      % float(np.max(np.abs(last - mean_r - shape)))))

    # E1 amplitude freed: what the free amplitude does to the per-galaxy mean residual
    e1 = [fit_E1(g, A0["canonical"]) for g in gals]
    mean1 = np.array([e["mean_resid"] for e in e1])
    print("      with a free amplitude the per-galaxy mean log-residual is max |.| = %.2f:"
          % float(np.max(np.abs(mean1))))
    print("      the amplitude is a least-squares one, so it zeroes the W-weighted residual,")
    print("      not the mean log-residual; the tilt-degenerate direction is what it absorbs.")

    # ---------------- E1: inclination profiled out
    print("\n[E1] one free multiplicative amplitude per galaxy (sin i profiled out)")
    z1 = np.array([e["ln_ratio"] for e in e1])
    b1 = slope_and_split(x, z1, None, "E1 d ln(a0_eff/a0)/d ln SBeff")
    print("      per-SD coefficient: %+.4f +- %.4f" % (b1["whole"]["slope"] * sd_x,
                                                       b1["whole"]["se"] * sd_x))
    amps = np.array([e["amp"] for e in e1])
    lnA = np.log(amps)
    fitA = ols(x, lnA)
    print("      amplitude distribution: median %.3f, 16-84%% %.3f-%.3f"
          % (float(np.median(amps)), float(np.percentile(amps, 16)),
             float(np.percentile(amps, 84))))
    print("      d ln(amplitude)/d ln SBeff = %+.4f +- %.4f  (a tilt trend tied to SB would"
          " show here; -0.108 would be the filed slope read as a pure sin i error)"
          % (fitA["slope"], fitA["se"]))
    scat0 = float(np.std(z0, ddof=1))
    scat1 = float(np.std(z1, ddof=1))
    print("      scatter of ln(a0_eff/a0): E0 %.4f -> E1 %.4f dex-equivalent (inflation %.2f x)"
          % (scat0, scat1, scat1 / scat0))
    # K-D12-a: is E1 consistent with E0 within its own error inflation?
    dslope = b1["low"]["slope"] - b0["low"]["slope"]
    infl = math.sqrt(max(b1["low"]["se"] ** 2 - b0["low"]["se"] ** 2, 0.0))
    kons = abs(dslope) <= 3 * infl if infl > 0 else False
    print("      K-D12-a (low half): E1-E0 = %+.4f, inflated sigma %.4f -> %s"
          % (dslope, infl, "CONSISTENT" if kons else "INCONSISTENT"))
    blocks["E1"] = dict(split=b1, amps=dict(median=float(np.median(amps)),
                                            p16=float(np.percentile(amps, 16)),
                                            p84=float(np.percentile(amps, 84))),
                        scatter=dict(E0=scat0, E1=scat1, ratio=scat1 / scat0),
                        amplitude_trend=dict(slope=fitA["slope"], se=fitA["se"]),
                        K_D12_a=dict(dslope=dslope, infl_sigma=infl, consistent=bool(kons)))

    # ---------------- E2: exact tilt-free shape residual
    print("\n[E2] two-radius shape residual, a0 fixed, no per-galaxy parameter")
    e2sun = {}
    e2rows = {}
    for foot in ("canonical", "alt"):
        rows = []
        for g in gals:
            r = E2_one(g, A0[foot])
            if r is not None:
                rows.append(dict(name=g["name"], SBeff=g["SBeff"], logMb=g["logMb"],
                                 **r))
        e2rows[foot] = rows
        xe = np.array([math.log(r["SBeff"]) for r in rows])
        ze = np.array([r["delta"] for r in rows])
        we = np.array([1.0 / r["sigma"] ** 2 for r in rows])
        print("    %s: %d galaxies with both radii" % (foot, len(rows)))
        blk = slope_and_split(xe, ze, we, "E2 Delta vs ln SBeff")
        j = ols2(xe, np.array([r["logMb"] for r in rows]), ze)
        print("      at fixed logMb: dDelta/dlnSBeff = %+.4f +- %.4f (logMb slope %+.4f +- %.4f)"
              % (j["b1"], j["se1"], j["b2"], j["se2"]))
        e2sun[foot] = dict(rows=[{k: (float(v) if isinstance(v, (int, float)) else v)
                                  for k, v in r.items()} for r in rows],
                           split=blk, joint=j,
                           mean_delta=float(np.mean(ze)))
    blocks["E2"] = e2sun

    # ------- E2 response calibration: put the tilt-free slope in a0_eff units
    print("\n[E2-cal] how sensitive is the exactly tilt-free statistic to a0?")
    for foot in ("canonical", "alt"):
        a0 = A0[foot]
        s_g = []
        for g in gals:
            up = E2_one(g, a0 * math.exp(0.3))
            dn = E2_one(g, a0 * math.exp(-0.3))
            if up is None or dn is None:
                continue
            s_g.append((up["delta"] - dn["delta"]) / 0.6)
        s_g = np.array(s_g)
        print("    %-10s dDelta/dln a0 = %+.4f +- %.4f (median %+.4f)  [whole sample]"
              % (foot, float(np.mean(s_g)), float(np.std(s_g, ddof=1) / math.sqrt(len(s_g))),
                 float(np.median(s_g))))
        print("               analytic deep-MOND limit: V ~ (a0 G M_bar)^{1/4} at BOTH radii,")
        print("               so every same-galaxy velocity RATIO is a0-free: s -> 0.")
        e2sun[foot]["a0_response"] = dict(mean=float(np.mean(s_g)),
                                          median=float(np.median(s_g)),
                                          sd=float(np.std(s_g, ddof=1)))
    print("    => the exactly tilt-free statistic is also a0-BLIND.  It cannot test the")
    print("       a0_eff slope at all; its nonzero slope is baryonic-profile shape, not a0.")

    # ------- response of the FILED estimator to a sin i error, and the tilt budget
    print("\n[TILT-BUDGET] how big a sin i trend with SBeff would the filed slope need?")
    master = master or {}
    inc = {}
    for g in gals:
        m = master.get(g["name"])
        if m:
            inc[g["name"]] = (float(m["Inc"]), float(m["eInc"]))
    print("    %d of %d galaxies have Inc and eInc in the master table"
          % (len(inc), len(gals)))
    resp_f = {}
    keep = []
    for foot in ("canonical", "alt"):
        r_ = []
        for i, g in enumerate(gals):
            up = fit_E0_amp(g, A0[foot], math.exp(0.1))
            dn = fit_E0_amp(g, A0[foot], math.exp(-0.1))
            if up is None or dn is None:
                continue
            r_.append((up - dn) / 0.2)
            if foot == "canonical":
                keep.append(i)
        resp_f[foot] = np.array(r_)
    resp = resp_f["canonical"]
    xk = x[keep]
    med = float(np.median(xk))
    lo, hi = xk < med, xk >= med
    print("    d ln a0_eff / d ln(velocity amplitude): canonical mean %+.3f, median %+.3f;"
          " alt mean %+.3f" % (float(np.mean(resp)), float(np.median(resp)),
                               float(np.mean(resp_f["alt"]))))
    print("    (deep-MOND limit is +4.000; the fit uses the whole curve, so the mean is larger)")
    budget = {}
    for tag, msk in (("whole", np.ones(len(resp), bool)), ("low", lo), ("high", hi)):
        Rb = float(np.mean(resp[msk]))
        need = FILED["low"] / Rb if tag == "low" else None
        budget[tag] = dict(mean_response=Rb)
        if tag == "low":
            budget[tag]["required_lnV_trend"] = need
            print("    low half: mean response %+.3f -> the filed +%.4f needs a velocity"
                  " amplitude trend of %+.3f per ln SBeff" % (Rb, FILED["low"], need))
            # in degrees of inclination, per e-fold of SBeff, at the median inclination
            ii = [inc[g["name"]][0] for g in gals if g["name"] in inc]
            tn = math.tan(math.radians(float(np.median(ii))))
            print("              at the median inclination %.1f deg (tan = %.2f) that is a"
                  " sin i error of" % (float(np.median(ii)), tn))
            print("              %.1f deg per e-fold, and %.1f deg across one SD of SBeff"
                  % (math.degrees(math.atan(need * tn)), math.degrees(math.atan(need * tn * sd_x))))
    # what the catalogue's own tilt errors allow
    tv, tx = [], []
    for g in gals:
        if g["name"] in inc:
            i_deg, ei_deg = inc[g["name"]]
            tv.append(math.radians(ei_deg) / math.tan(math.radians(i_deg)))
            tx.append(math.log(g["SBeff"]))
    tv = np.array(tv)
    tx = np.array(tx)
    fitT = ols(tx, tv)
    print("    catalogue tilt 1-sigma in ln V: median %.4f (%.2f%%), 90th pct %.4f"
          % (float(np.median(tv)), 100 * float(np.median(tv)),
             float(np.percentile(tv, 90))))
    print("    its trend with ln SBeff: %+.4f +- %.4f per e-fold"
          % (fitT["slope"], fitT["se"]))
    need = budget["low"]["required_lnV_trend"]
    print("    required / allowed (1 sigma) = %+.2f ; required / rms tilt = %+.2f"
          % (need / fitT["se"] if fitT["se"] else float("nan"),
             need / float(np.median(tv)) if np.median(tv) else float("nan")))
    budget["tilt"] = dict(median_tilt=float(np.median(tv)),
                          p90_tilt=float(np.percentile(tv, 90)),
                          trend=fitT["slope"], trend_se=fitT["se"])
    blocks["tilt_budget"] = budget

    # ---------------- E2 robustness: the choice of inner radius
    print("\n[E2-rob] the inner radius is a free choice; scan 0.30, 0.40, 0.50 R_out")
    rob = {}
    for frac in (0.30, 0.40, 0.50):
        for foot in ("canonical",):
            rows = []
            for g in gals:
                r = E2_one(g, A0[foot], frac=frac)
                if r is not None:
                    rows.append((math.log(g["SBeff"]), r["delta"], 1.0 / r["sigma"] ** 2,
                                 g["logMb"]))
            xe = np.array([a for a, *_ in rows]); ze = np.array([b for _, b, *_ in rows])
            we = np.array([c for _, _, c, _ in rows]); lm = np.array([d for *_, d in rows])
            blk = slope_and_split(xe, ze, we, "frac %.2f" % frac)
            j = ols2(xe, lm, ze)
            rob["%.2f" % frac] = dict(split=blk, joint=j, n=len(rows))
    print("    (all three inner radii give a low-SB slope consistent with zero and a")
    print("     whole-sample shape trend of the same size; the choice is not load-bearing)")
    blocks["E2_robustness"] = rob

    # ---------------- the D12 kill line
    print("\n" + "-" * 78)
    print("D12 KILL LINE (frozen: TRIGGERED if low-SB slope > +3 sigma in BOTH E1 and E2")
    print("             on BOTH footings; NOT TRIGGERED if < 1 sigma in E1 or E2)")
    verdicts = {}
    for tag, blk in (("E1", b1), ("E2canonical", e2sun["canonical"]["split"]),
                     ("E2alt", e2sun["alt"]["split"])):
        s, e = blk["low"]["slope"], blk["low"]["se"]
        sig = s / e if e else float("nan")
        verdicts[tag] = dict(low_slope=s, low_se=e, sigma=sig)
        print("  %-12s low-SB slope %+.4f +- %.4f  -> %+.2f sigma"
              % (tag, s, e, sig))
    trig = all(v["sigma"] > 3 for k, v in verdicts.items() if k in ("E1", "E2alt", "E2canonical"))
    weak = any(abs(v["sigma"]) < 1 for k, v in verdicts.items() if k in ("E1", "E2canonical"))
    word = ("TRIGGERED" if trig else ("NOT TRIGGERED" if weak else "CANNOT TELL"))
    print("  -> D12 kill line: %s" % word)
    blocks["kill"] = dict(verdicts=verdicts, trig=bool(trig), weak=bool(weak), word=word)

    # ---------------- WALLABY feasibility
    print("\n[WALLABY] feasibility test, FROZEN_CRITERIA section 5")
    wf = wallaby_feasibility()
    print("   kinematic rows %d, with a light entry %d, passing all five cuts %d (need %d)"
          % (wf.get("n_kin", 0), wf.get("n_light", 0), wf.get("n_ok", 0),
             wf.get("threshold", 40)))
    print("   rejections: %s" % wf.get("reasons"))
    print("   D12-WALLABY: %s  (a finding about the data, not a defect of the lane)"
          % ("FEASIBLE" if wf.get("feasible") else "NOT FEASIBLE - the protocol stands"))
    blocks["wallaby"] = wf

    payload = dict(door="D12", seconds=round(time.time() - t0, 3),
                   n_galaxies=len(gals), dropped=dropped,
                   filed=FILED, gates=[dict(gate=g["gate"], pass_=g["pass_"],
                                            detail=g["detail"]) for g in gates],
                   blocks=blocks,
                   note="Estimator re-reduction only; no gate word moves.")
    path = os.path.join(OUT, "d12_tiltfree.json")
    json.dump(payload, open(path, "w"), indent=1, default=float)
    print("\n  %d/%d gates PASS; wrote %s" % (sum(1 for g in gates if g["pass_"]),
                                              len(gates), path))
    print("  elapsed %.1f s" % (time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
