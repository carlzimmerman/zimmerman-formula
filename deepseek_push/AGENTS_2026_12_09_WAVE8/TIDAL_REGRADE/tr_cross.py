#!/usr/bin/env python3
"""TIDAL_REGRADE stage 6: the exact crossings and the joint window.

Reads the four stage files and computes, per footing, the three T* intervals that the acceptance names:
  G1        total solar quadrupole (template + S' term) <= 1 x Park   -> [0, T_G1]; the upper end is bisected here
  G2        pooled gamma (the template row) inside Arm A's band      -> [T_lo, T_hi]; ends interpolated in log T*
  bins      all seven DR4 bins inside their 95 % CIs                 -> [T_ci, inf); T_ci interpolated where max|z| = 1.96
and their intersection.  The G2 carrier row (template + local S' push) is reported beside; it is at the
estimator's 0.90 floor at every scanned T*.

    python3 -B tr_cross.py     -> tr_cross.json / tr_cross.out
"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tr_common as K
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.join(K.REPO, "closure_2026_12_08/RGT1_form_bt_regrade"))
import rgt1_tss1 as R

OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

B = json.load(open(os.path.join(HERE, "tr_bins.json")))
G1 = json.load(open(os.path.join(HERE, "tr_g1.json")))
G2 = json.load(open(os.path.join(HERE, "tr_g2.json")))
FIT = json.load(open(os.path.join(HERE, "tr_fit.json")))
RES = dict(lane="TIDAL_REGRADE", stage="cross", footing={})

P("TIDAL_REGRADE stage 6: the crossings and the joint window (compact edge, n = 0.7)")
TH = np.linspace(0, np.pi, 1441); C_, S_ = np.cos(TH), np.sin(TH)
TR = getattr(np, "trapezoid", None) or np.trapz
def ge_of(gobs, a0):
    return a0 * brentq(lambda y: y * float(R.nu(y)) - gobs / a0, 1e-9, gobs / a0)
def Sf(T_, Ts, n=0.7):
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        u = np.exp(np.minimum(n * np.log(np.maximum(np.asarray(T_, float) / Ts, 1e-300)), 700.0))
        return np.exp(-u)
def Spf(T_, Ts, n=0.7):
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        u = np.exp(np.minimum(n * np.log(np.maximum(np.asarray(T_, float) / Ts, 1e-300)), 700.0))
        return -n * u * np.exp(-u) / np.asarray(T_, float)
def tzz(f, Ts, n=0.7, which="template", nr=2401):
    a0 = K.A0[f]; ge = ge_of(2.32e-10, a0); rs = (2 * K.G * K.MSUN / Ts) ** (1 / 3)
    rg = np.geomspace(rs / 300, rs * 300, nr); v = []; nue = float(R.nu(ge / a0))
    for r in rg:
        gs = K.G * K.MSUN / r ** 2; gm = np.sqrt(gs ** 2 + ge ** 2 - 2 * gs * ge * C_)
        if which == "template":
            m1 = R.nu(gm / a0) - 1
            Vr = m1 * gs - (m1 - (nue - 1)) * ge * C_; Vt = (m1 - (nue - 1)) * ge * S_
            dk_r = -3 * (3 * C_ ** 2 - 1) / r ** 4; dk_t = -6 * C_ * S_ / r ** 4
            v.append(Sf(2 * K.G * K.MSUN / r ** 3 + K.T_HOST, Ts, n) * TR((Vr * dk_r + Vt * dk_t) * 2 * np.pi * S_, TH) * r ** 2)
        else:
            v.append(Spf(2 * K.G * K.MSUN / r ** 3 + K.T_HOST, Ts, n) * TR((36 * S_ ** 2 - 24) * R.WQ(gm, a0) * 2 * np.pi * S_, TH) / r ** 3)
    return TR(np.array(v), rg) / (4 * np.pi if which == "template" else 8 * np.pi)
def g1_total(f, Ts):
    a = tzz(f, Ts, which="template"); b = tzz(f, Ts, which="sp")
    return 1.5 * abs(a + b) / K.PARK, 1.5 * abs(a) / K.PARK, 1.5 * abs(b) / K.PARK

def interp_cross(xs, ys, target):
    """First x (ascending) where a monotone ys crosses target, linear in log x."""
    for i in range(len(xs) - 1):
        if (ys[i] - target) * (ys[i + 1] - target) <= 0 and ys[i] != ys[i + 1]:
            lx = math.log(xs[i]) + (target - ys[i]) / (ys[i + 1] - ys[i]) * (math.log(xs[i + 1]) - math.log(xs[i]))
            return math.exp(lx)
    return None

for f in K.FOOT:
    # G1 crossing
    rows = sorted([v for k, v in G1["rows"].items() if v["f"] == f], key=lambda v: v["T"])
    ok = [v for v in rows if v["total_park"] <= 1.0]; bad = [v for v in rows if v["total_park"] > 1.0]
    lo = max(v["T"] for v in ok); hi = min(v["T"] for v in bad)
    TG1 = math.exp(brentq(lambda lt: g1_total(f, math.exp(lt))[0] - 1.0, math.log(lo), math.log(hi), xtol=1e-12))
    tG1, tmp, sp = g1_total(f, TG1)
    # bins: max |z| crossing 1.96 (ascending T*)
    pts = sorted([v for k, v in B["points"].items() if v["f"] == f], key=lambda v: v["T"])
    xs = [v["T"] for v in pts]; ys = [max(abs(z) for z in v["z"]) for v in pts]
    seg = [(x, y) for x, y in zip(xs, ys)]
    TCI = interp_cross(xs, [y for y in ys], 1.96)
    near = min(pts, key=lambda v: abs(math.log(v["T"]) - math.log(TCI))) if TCI else pts[0]
    bind = int(np.argmax([abs(z) for z in near["z"]])) + 1
    # G2: template gamma in band (interpolate the upper and lower crossings)
    gp = sorted([v for k, v in G2["points"].items() if v["f"] == f and v["shape"] == "exp"], key=lambda v: v["T"])
    gx = [v["T"] for v in gp]; gy = [v["mean"] for v in gp]
    blo, bhi = K.BAND[f]
    T_lo = interp_cross(gx, gy, blo); T_hi = interp_cross(gx, gy, bhi)
    car = sorted([v for k, v in G2["points"].items() if v["f"] == f and v["shape"] == "exp+sp"], key=lambda v: v["T"])
    carrier_vals = [round(v["mean"], 6) for v in car]
    # the joint of the three (with the bins all-CI as [TCI, inf))
    lo_j = max([x for x in (TCI, T_lo, 0.0) if x is not None])
    hi_j = min([x for x in (TG1, T_hi, math.inf) if x is not None])
    joint = [lo_j, hi_j] if lo_j <= hi_j else None
    RES["footing"][f] = dict(T_G1_cross=TG1, g1_at_cross=tG1, g1_template_at_cross=tmp, g1_sp_at_cross=sp,
                             g1_bracket=[lo, hi], T_bins_ci_cross=TCI, T_g2_lo=T_lo, T_g2_hi=T_hi,
                             g2_in_band=[min(v["T"] for v in gp if blo <= v["mean"] <= bhi), max(v["T"] for v in gp if blo <= v["mean"] <= bhi)]
                             if any(blo <= v["mean"] <= bhi for v in gp) else None,
                             carrier_gamma=carrier_vals, carrier_floor=all(abs(v - 0.9) < 1e-9 for v in carrier_vals),
                             joint=joint, gap=None if joint else (lo_j / hi_j if hi_j > 0 else None))
    d = RES["footing"][f]
    P(f"\n[{f}]  band {K.BAND[f]}")
    P(f"  G1 <= Park: T* <= {TG1:.5g} s^-2 (bisected; total {tG1:.4f} = template {tmp:.4f} + S' {sp:.4f} x Park; bracket [{lo:.4g}, {hi:.4g}])")
    P(f"  bins all |z| <= 1.96: T* >= {TCI if TCI is None else f'{TCI:.5g}'} (max|z| crosses 1.96; the binding bin is {bind} = {B['bin_mid_kAU'][bind - 1]:.1f} kAU)")
    P(f"  G2 template in band: [{T_lo if T_lo is None else f'{T_lo:.5g}'}, {T_hi if T_hi is None else f'{T_hi:.5g}'}]; in-band grid points {d['g2_in_band']}")
    P(f"  G2 carrier (template + S'): gamma {carrier_vals} -> floor 0.90 everywhere: {d['carrier_floor']}")
    P(f"  JOINT (G1 & G2-template & bins): {joint}" + ("" if joint else f"  EMPTY; the bins need {lo_j:.4g} while G1/G2 allow <= {hi_j:.4g}, a factor {lo_j / hi_j:.3f}"))
K.dump(os.path.join(HERE, "tr_cross.json"), RES)
open(os.path.join(HERE, "tr_cross.out"), "w").write("\n".join(OUT) + "\n")
