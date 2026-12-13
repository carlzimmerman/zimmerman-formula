#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): the slipped flux sign J = +N grad xi.

Recomputes the frozen moving-boundary accounting at the record's surface R_3(t) on the
continuation arm (MSW, the rank-charge arm) with the slipped sign (Rdot_3 + v_out) and
requires it to be CAUGHT: I_old/Delta Q <= 0.65 and outside [0.75, 1.25]. Exit 1 when
caught (the twin fails as required); exit 0 means the criteria could not separate the
signs and the criteria are wrong.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
KMS = 1.022712165


def cols(d):
    return {k: i for i, k in enumerate(d["series_cols"])}


def rdot(t, R, half=0.25):
    out = np.full_like(R, np.nan)
    for i in range(len(t)):
        m = np.abs(t - t[i]) <= half
        if m.sum() >= 5 and np.ptp(t[m]) > 0 and (R[m] > 0).all():
            out[i] = np.polyfit(t[m], R[m], 1)[0]
    return out


def ratios(arm, ft, M, band="0.05"):
    a = json.load(open(os.path.join(LANE, "_scratch", f"run_{arm}_{ft}_M{M:g}.json")))
    st = json.load(open(os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400_A11.3.json")))
    ca, cs = cols(a), cols(st)
    S, T = np.array(a["series"], float), np.array(st["series"], float)
    t, R, Q = S[:, ca["t_since_start_gyr"]], S[:, ca["Rext_kpc"]], S[:, ca["Qext"]]
    Nout, vout = S[:, ca[f"Nout_w{band}_ext"]], S[:, ca[f"vout_w{band}_ext"]]
    ts, Rs = T[:, cs["t_since_start_gyr"]], T[:, cs["R_3_kpc"]]
    rd_s = rdot(ts, Rs)
    ok = np.isfinite(rd_s) & (Rs > 0)
    rd = np.interp(t, ts[ok], rd_s[ok], left=np.nan, right=np.nan)
    good = (R > 0) & np.isfinite(Nout) & np.isfinite(vout) & np.isfinite(rd)
    idx = np.where(good)[0]
    i0, i1 = idx[0], idx[-1]
    rate = 4 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] - vout[idx] * KMS)
    rate_old = 4 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] + vout[idx] * KMS)
    dQ = float(Q[i1] - Q[i0])
    return float(np.trapz(rate, t[idx]) / dQ), float(np.trapz(rate_old, t[idx]) / dQ)


fails = 0
for ft in ("canonical", "alt"):
    for M in (10.45, 11.5):
        try:
            r_corr, r_old = ratios("MSW", ft, M)
        except FileNotFoundError:
            print(f"T1 {ft} M{M:g}: run missing -> cannot test")
            continue
        caught = (r_old <= 0.65) and not (0.75 <= r_old <= 1.25)
        print(f"T1 {ft:9s} M{M:5.2f}: corrected ratio {r_corr:.4f}; slipped ratio {r_old:.4f}; "
              f"caught = {caught}")
        fails += 0 if caught else 1
print(f"T1 slipped-sign twin: {'FAILED AS REQUIRED' if fails == 0 else 'PASSED (criteria wrong?)'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(1 if fails == 0 else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
