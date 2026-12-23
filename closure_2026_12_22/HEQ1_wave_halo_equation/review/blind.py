#!/usr/bin/env python3
"""Reviewer's own numbers for HEQ1, law switched off: g = g_ordinary + g_cold. Written from FROZEN_CRITERIA.md and ADDENDUM_A1.md only.
Uses the record's SPARC loader and the counted halo mass table; nothing of the lane is imported. Writes nothing. Footings never pooled."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize_scalar
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
src = os.path.join(REPO, "closure_2026_12_10", "DCS1_decoupled_cold_sector", "dcs1_gal.py"); s = open(src).read()
N = {"__file__": src, "__name__": "load"}; exec(compile(s[:s.index("def pooled")], src, "exec"), N)
GALS, UPS = N["GALS"], N["UPS"]
T = json.load(open(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT33_wanted_share", "nwt33_count.json")))
G, MS, KPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e19
rc = 3 * (70e3 / (1e3 * KPC)) ** 2 / (8 * math.pi * G)                      # kg/m^3
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
mu = lambda x: np.log(1 + x) - x / (1 + x)
def cold(Rm, Mb):                                                          # kg inside Rm, bare
    M = 10 ** np.interp(np.log10(Mb), T["gal_lgMb"], T["gal_lgM200"]); c = 5.71 * (M / (2e12 / 0.7)) ** -0.084
    R2 = (3 * M * MS / (800 * math.pi * rc)) ** (1 / 3); return 5.41 / 6.41 * M * MS * mu(np.minimum(Rm, R2) * c / R2) / mu(c)
def tight(b, c): return c * (0.45 + 0.38 * (np.maximum(5.41 * b / c, 0) + 1.16) ** 0.53)
def pulls(q, mode):
    Mb = (UPS * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9; Rm = np.asarray(q["Rm"])[:, None]
    b = np.maximum(q["GB"], 0); c = G * cold(Rm, Mb[None, :]) / Rm ** 2
    return b, (c if mode == "bare" else tight(b, c)), Mb
k5 = int(np.argmin(abs(UPS - 0.5))); print("galaxies", len(GALS), "star scale grid", UPS.min(), UPS.max(), len(UPS), "0.5 ->", UPS[k5])
for mode in ("bare", "tight"):
    A = B = 0.0
    for q in GALS:
        b, c, _ = pulls(q, mode); ok = q["OK"]; W = np.where(ok, q["W"][:, None], 0.0)
        with np.errstate(all="ignore"): r = np.where(ok, np.log10(q["GO"][:, None] / (b + c)), 0.0)
        sw = W.sum(0); chi = (W * r * r).sum(0); k = int(np.argmin(np.where(sw > 0, chi / np.maximum(sw, 1e-300), 1e9))); A += chi[k]; B += sw[k]
    print(f"1. SPARC rms {mode}: {math.sqrt(A / B):.4f} dex (line 0.0660)")
def fit(gb, g, w):
    law = lambda la: np.log10(gb / 2 + np.sqrt(gb * gb / 4 + 10 ** la * gb)); f = lambda la: np.sum(w * (np.log10(g) - law(la)) ** 2) / w.sum()
    r = minimize_scalar(f, bounds=(-11.5, -8.5), method="bounded", options=dict(xatol=1e-7)); return 10 ** r.x, math.sqrt(r.fun)
for mode in ("bare", "tight", "measured"):
    gb, g, w, lm = [], [], [], []
    for q in GALS:
        b, c, Mb = pulls(q, "bare" if mode == "measured" else mode); ok = q["OK"][:, k5] & (b[:, k5] > 0); gb += list(b[ok, k5]); w += list(np.asarray(q["W"])[ok]); lm += [math.log10(Mb[k5])] * int(ok.sum())
        g += list(np.asarray(q["GO"])[ok] if mode == "measured" else (b + c)[ok, k5])
    gb, g, w, lm = map(np.array, (gb, g, w, lm)); print(f"2. {mode}: points {len(g)}")
    for nm, sel in (("all", lm > 0), ("< 9.5", lm < 9.5), ("9.5-10.5", (lm >= 9.5) & (lm < 10.5)), ("> 10.5", lm >= 10.5)):
        a, sp = fit(gb[sel], g[sel], w[sel]); print(f"   {nm:9s} a_e {a:.3e} spread {sp:.4f}; lg(a_e/a0) " + " / ".join(f"{math.log10(a / A0[f]):+.3f}" for f in A0))
for Mb in (6e10, 7e10):
    for R in (8.2, 20.0):
        Rm = R * KPC; y = R / 2 / 2.5
        from scipy.special import i0, i1, k0, k1
        Ms, Mbul, Mg = 0.65 * Mb, 0.15 * Mb, 0.20 * Mb                     # disc 2.5 kpc, bulge as a point, gas disc 7 kpc
        v2 = lambda M, h: 2 * G * M * MS / (h * KPC) * (R / 2 / h) ** 2 * (i0(R / 2 / h) * k0(R / 2 / h) - i1(R / 2 / h) * k1(R / 2 / h))
        b = (v2(Ms, 2.5) + v2(Mg, 7.0) + G * Mbul * MS / Rm) / Rm; c = float(G * cold(Rm, Mb) / Rm ** 2)
        print(f"3. Milky Way Mb {Mb:.0e} R {R}: V bare {math.sqrt((b + c) * Rm) / 1e3:.0f}, tight {math.sqrt((b + float(tight(b, c))) * Rm) / 1e3:.0f} km/s")
hb, cc, eV = 1.054571817e-34, 299792458.0, 1.602176634e-19; m = 2e-20 * eV / cc ** 2
for f, a in A0.items():
    Gr = (a / (0.5 * cc)) ** 2; g = math.sqrt(hb / m) * Gr ** 0.75; print(f"4. {f}: own pull {g:.3e} m/s^2, over a0 {g / a:.2e}; m for a0 {2e-20 * (g / a) ** 2:.2e} eV; G rho_DE {Gr:.3e}")
