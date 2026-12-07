#!/usr/bin/env python3
"""CAN1 information only (written after can1_numeric.py printed 1d; changes no word): where family B's 1d shift tail
sits. Same inputs and formulas as can1_numeric.item1d (kappa_f = 3). Adopts nothing.
Run from the repo root: OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN1_candidate_covariant_action/can1_info_1d_tail.py
"""
import os, sys, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import can1_numeric as CN   # noqa: E402

Q8, G, C, KPC, PC, MSUN, LST, ZH = CN.Q8, CN.G, CN.C, CN.KPC, CN.PC, CN.MSUN, CN.LST, CN.ZH
out = []
def P(s=""):
    print(s, flush=True); out.append(s)

rows = []
for q in Q8.load_sparc():
    Rk = np.asarray(q["R"], float); Vo = np.asarray(q["Vobs"], float); ok = (Vo > 0) & (Rk > 0)
    if ok.sum() < 2:
        continue
    Rm = Rk * KPC
    vb2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
    gN = vb2 * 1e6 / Rm; go = (Vo * 1e3) ** 2 / Rm
    zd = 0.196 * max(q["meta"]["Rdisk"], 0.05) ** 0.633 * KPC
    SB = 0.5 * np.asarray(q["SBd"], float) + 0.7 * np.asarray(q["SBb"], float)
    rhos = np.maximum(SB, 0) * MSUN / PC ** 2 / (2 * zd)
    dgf = np.full(len(Rk), np.nan); dgf[np.where(ok)[0]] = np.gradient(go[ok], np.log(Rm[ok])) / Rm[ok]
    for i in np.where(ok & (gN > 0))[0]:
        rows.append((q["name"], Rk[i], gN[i], go[i], Rm[i], dgf[i], rhos[i], q["SBd"][i], q["SBb"][i], zd / PC))
nm = np.array([r[0] for r in rows]); Rk = np.array([r[1] for r in rows])
gN, go, Rm, dg, rhos = (np.array([r[j] for r in rows]) for j in (2, 3, 4, 5, 6))
SBd = np.array([r[7] for r in rows]); SBb = np.array([r[8] for r in rows]); zdpc = np.array([r[9] for r in rows])
T = np.sqrt(dg ** 2 + (go / Rm) ** 2 + (4 * math.pi * G * rhos) ** 2)
z = LST * T / go; f = np.minimum((4 * math.pi / 3) * (math.sqrt(6) / ZH) * LST * G * rhos / go, 1.0)
Sg = CN.S_of(z)
for foot, a0 in CN.FOOT.items():
    y = gN / a0; xl = y / 2 + np.sqrt(y * y / 4 + y)
    def mu_cg(x, Sg=Sg, f=f):
        ms = 1 - Sg / (1 + x)
        return ms * (1 + 3 * f * (1 - ms) / (1 + 2 * ms - f * (1 - ms)))
    lo = np.log(np.maximum(y * 1e-3, 1e-12)); hi = np.log(xl * 10 + 10)
    for _ in range(200):
        mid = 0.5 * (lo + hi); xm = np.exp(mid); big = xm * mu_cg(xm) > y
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    D = np.log10(np.exp(0.5 * (lo + hi)) / xl)
    # split the shift: smooth screen only (f = 0) and holes only (S_gal = 1)
    def solve(Sv, fv):
        lo_ = np.log(np.maximum(y * 1e-3, 1e-12)); hi_ = np.log(xl * 10 + 10)
        for _ in range(200):
            mid = 0.5 * (lo_ + hi_); xm = np.exp(mid); ms = 1 - Sv / (1 + xm)
            mc = ms * (1 + 3 * fv * (1 - ms) / (1 + 2 * ms - fv * (1 - ms)))
            big = xm * mc > y
            hi_ = np.where(big, mid, hi_); lo_ = np.where(big, lo_, mid)
        return np.log10(np.exp(0.5 * (lo_ + hi_)) / xl)
    Ds = solve(Sg, 0 * f); Dh = solve(1 + 0 * Sg, f)
    P(f"{foot}: points {len(D)}; |D| > 0.02: {np.sum(np.abs(D) > 0.02)} ({np.mean(np.abs(D) > 0.02):.3%}); > 0.05: "
      f"{np.sum(np.abs(D) > 0.05)}; > 0.1: {np.sum(np.abs(D) > 0.1)}; galaxies with any |D| > 0.05: "
      f"{len(set(nm[np.abs(D) > 0.05]))}")
    P(f"   smooth screen alone: median {np.median(Ds):+.4f} p05 {np.quantile(Ds, .05):+.4f} min {np.min(Ds):+.4f}; "
      f"holes alone: median {np.median(Dh):+.4f} p05 {np.quantile(Dh, .05):+.4f} min {np.min(Dh):+.4f}")
    gm = {}
    for n_ in set(nm):
        s_ = nm == n_
        gm[n_] = float(np.median(D[s_]))
    worst = sorted(gm.items(), key=lambda kv: kv[1])[:8]
    P(f"   galaxies by median D (most negative 8): " + "; ".join(f"{k} {v:+.3f}" for k, v in worst))
    P(f"   galaxies with median D <= -0.02: {sum(1 for v in gm.values() if v <= -0.02)} of {len(gm)}")
    idx = np.argsort(D)[:6]
    for i in idx:
        P(f"   {nm[i]} R {Rk[i]:.2f} kpc: D {D[i]:+.3f} (smooth {Ds[i]:+.3f}, holes {Dh[i]:+.3f}); g_obs/a0 {go[i] / a0:.2f}; "
          f"f {f[i]:.3f}; z {z[i]:.2f}; SBd {SBd[i]:.1f} SBb {SBb[i]:.1f} Lsun/pc^2; z_d {zdpc[i]:.0f} pc")
open(os.path.join(HERE, "can1_info_1d_tail.out"), "w").write("\n".join(out) + "\n")
