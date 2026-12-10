#!/usr/bin/env python3
"""XKP1 step 2, POST HOC beside the frozen BTFR estimator (DEPARTURES.md D2): form B's own nu fitted to SPARC's radial
acceleration relation. Form B's nu (DRV1 S4, proved from the action in spherical symmetry): nu(y) = 1/2 + sqrt(1/4 + 1/y).
Points: SPARC rotmod files, Q <= 2, inclination >= 30 deg, V_obs > 0. g_obs = V_obs^2/R; g_bar = (U_d V_d|V_d| + U_b V_b|V_b|
+ V_g|V_g|)/R, U_d = 0.5, U_b = 0.7. Fit log a0 by least squares in log g_obs with per-point error 2 e_V/(V ln10) and a
fitted intrinsic scatter; statistical error by a 300-draw galaxy bootstrap (seed 20261210). Systematics: U_d 0.4 / 0.6 (U_b
scaled alike), distance +-5 % (g_obs scales 1/D, g_bar does not). X_pred = (c H0/a0)^2/(2 pi), Planck and SH0ES apart.
kappa = 1/2 and 5.41 FITTED; adopts nothing."""
import os, sys, json, math
import numpy as np
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
D = os.path.join(REPO, "real_research/data/sparc_data"); KPC = 3.0856775814913673e19; MPC = KPC * 1e3; c = 2.99792458e8
XPL, sXPL = 0.1200 / 0.02237, 0.05
meta = {}
for ln in open(os.path.join(REPO, "real_research/data/SPARC_Lelli2016c.mrt")):
    w = ln.split()
    if len(w) >= 18:
        try: meta[w[0]] = dict(inc=float(w[5]), Q=int(w[17]))
        except ValueError: pass
gal = []
for f in sorted(os.listdir(D)):
    if not f.endswith("_rotmod.dat"): continue
    n = f[:-11]; m = meta.get(n)
    if m is None or m["Q"] > 2 or m["inc"] < 30: continue
    a = np.loadtxt(os.path.join(D, f), comments="#", ndmin=2)
    a = a[(a[:, 0] > 0) & (a[:, 1] > 0)]
    if len(a): gal.append((n, a))
def pts(ud=0.5, dsc=1.0, idx=None):
    G_ = gal if idx is None else [gal[i] for i in idx]; go, gb, e = [], [], []
    for n, a in G_:
        R = a[:, 0] * KPC; V, eV, Vg, Vd, Vb = (a[:, i] * 1e3 for i in (1, 2, 3, 4, 5))
        gbar = (ud * Vd * np.abs(Vd) + 1.4 * ud * Vb * np.abs(Vb) + Vg * np.abs(Vg)) / R
        ok = gbar > 0; go.append((V ** 2 / R / dsc)[ok]); gb.append(gbar[ok]); e.append((2 * eV / V / math.log(10))[ok])
    return np.concatenate(go), np.concatenate(gb), np.concatenate(e)
def nu(y): return 0.5 + np.sqrt(0.25 + 1 / y)
def fit(go, gb, e):
    lg = np.log10(go)
    def res(la, si): r = lg - np.log10(nu(gb / 10 ** la) * gb); return np.sum(r ** 2 / (e ** 2 + si ** 2) + np.log(e ** 2 + si ** 2))
    best = None
    for si in np.linspace(0.02, 0.2, 37):
        o = minimize_scalar(lambda la: res(la, si), bounds=(-10.5, -9.3), method="bounded")
        if best is None or o.fun < best[0]: best = (o.fun, o.x, si)
    return best[1], best[2]
la0, sint = fit(*pts()); a0 = 10 ** la0
rng = np.random.default_rng(20261210); bs = [fit(*pts(idx=rng.integers(0, len(gal), len(gal))))[0] for _ in range(300)]
se = float(np.std(bs))
sysl = {lab: fit(*pts(**kw))[0] - la0 for lab, kw in (("ud0.4", dict(ud=0.4)), ("ud0.6", dict(ud=0.6)), ("D+5%", dict(dsc=1.05)), ("D-5%", dict(dsc=0.95)))}
sysd = math.hypot((sysl["ud0.6"] - sysl["ud0.4"]) / 2, (sysl["D+5%"] - sysl["D-5%"]) / 2)
L = [f"XKP1 RAR (post hoc, D2): {len(gal)} galaxies, form B nu; log a0 = {la0:.4f} +- {se:.4f} (bootstrap), intrinsic {sint:.3f} dex -> a0 = {a0:.4e}"]
L += [f"  sys {k}: {v:+.4f} dex" for k, v in sysl.items()] + [f"  systematic total {sysd:.4f} dex"]
out = dict(N_gal=len(gal), loga0=la0, se=se, sint=sint, a0=a0, sys=sysl, sys_dex=sysd, rows={})
for lab, h0, sh in (("Planck", 67.4, 0.5), ("SH0ES", 73.04, 1.04)):
    X = (c * h0 * 1e3 / MPC / a0) ** 2 / (2 * math.pi); rel = math.sqrt((2 * se * math.log(10)) ** 2 + (2 * sysd * math.log(10)) ** 2 + (2 * sh / h0) ** 2)
    z = (X - XPL) / math.hypot(X * rel, sXPL); word = "CONSISTENT" if abs(z) <= 2 else "INCONSISTENT"
    out["rows"][lab] = dict(X_pred=X, sigma=X * rel, z=z, word=word, X_own_canonical=X * 0.685)
    L.append(f"  {lab:6s} H0 {h0}: X_pred = {X:.3f} +- {X * rel:.3f} ({100 * rel:.1f} %), vs Planck {z:+.2f} sigma -> {word}; H-own canonical (x Omega_L) {X * 0.685:.3f}")
print("\n".join(L)); out["log"] = L
json.dump(out, open(os.path.join(HERE, "xkp1_rar.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "xkp1_rar.out"), "w").write("\n".join(L) + "\nexit 0\n")
