#!/usr/bin/env python3
"""MFG1: the formula's few settings from the live runs, before any distance of a real cluster is read.
  python3 -B mfg_fit.py [L|H|S] [flat] [fixed]      fixed: the settings of mfg_calibration.json, nothing fitted (K1). flat: SSC1's galaxy (Sersic 0.61) instead of the dwarfs with Sersic 0.8 and 1.0
World L has four settings (C, and below the radius a Re (m/M)^p the friction times e), H one (C), S one plus L's settling. Measure: ln of the smoothed radius in units of Re, never below 0.05 Re (the runs'
blurring), at 33 times of each run. Prints the best settings, the runs beside them and K1's number: time to half the start radius, formula over run. kappa = 1/2 FITTED. Adopts nothing."""
import copy, glob, itertools, json, os, sys
import numpy as np, torch
from mfg_model import fast, HERE, sf, r as RR
import mfg_pool as mp
os.environ.setdefault("SSC1_CACHE", os.environ.get("MFG_CACHE", "/tmp")); W = [a for a in sys.argv[1:] if a in ("L", "H", "S")] or ["L", "H", "S"]; flat = "flat" in sys.argv; FIX = json.load(open(os.path.join(HERE, "mfg_calibration.json"))) if "fixed" in sys.argv else None
def runs(w):
    fs = glob.glob(os.path.join(HERE, "runs", "*.json")) + (glob.glob(os.path.join(HERE, "..", "SSC1_sinking_star_clusters", "runs", "*.json")) if flat else []); out = []
    for f in sorted(fs):
        q = json.load(open(f)); L = np.array(q["log"])
        if q["world"] != w or q["mc"] == 1 or "masses" in q or L[-1, 0] < 2 or (q.get("ns", 0.61) < 0.7) != flat: continue
        ms, Re, ns = q.get("ms", 1.2e8), q.get("re", 1.9), q.get("ns", 0.61); F = fast(w, q["foot"], ms, Re, ns, 1.0, 0.0, bsoft=0.7 * 2 * q["half"] / q["n"]); F.build(); t = np.linspace(0, L[-1, 0], 33); wd = L[-1, 0] / 50
        out.append(dict(q=q, F=F, ms=ms, Re=Re, ns=ns, t=t, w=wd, R=np.array([L[abs(L[:, 0] - x) <= wd, 3].mean() / Re for x in t]), T=L[-1, 0], name=os.path.basename(f)[:-5]))
    return out
def track(u, c):
    F = copy.copy(u["F"]); F.C = c["C"]; q = u["q"]
    if "a" in c: mp.creep(F, c, u["ms"], u["Re"])
    vc = np.sqrt(np.interp(q["r0"], RR, F.g * RR)); _, _, o = sf.run_c(F, np.array([[[q["r0"], 0, 0.0]]]), np.array([[[0, vc * np.sqrt(1 - q["ecc"]), 0.0]]]), np.array([[q["mc"]]]), u["T"], dt=0.001, pair=False, keep=10); t = (np.arange(len(o)) * 10 + 1) * 0.001 * sf.GY; d = np.linalg.norm(o[:, 0, 0, :3], axis=1) / u["Re"]
    return np.array([d[abs(t - x) <= u["w"]].mean() for x in u["t"]])
def thalf(t, R):
    k = int(np.argmax(R < R[0] / 2)); return t[k - 1] + (t[k] - t[k - 1]) * (R[k - 1] - R[0] / 2) / (R[k - 1] - R[k]) if (R < R[0] / 2).any() else np.nan
cost = lambda U, c: float(np.mean([np.mean((np.log(np.maximum(track(u, c), 0.05)) - np.log(np.maximum(u["R"], 0.05))) ** 2) for u in U]))
for w in W:
    U = runs(w); print(f"== {w}: {len(U)} runs, {'the flat galaxy of SSC1 (Sersic 0.61)' if flat else 'dwarfs with Sersic 0.8 and 1.0'}")
    if not U: continue
    if FIX: best = {k: v for k, v in dict(FIX[w], **(FIX["L_shape"]["n0.6"] if w in "LS" and flat else {})).items() if k != "note"}
    elif w == "S":                                                                            # L's settling near the middle (a, p, e), own factor C
        k = {x: json.load(open(os.path.join(HERE, "mfg_calibration.json")))["L"][x] for x in "ape"}; k["a"] = 1.2 if flat else k["a"]; best = min([dict(k, C=C) for C in np.arange(0.9, 1.9, 0.05)] + [dict(C=C) for C in np.arange(0.9, 1.9, 0.05)], key=lambda c: cost(U, c))
    elif w == "L":
        G = [dict(C=C, a=a, p=p, e=e) for C in (0.6, 0.68, 0.76, 0.85) for a in (0.3, 0.5, 0.8, 1.2) for p in (0.1, 0.2, 0.33) for e in (0.05, 0.12, 0.25, 0.4)]; best = min(G, key=lambda c: cost(U, c)); step = dict(C=1.06, a=1.25, p=1.25, e=1.4)
        for _ in range(3):
            for k in step:
                for f in (1 / step[k], step[k]): c = dict(best, **{k: best[k] * f}); best = c if cost(U, c) < cost(U, best) else best
            step = {k: v ** 0.6 for k, v in step.items()}
    else: best = min([dict(C=C) for C in np.arange(0.7, 1.5, 0.04)], key=lambda c: cost(U, c))
    print("best", {k: round(float(v), 3) for k, v in best.items()}, "rms ln %.3f" % cost(U, best) ** 0.5)
    for u in U: m = track(u, best); print(f"  {u['name']}: half time run {thalf(u['t'], u['R']):.2f}, formula {thalf(u['t'], m):.2f}, ratio {thalf(u['t'], m) / thalf(u['t'], u['R']):.2f}\n    run     {np.round(u['R'][::3], 2)}\n    formula {np.round(m[::3], 2)}")
