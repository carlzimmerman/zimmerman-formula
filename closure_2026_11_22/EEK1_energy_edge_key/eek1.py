#!/usr/bin/env python3
"""EEK1 grade (FROZEN_CRITERIA.md)."""
import json, math, os, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface", "shells")
G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
B = 0.3
def Mb(x): return x**3 / (x * x + B * B) ** 1.5
def Ql(x):
    y = Mb(x) / x**2; return x * x * (-y + math.sqrt(y * y + 4 * y)) / 2
def xe(xt):
    lo, hi = 0.3, xt
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if m * (1 + Ql(m)) < xt: lo = m
        else: hi = m
    return 0.5 * (lo + hi)
def rM(lM, fo): return math.sqrt(G * 10**lM * MSUN / A0[fo]) / KPC
L = []
def P(s): print(s); L.append(s)
P(f"EEK1 (criteria sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]})")
out = {}
for fo in ("canonical", "alt"):
    masses = sorted(float(os.path.basename(p).split("_M")[1][:-5]) for p in glob.glob(os.path.join(XJ, f"xj1_shells_{fo}_M*.json")))
    F = {}; Fg = {}
    for lM in masses:
        s = np.array(json.load(open(os.path.join(XJ, f"xj1_shells_{fo}_M{lM:g}.json")))["series"])
        z = s[:, 1]; Rf = s[:, 2]; Rt = s[:, 3]; o = np.argsort(z); z, Rf, Rt = z[o], Rf[o], Rt[o]
        def f_at(zz, grow=False):
            rf = np.interp(zz, z, Rf); rt = np.interp(zz, z, Rt)
            if rf <= 0 or rt <= 0: return float("nan")
            r_m = rM(lM - (math.log10(1 + zz) if grow else 0.0), fo)
            return xe(rt / r_m) * r_m / rf
        F[lM] = {zz: f_at(zz) for zz in (0.0, 0.3, 1.0, 2.2, 2.29, 2.5, 2.8)}; Fg[lM] = {zz: f_at(zz, True) for zz in (0.3, 2.2, 2.5, 2.8)}
    h7v = max(F[10.0][zz] for zz in (2.2, 2.5, 2.8)) if 10.0 in F else float("nan")
    h7s = max(F[m][zz] for m in F if 8 <= m <= 11 for zz in (2.2, 2.5, 2.8))
    h8v = min(F[m][2.29] for m in F if 8 <= m <= 12)
    h9v = min(F[m][0.3] for m in F if 10.7 <= m <= 11.0)
    lines = {"canonical": (0.722, 1.004), "alt": (0.725, 1.050)}[fo]
    rows = {"H7": h7v <= lines[0], "H8rc": h8v >= 0.391, "H9": h9v >= lines[1]}
    fails = [k for k, v in rows.items() if not v]
    word = "MEETS H7/H8rc/H9" if not fails else "FAILS AT " + "/".join(fails)
    P(f"[{fo}] H7 max f(z 2.2-2.8, log M_b 10) {h7v:.3f} (strict 8-11: {h7s:.3f}) vs <= {lines[0]}; H8rc min f(z 2.29) {h8v:.3f} vs >= 0.391; "
      f"H9 min f(z 0.3, 10.7-10.9) {h9v:.3f} vs >= {lines[1]} -> {word}; tilt at log M_b 10: {F[10.0][0.3] / h7v:.2f}")
    for m in masses:
        P(f"   log M_b {m:5.2f}: f " + " ".join(f"z{zz}:{F[m][zz]:.2f}" for zz in (2.8, 2.5, 2.2, 1.0, 0.3, 0.0))
          + f" | growing-M_b variant z2.5 {Fg[m][2.5]:.2f} z0.3 {Fg[m][0.3]:.2f}")
    out[fo] = dict(word=word, H7=h7v, H7_strict=h7s, H8rc=h8v, H9=h9v, f=F, f_grow=Fg)
open(os.path.join(HERE, "eek1.out"), "w").write("\n".join(L) + "\n"); json.dump(out, open(os.path.join(HERE, "eek1.json"), "w"), indent=1, default=str)
