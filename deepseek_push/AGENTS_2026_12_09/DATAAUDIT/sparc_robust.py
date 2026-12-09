#!/usr/bin/env python3
"""Robustness probe for the edge-on SPARC grade: different statistic, Upsilon, radius cuts.
Reads the same committed inputs. Writes sparc_robust.out/.json in this folder.
"""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

mlines = open(os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt"), errors="replace").read().splitlines()
master = {}
for ln in mlines:
    t = ln.split()
    if len(t) < 18:
        continue
    try:
        rec = dict(name=t[0], D=float(t[2]), inc=float(t[5]), L36=float(t[7]), Reff=float(t[9]),
                   Rdisk=float(t[11]), MHI=float(t[13]), Vflat=float(t[15]), Q=int(t[17]))
    except (ValueError, IndexError):
        continue
    if rec["inc"] > 0 and rec["Q"] in (1, 2, 3) and rec["L36"] > 0:
        master[rec["name"]] = rec

def rotmod(name):
    p = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod",
                     name + "_rotmod.dat")
    if not os.path.exists(p):
        return None
    arr = []
    for ln in open(p, errors="replace"):
        if ln.startswith("#") or not ln.strip():
            continue
        t = ln.split()
        try:
            arr.append([float(x) for x in t[:6]])
        except ValueError:
            continue
    return np.array(arr) if arr else None

def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)

def resid(rec, a0, ups_d, which):
    a = rotmod(rec["name"])
    if a is None or len(a) < 3:
        return None
    R, V, eV, Vg, Vd, Vb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
    ok = (R > 0.3) & (V > 0) & (eV / np.maximum(V, 1e-9) < 0.25)
    Vbar2 = Vg ** 2 + ups_d * Vd ** 2 + 0.7 * Vb ** 2
    gbar = Vbar2 * 1e6 / (R * 3.0857e19)
    gobs = V ** 2 * 1e6 / (R * 3.0857e19)
    good = ok & (gbar > 0)
    if good.sum() < 2:
        return None
    d = np.log10(gobs[good] / (nu(gbar[good] / a0) * gbar[good]))
    Rg = R[good]
    if which == "last3":
        return float(np.mean(d[-min(3, len(d)):]))
    if which == "last1":
        return float(d[-1])
    if which == "all":
        return float(np.mean(d))
    if which == "outer2kpc":
        m = Rg >= 2.0
        return float(np.mean(d[m])) if m.sum() >= 1 else None
    return None

def boot(x, n=3000, seed=11):
    rng = np.random.default_rng(seed); x = np.asarray(x)
    med = [np.median(rng.choice(x, len(x), replace=True)) for _ in range(n)]
    return float(np.median(x)), float(np.percentile(med, 2.5)), float(np.percentile(med, 97.5))

res = {}
for ups in (0.5, 1.0):
    for which in ("last3", "last1", "all", "outer2kpc"):
        for foot in ("canonical", "alt"):
            a0 = A0[foot]
            vals, flags = [], []
            for nm, rec in master.items():
                d = resid(rec, a0, ups, which)
                if d is None:
                    continue
                Ms = 0.5 * rec["L36"]; Mg = 1.33 * rec["MHI"]
                fg = Mg / (Mg + Ms)
                Vf = rec["Vflat"] if rec["Vflat"] > 30 else float(np.nanmax(rotmod(nm)[:, 1]))
                jb = 2.0 * Vf * max(rec["Rdisk"], 0.1)
                vals.append(d); flags.append((rec["Q"] <= 2, rec["inc"] >= 60, rec["inc"] < 40, fg >= 0.5, jb))
            vals = np.array(vals); Q = np.array([f[0] for f in flags]); E = np.array([f[1] for f in flags])
            F = np.array([f[2] for f in flags]); G = np.array([f[3] for f in flags]); J = np.array([f[4] for f in flags])
            jbc = np.median(J[Q & E & G])
            msk = Q & E & G & (J >= jbc)
            if msk.sum() < 5:
                continue
            m, lo, hi = boot(vals[msk])
            key = f"{ups}|{which}|{foot}"
            res[key] = {"n": int(msk.sum()), "median": m, "lo": lo, "hi": hi}
            P(f"Upsilon_d={ups} stat={which:9s} {foot:9s}: n {msk.sum():3d} median {m:+.3f} [{lo:+.3f}, {hi:+.3f}]")

json.dump(res, open(os.path.join(HERE, "sparc_robust.json"), "w"), indent=1)
open(os.path.join(HERE, "sparc_robust.out"), "w").write("\n".join(OUT) + "\n")
P("wrote sparc_robust.json / .out")
