#!/usr/bin/env python3
"""Reviewer, G10a with own code: SPARC files read directly, own scatter. Conventions as in NWT28's grader: stars at 3.6 um with M/L U from 0.30 to 1.20 (step 0.01), bulge 1.4 U,
gas with its sign, weight (V/eV)^2 with eV and V at least 1 km/s, one U per galaxy at its least weighted square, pooled rms of log10 g_obs - log10 g_model over all points; line 0.0660 dex.
  nice -n 10 python3 -B rv_g10a.py      -> rv_g10a.out"""
import math, os
import numpy as np
import rv_cand as Q
D = os.path.join(Q.REPO, "real_research", "data"); U = np.arange(30, 121) / 100.0; OUT = []


def P(s): print(s, flush=True); OUT.append(s)


tab = {}
for line in open(os.path.join(D, "SPARC_Lelli2016c.mrt")):
    t = line.split()
    if len(t) == 19:
        try: tab[t[0]] = (float(t[7]), float(t[13]))                                # L[3.6] and M_HI, 1e9
        except ValueError: pass
gal = []
for fn in sorted(os.listdir(os.path.join(D, "sparc_data"))):
    if not fn.endswith("_rotmod.dat"): continue
    a = np.genfromtxt(os.path.join(D, "sparc_data", fn), comments="#")
    if a.ndim != 2: continue
    nm = fn[:-11]; L, H = tab[nm]; R, V, e, vg, vd, vb = a[:, :6].T; v2 = np.sign(vg)[:, None] * vg[:, None] ** 2 + U * vd[:, None] ** 2 + 1.4 * U * vb[:, None] ** 2
    gN = v2 * 1e6 / (R[:, None] * Q.KPC); go = (V * 1e3) ** 2 / (R * Q.KPC); w = (np.maximum(V, 1) / np.maximum(e, 1)) ** 2
    gal.append((nm, R, gN, go, w, (gN > 0) & (V > 0)[:, None], (U * L + 1.33 * H) * 1e9))


def scatter(foot, q, sel=None, shift=0.0):
    a0 = Q.A0[foot]; S = W = 0.0; per = []; us = []
    for nm, R, gN, go, w, ok, Mb in gal:
        if sel is not None and not sel(math.log10(Mb[20])): continue
        g = np.where(ok, gN, 1.0); gt = 0.5 * g + np.sqrt(0.25 * g * g + a0 * g) + Q.G * Q.M_cold(R[:, None], Mb[None, :], 0.0, foot, q) * Q.MSUN / (R[:, None] * Q.KPC) ** 2
        r = np.where(ok, np.log10(np.where(ok, go[:, None], 1.0)) - np.log10(gt) + shift, 0.0); ww = np.where(ok, w[:, None], 0.0); s2, sw = (ww * r * r).sum(0), ww.sum(0); k = int(np.argmin(s2 / np.maximum(sw, 1e-300))); S += s2[k]; W += sw[k]; us.append(U[k]); per.append((nm, s2[k], sw[k], (ww[:, k] * r[:, k]).sum()))
    return math.sqrt(S / W), np.median(us), per


P(f"SPARC galaxies {len(gal)}, points {sum(len(g[1]) for g in gal)}; line 0.0660 dex")
base = {}
for name, (foot, q) in Q.CURVES.items():
    x, um, per = scatter(foot, q); base[name] = per; mean = sum(p[3] for p in per) / sum(p[2] for p in per)
    parts = [scatter(foot, q, lambda l, a=a, b=b: a <= l < b)[0] for a, b in ((0, 9.5), (9.5, 10.25), (10.25, 10.9), (10.9, 20))]
    P(f"{name:8s} [{foot:9s}] rms {x:.5f} {'PASS' if x <= 0.0660 else 'FAIL'}  median U {um:.2f} mean residual {mean:+.4f} | by lg M_b <9.5, 9.5-10.25, 10.25-10.9, >10.9: " + " ".join(f"{v:.4f}" for v in parts))
open(os.path.join(Q.HERE, "rv_g10a.out"), "w").write("\n".join(OUT) + "\n")
