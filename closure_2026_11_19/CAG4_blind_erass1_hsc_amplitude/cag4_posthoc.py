#!/usr/bin/env python3
"""CAG4 post-result diagnostics (NOT frozen; they change no word). Writes cag4_posthoc.out.
    python3 -I cag4_posthoc.py
D1: catalogue gas fractions (MGAS500 / M500^WL, MGAS500 / M500_cat) per z bin.
D2: form B (ZN4, f* 0.034, canonical, h 0.672 map) with the gas replaced by f_gas x M500^WL, f_gas 0.100 / 0.120 / 0.145 (OCS1's hydrostatic bracket),
    R500 from M500^WL; same bands and statistic as the frozen grade.
D3: K2's green leg with c200 free (the quoted c200 = 1.16 is a posterior summary, not necessarily the drawn curve's value)."""
import os, sys, json, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = [sys.argv[0]]; sys.path.insert(0, HERE)
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): import cag4_grade as G
M = G.M; L = []
def P(s): print(s, flush=True); L.append(s)
for b in G.BINS:
    mem = [c for c in G.CL if c["bin"] == b and c["name"] not in G.IMPUTED]
    f1 = np.median([c["mg"] / (c["M500WL"] * 1e14) for c in mem]); f2 = np.median([c["mg"] / c["m500cat"] for c in mem])
    P(f"D1 {b}: median MGAS500/M500_WL {f1:.3f}, MGAS500/M500_cat {f2:.3f}, median M500_WL {np.median([c['M500WL'] for c in mem]):.2f}e14, M500_cat {np.median([c['m500cat'] for c in mem]) / 1e14:.2f}e14 (n {len(mem)})")
def r500(m5, z): rhoc = 2.775e11 * 0.7 ** 2 * (0.3 * (1 + z) ** 3 + 0.7); return (3 * m5 / (4 * math.pi * 500 * rhoc)) ** (1 / 3)
for fg in (0.100, 0.120, 0.145):
    per = {}
    for b in G.BINS:
        R, d, s = G.DATA[b]; mem = [c for c in G.CL if c["bin"] == b]; w = np.array([G.W[c["name"]][1] for c in mem])
        p = sum(wi * M.formb_h70(R, c["z"], fg * c["M500WL"] * 1e14, r500(c["M500WL"] * 1e14, c["z"]), 0.034, "ZN4", "canonical") for wi, c in zip(w, mem)) / w.sum()
        i = G.band(b, p, *G.BANDS["IN"]); o = G.band(b, p, *G.BANDS["OUT"]); per[b] = (i, o)
    comb = []
    for k in (0, 1):
        ww = np.array([1 / per[b][k]["sL"] ** 2 for b in G.BINS]); comb.append((float((ww * np.array([per[b][k]["L"] for b in G.BINS])).sum() / ww.sum()), float(1 / math.sqrt(ww.sum()))))
    P(f"D2 f_gas {fg:.3f} x M500_WL: L_IN {comb[0][0]:+.3f} +- {comb[0][1]:.3f}, L_OUT {comb[1][0]:+.3f} +- {comb[1][1]:.3f}, A {comb[1][0] - comb[0][0]:+.3f}")
from scipy.optimize import least_squares
r, y = np.array(json.load(open(os.path.join(HERE, "extract.json")))["fig12"]["curves"]["green_single_NFW"]).T; m = (r >= 0.1) & (r <= 3); r, y = r[m], y[m]
s = least_squares(lambda p: np.log10(M.nfw_ds(r, 10 ** p[0], 10 ** p[1], 0.19)) - np.log10(y), [14, 0.1])
P(f"D3 green curve, c free: M200 {10 ** s.x[0]:.3e}, c200 {10 ** s.x[1]:.3f}, max res {np.max(np.abs(s.fun)):.4f} dex (with c fixed 1.16: 0.0230 at r = 0.1 Mpc)")
open(os.path.join(HERE, "cag4_posthoc.out"), "w").write("\n".join(L) + "\n")
