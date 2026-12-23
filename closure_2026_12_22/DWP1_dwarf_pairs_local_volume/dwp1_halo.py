#!/usr/bin/env python3
"""DWP1: form B's cold mass around a dwarf (rule 6, RGD1's reading B6) with XJ1's own code, tabulated. Theory only. Writes dwp1_halo.json."""
import os, sys, io, json, math, contextlib; import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.dont_write_bytecode = True
XJD = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface"); src = open(os.path.join(XJD, "xj1_lens3.py")).read()
NS = {"__file__": os.path.join(XJD, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}; sys.argv = sys.argv[:1]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index("# ---------------- JNT2's boundary (main mode), copied")], "xj1", "exec"), NS)
KPC = 3.0856775814913673e19; G = 4.30091727e-6; A0 = {f: a * KPC / 1e6 for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}
r = np.geomspace(0.1, 4000, 260); LM = np.arange(4.5, 10.26, 0.25); OUT = dict(r=r.tolist(), lmb=LM.tolist(), m={}, R3={})
def cold(f, lmb):
    X, xs, xta, xf, rM = NS["halo"](f, lmb, 0.0); R3 = float(NS["surf_kpc"](f, 0.0, lmb, 7)); k = rM / KPC; b = 10 ** lmb; nf = NS["m_nfw"]
    CR = lambda q: X * nf(np.minimum(q / k, xta) / xs) / float(nf(xta / xs)); ml = lambda q: (np.sqrt((G * b / q ** 2) ** 2 / 4 + G * b / q ** 2 * A0[f]) - G * b / q ** 2 / 2) * q * q / (G * b)
    m3 = float(ml(R3)); c3 = float(CR(np.array(R3))); t = max(0.0, (X - min(m3, X)) / (X - c3)); return np.where(r <= R3, ml(r), m3 + t * (CR(r) - c3)), R3, X, t, m3
for f in A0:
    c = cold(f, math.log10(6.681e10)); print(f"[{f}] Milky Way R_3 {c[1]:.1f} kpc (99.5 expected)")
    if abs(c[1] - 99.5) > 1: sys.exit("check (d) FAILS")
    M = []; OUT["R3"][f] = []
    for l in LM:
        m, R3, X, t, m3 = cold(f, l); M.append(m.tolist()); OUT["R3"][f].append(R3)
        if abs(l * 2 - round(l * 2)) < 1e-6: print(f"[{f}] log b {l:.2f}: R_3 {R3:6.1f} kpc, cold mass there {m3:6.1f} b, whole share X {X:7.1f} b, added beyond: t {t:.2f}; total at 300 kpc {math.log10(10 ** l * (1 + np.interp(300, r, m))):.2f}")
    OUT["m"][f] = M
json.dump(OUT, open(os.path.join(HERE, "dwp1_halo.json"), "w"))
