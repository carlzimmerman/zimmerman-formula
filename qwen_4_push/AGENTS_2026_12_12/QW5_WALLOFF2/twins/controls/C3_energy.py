#!/usr/bin/env python3
"""QW5_WALLOFF2 / twins/controls/C3_energy.py — control C3: F1d's exact first integral.

Integrates three shells per footing through a full-force turn with RK4 in the
frozen-coefficient potential `Phi` of FROZEN_CRITERIA F1b (so the potential is
exact and the only error is the integrator's), and measures `|dE|/|E|` with
`E = v^2/2 + Phi(x)`.  Threshold: `<= 1e-10`.

Each shell is released from rest at `x_0 = 1.2 x_min`, where `x_min` is the
force-balance radius (`F_full(x_min) = 0`, found by an independent Brent solve);
the inner turning point is then a smooth turn just below `x_min`, not the thin
`r_Q` boundary layer.

    python3 -B twins/controls/C3_energy.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6
A0C = 9.3603e-11 * 3.0857e19 / 1e6      # canonical (km/s)^2/kpc
A0A = 1.1312e-10 * 3.0857e19 / 1e6      # alt
EPS = 1.0
KBG = -0.1
TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
import qw5_wa2_engine as EN  # noqa: E402


def one(a0, mb, m, qc):
    rQ = math.sqrt(G * m / a0)

    def F(x):
        return -EN._dfull1(x, G, a0, mb, qc, m, rQ, KBG, EPS)

    xs = np.logspace(math.log10(rQ * (1 + 1e-6)), math.log10(100 * rQ), 400)
    fs = [F(x) for x in xs]
    xmin = None
    for i in range(1, len(xs)):
        if fs[i - 1] > 0 and fs[i] <= 0:
            xmin = brentq(F, xs[i - 1], xs[i])
            break
    if xmin is None:
        return None
    x = 1.2 * xmin
    v = 0.0
    E0 = EN._vfull1(x, G, a0, mb, qc, m, rQ, KBG, EPS)
    worst, n, rt = 0.0, 0, None

    def acc(z):
        return -EN._dfull1(z, G, a0, mb, qc, m, rQ, KBG, EPS)

    while n < 200000 and x > rQ * 1.0000001:
        A = acc(x)
        dt = min(0.001 * x / max(abs(v), 1e-12), 0.005 * math.sqrt(x / max(abs(A), 1e-30)), 1e-6)
        k1x, k1v = v, A
        k2x, k2v = v + 0.5 * dt * k1v, acc(x + 0.5 * dt * k1x)
        k3x, k3v = v + 0.5 * dt * k2v, acc(x + 0.5 * dt * k2x)
        k4x, k4v = v + dt * k3v, acc(x + dt * k3x)
        x += dt * (k1x + 2 * k2x + 2 * k3x + k4x) / 6.0
        v += dt * (k1v + 2 * k2v + 2 * k3v + k4v) / 6.0
        n += 1
        E = EN._vfull1(x, G, a0, mb, qc, m, rQ, KBG, EPS) + 0.5 * v * v
        worst = max(worst, abs(E - E0) / max(abs(E0), 1e-300))
        if v > 0.0:
            if rt is None:
                rt = x
            if x > 1.001 * rt:
                break
    return dict(rQ=rQ, xmin=xmin, rt=rt, n=n, worst=worst, turned=rt is not None)


ok = True
out = []
for ft, a0 in (("canonical", A0C), ("alt", A0A)):
    for tag, (mb, mm, qc) in (("M10.45", (10 ** 10.45, 3e10, 1e11)),
                              ("M11.5", (10 ** 11.5, 1e11, 1e12)),
                              ("heavy-shell", (1e12, 1e12, 1e13))):
        r = one(a0, mb, mm, qc)
        if r is None:
            print(f"[C3 {ft:9s} {tag:13s}] no force-balance radius -> FAIL")
            ok = False
            continue
        good = (r["worst"] <= 1e-10) and r["turned"]
        ok &= good
        rt_s = "none" if r["rt"] is None else f"{r['rt']:.6f}"
        rtq = "n/a" if r["rt"] is None else f"{r['rt'] / r['rQ']:.5f}"
        msg = (f"[C3 {ft:9s} {tag:11s}] m {mm:.2e} Msun, r_Q {r['rQ']:.6f} kpc, x_min {r['xmin']:.6f}, "
               f"r_t {rt_s} (r_t/r_Q {rtq}), {r['n']} RK4 steps, "
               f"max |dE|/|E| {r['worst']:.3e} -> {'PASS' if good else 'FAIL'}")
        print(msg)
        out.append(msg)
print(f"C3 ALL PASS = {bool(ok)}")
print(TERM)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "C3_energy.out"), "w").write(
    "QW5_WALLOFF2 control C3 — the full-force first integral is conserved through a turn\n\n"
    + "\n".join(out) + "\n" + TERM + "\n")
sys.exit(0 if ok else 1)
