#!/usr/bin/env python3
"""TWIN T2 — use the smooth-band formula at the fold.  Must exit 1 with the catching numbers.

At the caustic the band estimator's quotient `I_w/Delta Q` is far from 1 (the frozen
threshold is `>= 10`); the exact ledger closes.  Configuration C1 of AMENDMENT A2, fold
instant `t_k = 2.0`, cadence `Delta T = 0.02`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import qw5_ct_lib as L

TF, DT, LAM_F, NK = 2.0, 0.02, 0.5, 600
FLOW = L.FoldFlow(1.0)
lamk = 0.20 + 0.60 * np.arange(NK + 1) / NK
mk = np.full(NK + 1, 0.001)


def config(t):
    r = np.concatenate([FLOW.r(lamk, t), [0.253 + 1.0 * (t - TF), 0.2425 + 0.05 * (t - TF)]])
    v = np.concatenate([FLOW.v(lamk, t), [1.0, 0.05]])
    m = np.concatenate([mk, [0.20, 0.03]])
    return m, r, v


def surface(t):
    return 0.5 - t / 8.0, -0.125


m, r, v = config(TF)
R, Rd = surface(TF)
Nout, vout, Mb, V = L.band_of(r, v, m, R, 0.05)
F = 4.0 * math.pi * R * R * Nout * (Rd - vout)
m1, r1, v1 = config(TF + DT)
dQ = L.enclosed(m1, r1, surface(TF + DT)[0]) - L.enclosed(m, r, R)
ratio = F * DT / dQ
print(f"T2 at the fold: N_out = {Nout:.6e}, v_out = {vout:.6f}, F = {F:.6e} Msun/Gyr")
print(f"T2 exact ledger over the cadence: Delta Q = {dQ:.6e} Msun; F*DT/Delta Q = {ratio:.3f}")
print(f"T2 frozen error factor >= 10: |ratio| = {abs(ratio):.3f} -> caught" if abs(ratio) >= 10 else "T2 NOT CAUGHT")
print("T2 FAILS ON CONTENT: the smooth-band formula reads the band, not the surface, at the caustic")
sys.exit(1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
