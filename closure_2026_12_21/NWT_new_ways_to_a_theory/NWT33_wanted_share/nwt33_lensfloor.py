#!/usr/bin/env python3
"""NWT33 information: the lowest G11a score (KRR, line 73.68) ANY share curve can reach. Shares 0 to 1, free at every lens baryon mass, no smoothness, no order; then never falling; for each puff; data as published and lower.
This is a floor under every family of part B.   python3 -B nwt33_lensfloor.py -> nwt33_lensfloor.out     Information only; footings never pooled."""
import os, numpy as np
from scipy.optimize import lsq_linear, nnls
import nwt33_lib as L
OUT = []; W = np.linalg.cholesky(L.PK).T
def P(s): print(s, flush=True); OUT.append(s)
P("NWT33: lowest KRR of any share curve on the lenses (line 73.68). Columns: data as published, 5, 10, 15 per cent lower. Footings never pooled")
for law in (True, False):
    for f in L.FEET if law else L.FEET[:1]:
        m0 = L.RESP[f + "0"][law]; P(f"[{f}] {'law on baryons' if law else 'no law'}; share 0: " + " ".join(f"{L.krr(m0, k * L.DK):.1f}" for k in (1, .95, .9, .85)))
        for p in (*L.G13.PUFF, 5.0, 6.0, 8.0):                      # beyond 4 only here, to see whether the floor keeps falling
            a = L.ev(L.puffed(lambda M, k: 1.0, p), L.LL[:, None], np.maximum(L.RG, 1e-9)[None] * 1e3, "lens") * L.COLDF * L.LUMPL; V = np.einsum("aik,ak->ai", L.RESP[f], np.diff(a, prepend=0.0, axis=1)); n = len(V); T = np.tril(np.ones((n, n))); c = ([], [])
            for k in (1, .95, .9, .85):
                A = W @ V[:, L.IX].T; y = W @ (k * L.DK - m0)[L.IX]; r = lsq_linear(A, y, (0, 1)); c[0].append(2 * r.cost); x, _ = nnls(np.r_[np.c_[A @ T, np.zeros(len(y))], 1e3 * np.ones((1, n + 1))], np.r_[y, 1e3], maxiter=20000); s_ = T @ x[:-1]; c[1].append(float(((A @ s_ - y) ** 2).sum()))      # rises >= 0 that add up, with the slack, to 1
            P(f"   puff {p:<4g} free at every mass: " + " ".join(f"{x:6.1f}" for x in c[0]) + "   | never falling: " + " ".join(f"{x:6.1f}" for x in c[1]))
open(os.path.join(L.HERE, "nwt33_lensfloor.out"), "w").write("\n".join(OUT) + "\n")
