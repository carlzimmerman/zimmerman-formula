#!/usr/bin/env python3
"""Reviewer, stage 3 (after the comparison): how wide may the Milky Way exception be on canonical before G11a is lost? The lane's own floor problem, with G12's cap put on every lump mass within +-w dex of the
Milky Way's; and the lane's 1.08e10 Msun of room counted again at each baryon variant.   nice -n 10 python3 -B rv_band.py -> rv_band.out"""
import os, sys
sys.dont_write_bytecode = True; MINE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.dirname(MINE), MINE]
from all17_lib import *
from scipy.optimize import lsq_linear
OUT = []
def P(*a): t = " ".join(str(x) for x in a); sys.stdout.write(t + "\n"); OUT.append(t)
W = L.mw(); LG = L.lump_gal(W["Mb"]); LMW = float(np.mean(LG)); C = np.linalg.cholesky(L.PK).T; c_, R_ = L.pars(L.LL, 0.3); X = np.maximum(L.RG, 1e-9)[None] * 1e3 / R_[:, None]; CC = c_[:, None]; f = "canonical"
full = lambda M, p: float(L.puffed(lambda m, k: 1.0, float(p))(np.array(M), np.array(50.0), "milkyway") * L.lump(M, 50.0))
P("cold inside 50 kpc at share 1, puff 3.5, per baryon variant (1e10):", [round(full(float(M), 3.5) / 1e10, 3) for M in LG], "at the mean lump", round(full(LMW, 3.5) / 1e10, 3))
s = 1.0820e10 / full(LMW, 3.5); P("lane's room 1.082e10 -> share", round(s, 4), "-> at the lightest variant", round(s * full(float(LG[0]), 3.5) / 1e10, 3), "e10")
m0 = lens_model(f, lambda M, r, k: 0.0)
for p in (3, 3.5, 4):
    V = np.einsum("aik,ak->ai", L.RESP[f], np.diff(mn(np.minimum(X / p, 1) * CC) / mn(np.minimum(X, 1) * CC) * L.COLDF * L.LUMPL, prepend=0.0, axis=1)); A = C @ V[:, L.IX].T; y = C @ (L.DK - m0)[L.IX]; al = min(1.0, 1.08e10 / full(LMW, p))
    for w in (0.0, 0.05, 0.1, 0.15, 0.2, 0.3):
        near = np.abs(np.log10(L.LL / LMW)) <= w
        if w == 0.0: near[np.argsort(np.abs(np.log(L.LL / LMW)))[:2]] = True
        o = lsq_linear(A, y, bounds=(0, np.where(near, al, 1.0)), tol=1e-10); g = g11a(m0 + o.x @ V); P(f"puff {p}: share held to {al:.2f} within +-{w:.2f} dex ({near.sum()} of {len(L.LL)} lump masses): least G11a {g['chi2']:.2f}, worst group {g['worst']:.2f} sigma, {'met' if g['ok'] else 'NOT met'}")
open(os.path.join(MINE, "rv_band.out"), "w").write("\n".join(OUT) + "\n")
