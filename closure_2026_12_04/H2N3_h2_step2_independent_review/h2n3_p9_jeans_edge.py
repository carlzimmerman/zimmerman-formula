#!/usr/bin/env python3
"""H2N3 reported, not graded (DEPARTURES D3): H2N1's frozen P9 G5 line grades the full root only for |xi| >= 10 mu_K.
On B4 (H2N2's copy of the background), at radii at and beyond the graded edge 1e4 L*, compare that cut with the Jeans
wavenumber of the closed-form root Omega^2/rho = k^2/chi - K, chi = qH/(1 + G qH) + mu^2/K (K = 1, radial xi,
qH = k^2/M_L with the background's own |Y|). The root is bounded below by -K at every k (a mass branch).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import h2n3_check as C

MPC = 3.0857e22; PC = 3.0857e16; MU_K = 1e9 / MPC


def root(k, G, mu2, ML):
    qH = k * k / ML
    chi = qH / (1 + G * qH) + mu2
    return k * k / chi - 1


for foot in ("canonical", "alt"):
    B, ok = C.load_bg("B4", foot)
    mu = MU_K * float(B["Lpc"]) * PC
    sm, Zm, Zb, s, Y = B["smid"], B["Zm"], float(B["Zb"]), B["s"], np.abs(B["Y"])
    print(f"{foot}: sha256 ok {ok}, mu = mu_K L* = {mu:.4e}, background solved to s = {s.max():.3e} L*")
    for R in (1.0e4, 1.1e4, 1.2e4, 1.3e4, 1.4e4, 1.6e4, 2.0e4, 3.0e4):
        if R > sm.max():
            continue
        q = float(np.exp(np.interp(math.log(R), np.log(sm), np.log(Zm))) / Zb)
        G = C.GAM * float(C.fpp(np.array([q]))[0])
        aY = float(np.interp(math.log(R), np.log(s[s > 0]), Y[s > 0])); ML = 1 / (1 - aY) ** 2
        ks = np.logspace(math.log10(mu) - 1, math.log10(mu) + 3, 4001)
        rs = np.array([root(k, G, mu * mu, ML) for k in ks])
        neg = ks[rs < 0]
        kJ = float(neg.max()) if len(neg) else float("nan")
        print(f"  R {R:8.0f} L*  q {q:.4e}  G {G:.4e}  k_Jeans {kJ:.4e}  10 mu {10 * mu:.4e}  "
              f"root at 10 mu {root(10 * mu, G, mu * mu, ML):+.4e}  min root over k {rs.min():+.4e}")
