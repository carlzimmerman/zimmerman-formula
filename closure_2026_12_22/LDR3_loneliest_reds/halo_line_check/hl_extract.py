#!/usr/bin/env python3
"""LDR3 halo-line check, step 0: for each simulated host of ldr3_sim.py (same order) keep what its files do not hold: central or satellite, halo mass, vmax, and whether it is the biggest galaxy within 1 Mpc and 1000 km/s ("locally brightest"). UniverseMachine only; no real speed. python3 -W ignore -B hl_extract.py -> cache/um_<noise>.npz"""
import os, sys; HC = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HC))
from ldr3_core import *; import wfi2_lib as W2, ldr1_a4 as A4; CA = os.path.join(HC, "cache")
if __name__ == "__main__":
    c, p, h = data(); raw = W2.cat(); raw[3] = h["lmD"]; W2.cat = lambda: raw; W2.AREA = float(AREA3); A4.lower(W2, AREA3); g0 = W2.simcat(); hh, a, Om, BOX = .678, .842842, .307, 250.; VH = 100 * np.sqrt(Om / a ** 3 + 1 - Om) * a; kpc = 1e3 * a / hh
    ss = np.log10(np.maximum(g0["obs_sfr"], 1e-6)) - np.log10(g0["obs_sm"].astype(float)); true0 = np.log10(g0["obs_sm"].astype(float)); X = g0["pos"][:, 1:3] % BOX; s = (g0["pos"][:, 0] + g0["pos"][:, 3] / VH) % BOX; zz = np.random.default_rng(7).standard_normal(len(g0)); sc0 = W2.scales(g0)["far"]
    for no in (0., .1, .2):
        g = g0.copy(); g["obs_sm"] = g["obs_sm"] * 10 ** (no * zz).astype(np.float32); sc = W2.scales(g)["far"]; lo = np.log10(g["obs_sm"].astype(float)); lm = W2.remap(lo, sc); H = np.flatnonzero((lm >= EB[0]) & (lm < EB[-1]) & (np.log10(np.maximum(g["obs_sfr"], 1e-6)) - lo < -11.))
        q = 1000. / kpc; J = np.flatnonzero(lm > 10.3); f = q / (1000. / VH); Q = lambda k: np.c_[np.minimum(X[k], BOX * (1 - 1e-6)), np.minimum(s[k] * f, BOX * f * (1 - 1e-6))]; T = cKDTree(Q(J), boxsize=[BOX, BOX, BOX * f]); big = np.zeros(len(H), bool); w = lambda x, B: x - B * np.round(x / B)
        for i0 in range(0, len(H), 4000):
            h_ = H[i0:i0 + 4000]; nb = T.query_ball_point(Q(h_), q * 2 ** .5 * 1.0001); n = np.array([len(x) for x in nb]); i = np.repeat(np.arange(len(h_)), n); j = J[np.concatenate([np.array(x, int) for x in nb])]; R = np.sqrt((w(X[j] - X[h_[i]], BOX) ** 2).sum(1)) * kpc; dv = w(s[j] - s[h_[i]], BOX) * VH; k = (j != h_[i]) & (R < 1000) & (np.abs(dv) < 1000) & (lm[j] > lm[h_[i]]); big[i0 + np.unique(i[k])] = True
        up = g["upid"][H] == -1; np.savez(os.path.join(CA, f"um_{no:g}.npz"), lm=lm[H], lmt=W2.remap(true0, sc0)[H], raw=lo[H], cen=up, lbg=~big, mv=np.log10(g["m"][H] / hh), mp=np.log10(g["mp"][H] / hh), v=g["v"][H], vmp=g["vmp"][H], r=g["r"][H] * a / hh, id=g["id"][H]); print(no, "quenched hosts", len(H), "central", round(up.mean(), 3), "locally biggest", round((~big).mean(), 3), "DESI scale less simulation's at 10.3, 11, 11.5:", np.round([W2.remap(np.array([x]), sc)[0] - x for x in (10.3, 10.6, 11., 11.3, 11.5)], 3), flush=True)
        if no == 0:
            H2 = np.flatnonzero((lm >= 10.3) & (lm < 11.8) & (g["upid"] == -1)); np.savez(os.path.join(CA, "um_centrals.npz"), lm=lm[H2], ss=ss[H2], mv=np.log10(g["m"][H2] / hh))
