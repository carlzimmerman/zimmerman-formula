#!/usr/bin/env python3
"""MFG2 second hand: where clusters of the 59 galaxies are after 8 and 10 billion years, per world and start size, and what radius the paper's fit would give.
  python3 predict2.py FOOT VARIANT     VARIANT: base, f067, f150, m2, mhalf, circ (sizes times sqrt of the axis ratio), cut (halo ends at 3 R_e)
Reads no measured radius. Writes cache/tab_FOOT_VARIANT.npz: true[world, galaxy, start, age] plain half-number radius on the sky / R_e; hist[...] histogram of ln(measured / R_e); det: share of made-up skies that get a radius. Information only."""
import json, os, sys, time
import numpy as np
from galaxy2 import *
import ring2
W = "LEHS"; SS = np.array([0.3, 0.5, 0.8, 1.2, 1.8, 2.7, 4.0, 6.3, 10.0]); Z = np.array([0.105, 0.319, 0.549, 0.812, 1.15, 1.73]); MCL = 1.3e5 * 10 ** (0.4 * Z); AGES = (8.0, 10.0); ED = np.arange(-3.5, 2.6, 0.1); NM, BG = 2000, 0.10   # first look had 160 skies a cell, the second 500: too few, D moved by up to ten
def sample():
    ids = json.load(open(os.path.join(H, "..", "mfg2_data.json")))["R"].keys(); return sorted([g for g in json.load(open(os.path.join(H, "..", "mfg2_sample_blind.json")))["galaxies"] if g["id"] in ids], key=lambda g: g["logM"])
def smear(o, Re): k = ring2.keep(o); return np.histogram(np.log(o[k, 0] / Re), ED)[0], k.mean()
def scale(g, var): return g["Re"] * (np.sqrt(g["q"]) if var == "circ" else 1), 10 ** g["logM"] * dict(m2=2, mhalf=0.5).get(var, 1)
def orbits(foot, var):
    """distances in space, in kpc: [world, galaxy, start, orbit, cluster mass, 8 moments: four near 8 and four near 10 billion years]"""
    S = sample(); cal = json.load(open(os.path.join(H, "calibration2.json"))); no = 128 if var == "base" else 32; X3 = np.empty((4, len(S), len(SS), no, len(MCL), 8), np.float32); t0 = time.time(); mk = np.array([7.4, 7.6, 7.8, 8.0, 9.4, 9.6, 9.8, 10.0])
    for iw, w in enumerate(W):
        for ig, g in enumerate(S):
            Re, M = scale(g, var); X = Galaxy(w, foot, M, Re, g["n"], g["Rcl"], halocut=3 * Re if var == "cut" else None); p = X.par(cal, floor=0.05 * Re, eta=0.16 if var == "base" else 0.3, fric=dict(f067=0.67, f150=1.5).get(var, 1)); a = [X.start(s * Re, no, seed=k + 100 * ig)[:3] for k, s in enumerate(SS)]
            r, u, J = [np.repeat(np.concatenate([q[i] for q in a])[:, None], len(MCL), 1).ravel() for i in range(3)]; X3[iw, ig] = X.go(p, r, u, J, np.tile(MCL, no * len(SS)), mk).reshape(len(SS), no, len(MCL), 8)
        print(foot, var, "orbits", w, "%.0f s" % (time.time() - t0), flush=True)
    return X3
def skies(X3, foot, var, seed=0, nm=NM):
    """what the paper's fit makes of them. v 0: errors from the counts; 1: rings weighted by area; 2: a nucleus, one source in the middle of every nucleated galaxy and in every world, and clusters that arrive (inside 0.05 R_e) are part of it"""
    from concurrent.futures import ThreadPoolExecutor
    S = sample(); BASE = var == "base"; sh = (4, len(S), len(SS), 2); T, gone, HI, DE = np.full(sh, np.nan), np.full(sh, np.nan), np.zeros(sh + (3, len(ED) - 1), np.int32), np.zeros(sh + (3,)); t0 = time.time(); ring2.mock(np.ones(10), 1.0, BG, 0, 1, 1, 5); cu = (np.arange(8) + np.random.default_rng(5).random((X3.shape[3], len(MCL), 4, 8))) / 8; si = np.sqrt(1 - cu ** 2)
    def cell(a):
        iw, ig, k, ia, v = a; g = S[ig]; Re = scale(g, var)[0]; q = X3[iw, ig, k, :, :, 4 * ia:4 * ia + 4]; pr = (q[..., None] * si).ravel(); lam = 0.45 * g["NGC"]; P_, l_ = pr, lam
        if v == 2: d = np.broadcast_to(q[..., None] < 0.05 * Re, q.shape + (8,)).ravel(); f = d.mean(); P_, l_ = pr[~d], lam * (1 - f); one = 1.0 if g["nuc"] else min(1.0, lam * f); P_ = np.concatenate([P_, np.zeros(int(round(len(P_) * one / max(l_, 0.05))) if len(P_) else 1)]); l_ += one
        return np.median(pr) / Re, (q < 0.05 * Re).mean(), *smear(ring2.mock(P_, l_, BG, 0.05 * Re, nm, 1 + ig * 1000 + k * 10 + ia + 777777 * seed, 50), Re)
    with ThreadPoolExecutor(4) as ex:
        for v in (range(3) if BASE else (0,)):
            ring2.weights(2 if v == 1 else 0); ks = [(iw, ig, k, ia, v) for iw in range(4) for ig in range(len(S)) for k in range(len(SS)) for ia in ((0, 1) if BASE and v == 0 else (1,))]
            for (iw, ig, k, ia, v), z in zip(ks, ex.map(cell, ks)): T[iw, ig, k, ia], gone[iw, ig, k, ia], HI[iw, ig, k, ia, v], DE[iw, ig, k, ia, v] = z
            print(foot, var, "skies, reading", v, "%.0f s" % (time.time() - t0), flush=True)
    return dict(true=T, hist=HI, det=DE, gone=gone, ids=[g["id"] for g in S], SS=SS)
if __name__ == "__main__":
    foot, var = sys.argv[1:3]; f = os.path.join(H, "cache", f"orb_{foot}_{var}.npy")
    if not os.path.exists(f): np.save(f, orbits(foot, var))
    X3 = np.load(f, mmap_mode="r"); nm = NM if var == "base" else 1000; np.savez_compressed(os.path.join(H, "cache", f"tab_{foot}_{var}.npz"), **skies(X3, foot, var, 0, nm))
    if "second" in sys.argv: np.savez_compressed(os.path.join(H, "cache", f"tab_{foot}_{var}_seed2.npz"), **skies(X3, foot, var, 1, nm))
