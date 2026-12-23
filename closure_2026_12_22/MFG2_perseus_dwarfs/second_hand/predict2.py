#!/usr/bin/env python3
"""MFG2 second hand: where clusters of the 59 galaxies are after 8 and 10 billion years, per world and start size, and what radius the paper's fit would give.
  python3 predict2.py FOOT VARIANT     VARIANT: base, f067, f150, m2, mhalf, circ (sizes times sqrt of the axis ratio), cut (halo ends at 3 R_e)
Reads no measured radius. Writes cache/tab_FOOT_VARIANT.npz: true[world, galaxy, start, age] plain half-number radius on the sky / R_e; hist[...] histogram of ln(measured / R_e); det: share of made-up skies that get a radius. Information only."""
import json, os, sys, time
import numpy as np
from galaxy2 import *
import ring2
W = "LEHS"; SS = np.array([0.3, 0.5, 0.8, 1.2, 1.8, 2.7, 4.0, 6.3, 10.0]); Z = np.array([0.105, 0.319, 0.549, 0.812, 1.15, 1.73]); MCL = 1.3e5 * 10 ** (0.4 * Z); AGES = (8.0, 10.0); ED = np.arange(-3.5, 2.6, 0.1); NO, NM, BG = 64, 160, 0.10  # variants use 32 orbits, reading 0 and age 10 only
def sample():
    ids = json.load(open(os.path.join(H, "..", "mfg2_data.json")))["R"].keys(); return sorted([g for g in json.load(open(os.path.join(H, "..", "mfg2_sample_blind.json")))["galaxies"] if g["id"] in ids], key=lambda g: g["logM"])
def smear(o, Re): k = ring2.keep(o); return np.histogram(np.log(o[k, 0] / Re), ED)[0], k.mean()
def main(foot, var):
    global NO; BASE = var == "base"; NO = 64 if BASE else 32; ring2.mock(np.ones(10), 1.0, BG, 0, 1, 1, 5)
    from concurrent.futures import ThreadPoolExecutor; ex = ThreadPoolExecutor(4)
    S = sample(); cal = json.load(open(os.path.join(H, "calibration2.json"))); sh = (4, len(S), len(SS), 2); T, HI, DE = np.empty(sh), np.zeros(sh + (3, len(ED) - 1), np.int16), np.empty(sh + (3,)); t0 = time.time(); mk = np.array([7.4, 7.6, 7.8, 8.0, 9.4, 9.6, 9.8, 10.0]); off = "off" == var; gone = np.empty(sh)
    for iw, w in enumerate(W):
        for ig, g in enumerate(S):
            Re = g["Re"] * (np.sqrt(g["q"]) if var == "circ" else 1); M = 10 ** g["logM"] * dict(m2=2, mhalf=0.5).get(var, 1); X = Galaxy(w, foot, M, Re, g["n"], g["Rcl"], halocut=3 * Re if var == "cut" else None); p = X.par(cal, floor=0.05 * Re, eta=0.16, fric=0 if off else dict(f067=0.67, f150=1.5).get(var, 1)); a = []
            for k, s in enumerate(SS): r, u, J, z = X.start(s * Re, NO, seed=k); a.append((r, u, J, z))
            r, u, J = [np.repeat(np.concatenate([q[i] for q in a])[:, None], len(MCL), 1).ravel() for i in range(3)]; o = X.go(p, r, u, J, np.tile(MCL, NO * len(SS)), mk).reshape(len(SS), NO, len(MCL), 8); rng = np.random.default_rng([ig, 5]); ct_ = (np.arange(8) + rng.random((NO, len(MCL), 4, 8))) / 8
            for v in (range(3) if BASE else (0,)):                             # 0: errors from the counts; 1: even weights by area; 2: arrived clusters (inside 0.05 R_e) count as one source
                ring2.weights(2 if v == 1 else 0)
                def cell(kia):
                    k, ia = kia; q = o[k, :, :, 4 * ia:4 * ia + 4]; pr = (q[..., None] * np.sqrt(1 - ct_ ** 2)).ravel(); lam = 0.45 * g["NGC"]; P_, l_ = pr, lam
                    if v == 2: d = np.broadcast_to(q[..., None] < 0.05 * Re, q.shape + (8,)).ravel(); f = d.mean(); P_, l_ = pr[~d], lam * (1 - f); one = min(1.0, lam * f); P_ = np.concatenate([P_, np.zeros(int(round(len(P_) * one / max(l_, 0.05))) if len(P_) else 1)]); l_ += one
                    return np.median(pr) / Re, (q < 0.05 * Re).mean(), *smear(ring2.mock(P_, l_, BG, 0.05 * Re, NM, 1 + ig * 1000 + k * 10 + ia, 60), Re)
                ks = [(k, ia) for k in range(len(SS)) for ia in ((0, 1) if BASE else (1,))]
                for (k, ia), z in zip(ks, ex.map(cell, ks)): T[iw, ig, k, ia], gone[iw, ig, k, ia], HI[iw, ig, k, ia, v], DE[iw, ig, k, ia, v] = z
        print(foot, var, w, "%.0f s" % (time.time() - t0), flush=True)
    np.savez_compressed(os.path.join(H, "cache", f"tab_{foot}_{var}.npz"), true=T, hist=HI, det=DE, gone=gone, ids=[g["id"] for g in S], SS=SS)
if __name__ == "__main__": main(sys.argv[1], sys.argv[2])
