#!/usr/bin/env python3
"""How many made-up pairs the registered vetoes remove, without and with the cut on fast pairs applied first, as the catalogue builder does. First draws, eight skies a population, the
lane's own seeds. The lane's rule: a population gets a word only if this share is within a factor 2 of DR4's own 0.192. python3 -B wcn1_veto.py. Information only."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wcn1_cut as W
sys.path.insert(0, W.TIA1)
import tia1_lib as L
B = L.B; sf = json.load(open(os.path.join(W.TIA1, "tia1_calib.json")))["sf_dr4"]; S = L.load_sample(); pool = L.load_pool(); n = S["n"]; AV = (S["st"]["av"][:n] < .5) & (S["st"]["av"][n:] < .5); J = {}
for p in ("PLO", "PDR4", "PC", "PHI", "T2"):
    r = []
    for k in range(8):
        pop, t, sh = L.population(p, sf); Sx, a, b, third, _ = L.Sky(S, pool, pop, L.SEED0 + 1000 * L.POPS[p] + k, t, sh).table(); m = W.allowed(B, Sx, a, b); R = S["c"]["R_chance"]; row = [1 - m.mean()]
        for q in (np.ones(n, bool), m): row.append(L.veto_rate(B.frozen_cuts(Sx, a[q], b[q], R[q], {"third": third[q], "AV_ok": AV[q], "vt_err_ok": np.ones(q.sum(), bool)})[1]))
        r.append(row)
    r = np.array(r); m = r.mean(0); J[p] = dict(dropped=m[0], published=m[1], cut=m[2], ratio=m[2] / .192, ratio_sem=float(r[:, 2].std(ddof=1) / 8 ** .5 / .192)); print(f"{p:5s} dropped as too fast {m[0]:.3f}; vetoed {m[1]:.3f} -> {m[2]:.3f}; over DR4's 0.192: {m[1] / .192:.2f} -> {m[2] / .192:.2f} +- {J[p]['ratio_sem']:.3f}", flush=True)
json.dump(J, open(os.path.join(W.HERE, "wcn1_veto.json"), "w"), indent=1)
