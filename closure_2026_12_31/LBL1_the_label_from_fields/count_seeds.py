#!/usr/bin/env python3
"""LBL1: does a seed do harm? A graded run made again with a log of every change of kind (lbl1_count.py: lbl1.py with the log added, the dice fall the same).
python3 -B count_seeds.py GAL ORB DRAW RULE   writes _external_data/lbl1/seeds/P_GAL_ORB_dDRAW_RULE.npz and prints a table every half billion years
Kinds of event: 1 a G bit goes over to the cluster, 2 a C bit goes over to the galaxy, 3 a broken bit settles in the cluster, 4 a broken bit settles in the galaxy,
5 and 7 a calm bit of the galaxy's, the cluster's kind broken by a touch of 750 km/s or more, 6 and 8 let go by rule 6 (partner -2: not told); partner -1: the cluster's own charge, else a bit of this run."""
import os, sys, ctypes, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "..", "_external_data", "lbl1"); sys.path.insert(0, OUT); import lbl1_count as L
gal, orb, d, rule = sys.argv[1:5] if len(sys.argv) == 5 else (sys.argv[2], sys.argv[3], sys.argv[5], sys.argv[7]); name = f"P_{gal}_{orb}_d{d}_{rule}"; os.makedirs(OUT+"/seeds", exist_ok=True)
s = L.Sim("P", gal, orb, 10000, int(d), grid=dict(lm=6, ns=256, nth=16), rule=rule); c = slice(s.ns, None); buf = np.zeros(1200000, np.int32); E = []
f = f"{OUT}/runs/{name}.json"; ref = json.load(open(f))["out"] if os.path.exists(f) else None; same = []
for i in range(1, 1251):
    s.go(1); n = s.L.evs(buf.ctypes.data_as(ctypes.c_void_p)); e = buf[:3*n].reshape(n, 3).copy()
    if n:
        r = np.linalg.norm(s.x[c]-s.cen, axis=1); u = np.linalg.norm(s.v[c]-s.vc, axis=1); j = e[:, 2]; st = s.st[c]
        E.append(np.c_[np.full(n, i*.004), e, r[e[:, 1]], u[e[:, 1]], np.where(j >= 0, r[j], -1), np.full(n, np.linalg.norm(s.cen)), np.full(n, np.linalg.norm(s.vc))])
    if i % 125 == 0:
        q = np.concatenate(E) if E else np.zeros((0, 9)); st = s.st[c]; r = np.linalg.norm(s.x[c]-s.cen, axis=1); k = q[:, 1] == 1; own = q[:, 3] >= 0
        if ref: same.append(bool(np.allclose(np.bincount(st, minlength=4)[1:]/s.N, ref[round(i*.04)]["share"])))
        print(f"t {i*.004:.1f} G, C, broken {np.bincount(st, minlength=4)[1:]} {'as in the graded run' if ref and same[-1] else 'NOT the graded run' if ref else ''} | G to C so far: by the cluster's own charge {int((k & ~own).sum())}, by a C bit of this run {int((k & own).sum())}; at r below 30, 100, 300 kpc {[int((k & (q[:,4] < z)).sum()) for z in (30, 100, 300)]} | C to G {int((q[:,1]==2).sum())}, broken to C {int((q[:,1]==3).sum())}, broken to G {int((q[:,1]==4).sum())} | G broken by a touch of 750 km/s or more {int((q[:,1]==5).sum())}, let go {int((q[:,1]==6).sum())} | C bits now inside 30, 100 kpc {[int(((st==2) & (r < z)).sum()) for z in (30, 100)]} of calm {[int(((st<3) & (r < z)).sum()) for z in (30, 100)]}", flush=True)
q = np.concatenate(E) if E else np.zeros((0, 9)); np.savez_compressed(f"{OUT}/seeds/{name}.npz", events=q, st=s.st[c], x=np.float32(s.x[c]-s.cen))
if len(sys.argv) == 8: json.dump(dict(events=len(q)), open(sys.argv[6], "w"))
