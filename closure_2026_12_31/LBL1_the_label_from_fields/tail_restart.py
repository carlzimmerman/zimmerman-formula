#!/usr/bin/env python3
"""LBL1, no vote, after the burst was seen: one billion years once more from one snapshot of the finer run (labels read to l = 6), to see what drains the halo.
python3 -B tail_restart.py GAL ORB FILE T0 LMAX RULE [LABEL]     FILE as in tail_pull.py; RULE: place (the law at the place, labels read to LMAX) or rules (RULES.md as it is)
Same bits, same places, same speeds, same states at the start; new dice. LMAX: shapes up to which the program's own forces go too; LABEL: shapes for the labels alone, if not LMAX. Prints every tenth how many calm bits are held by the count over the whole and how many are torn off,
and at the end what became of the bits that were held at the start, as tail_fate.py does."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import lbl1 as L
gal, orb, f, t0, lm, rule = sys.argv[1:7]; lm, t0 = int(lm), int(t0); lf = int(sys.argv[7]) if len(sys.argv) > 7 else lm; z = np.load(os.path.join(HERE, "..", "..", "_external_data", "lbl1", f"{f}_t{t0}.npz"))
s = L.Sim("P", gal, orb, 10000, 1, grid=dict(lm=lm, ns=256, nth=16 if lm <= 6 else 2*lm+6), rule={"place": "place_t", "rules": "orig"}[rule]); s.lf = lf; ns = s.ns; c = slice(ns, None)
s.cen[:], s.vc[:] = z["cen"], z["vc"]; s.x[:] = z["x"]+z["cen"]; s.v[:] = z["v"]+z["vc"]; s.st[:] = z["st"]; s.mid(); s.force(); s.spheres(); w0 = time.time(); G0 = (s.st[c] == 1) & (s.held[c] > 0); T0 = (s.st[c] == 1) & ~(s.held[c] > 0)
def read(i):
    s.spheres(); g = s.st[c] == 1; h = s.held[c] > 0; r = np.linalg.norm(s.x-s.cen, axis=1); st = s.st[c]
    print(f"  {t0+i/10:.1f}: calm and held {(g & h).sum():5d}, torn off {(g & ~h).sum():5d}, broken {(st == 3).sum():5d}, the cluster's {(st == 2).sum():4d} | mass inside 4/3 Re, 10, 30 kpc {' '.join(f'{s.m[r < q].sum():.3e}' for q in (4/3*s.Re, 10, 30))} | {time.time()-w0:.0f} s", flush=True)
print(f"{gal} {orb}, from {f} at {t0} billion years, shapes to l = {lm}{'' if lf == lm else f' (labels {lf})'}, rule {rule}", flush=True); read(0)
for i in range(1, 11): s.go(25); read(i)
g = s.st[c] == 1; h = s.held[c] > 0; r = np.linalg.norm(s.x[c]-s.cen, axis=1); st = s.st[c]
for n, on in (("held at the start", G0), ("torn off at the start", T0)):
    q = [(g & h)[on], (g & ~h)[on], ((st == 3) & (r < 100))[on], ((st == 3) & (r >= 100))[on], (st == 2)[on]]; print(f"  {n} {on.sum()}: now calm and held {q[0].mean():.3f}, calm in the torn-off part {q[1].mean():.3f}, broken within 100 kpc {q[2].mean():.3f}, broken farther out {q[3].mean():.3f}, the cluster's {q[4].mean():.3f}")
