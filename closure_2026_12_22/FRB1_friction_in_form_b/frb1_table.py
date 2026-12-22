#!/usr/bin/env python3
"""FRB1 table, step 1: every cell of one galaxy and footing.   frb1_table.py GALAXY FOOTING  -> cells/GALAXY_FOOTING.json
Rates are friction rates (1/time) for the given cluster mass. S, L (times 0.66), H: SSC1's formula. A-soft: stars' part = S times frb1_local's factor; charge's part:
  line  straight line, first order;  circ  circle, first-order modes l <= 12;  circ2  circle beyond first order (elements);
  ell   farthest/nearest = 3, modes l <= 12 plus a 1/l tail to r/b0;  ell2  the same beyond first order (elements).   kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys, time
import numpy as np
from frb1_model import G, GYR, SOFT, Gal, drag
from frb1_local import patch
from frb1_global import Halo, graded, worlds
from frb1_elements import go
HERE = os.path.dirname(os.path.abspath(__file__)); name, foot = sys.argv[1:3]; g = Gal(name, foot); H = Halo(g, lmax=12); rows = []; t0 = time.time()
for f in (0.5, 1.0, 2.0):
    r = f * g.Re; V = g.at(g.Vc, r); c1, spin, keep, o1 = graded(H, f, 1); c3, spin3, keep3, o3 = graded(H, f, 3)
    for M in (1e5, 1e6):
        p = patch(g, r, M); w1, w3 = worlds(g, o1, M), worlds(g, o3, M); C = np.mean(c3[7:] * np.arange(7, 13)); lm = max(13, r / w3["b0"]); tail = C * np.log(lm / 12.5)
        q = dict(gal=name, foot=foot, f=f, r=float(r), M=M, x=float(g.at(g.x, r)), V=float(V), Torb=float(2 * np.pi * r / V * GYR), w0=p["w0"], W=p["W"], stars=p["stars"], law=p["law"], keep_line=p["keep"], keep=float(keep), keep_ell=float(keep3), spin=float(spin[1] / spin[0]), S=w1["S"], L=w1["L"], H=w1["H"], S3=w3["S"], L3=w3["L"], H3=w3["H"],
                 line=w1["cold"], circ=float(c1.sum() * M / 1e6), circ2=float(go(g, f, M, n=16000)[1]), ell=float((c3.sum() + tail) * M / 1e6), ell_low=float(c3.sum() * M / 1e6), line3=w3["cold"], ell2=float(go(g, f, M, ratio=3, n=32000)[1]))
        rows.append(q); print(f"{name} {foot} f {f} M {M:.0e} | over H: line {q['line'] / q['H']:.2f} circ {q['circ'] / q['H']:.3f} circ2 {q['circ2'] / q['H']:.2f} | elongated, over H: ell {q['ell'] / q['H3']:.2f} ell2 {q['ell2'] / q['H3']:.2f} line {q['line3'] / q['H3']:.2f} | keep {q['keep']:+.2f} {q['keep_ell']:+.2f}  ({time.time() - t0:.0f} s)", flush=True)
os.makedirs(os.path.join(HERE, "cells"), exist_ok=True); json.dump(rows, open(os.path.join(HERE, "cells", f"{name}_{foot}.json"), "w"), indent=1)
