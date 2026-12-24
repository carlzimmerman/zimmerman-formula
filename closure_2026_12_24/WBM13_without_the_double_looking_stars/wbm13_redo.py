#!/usr/bin/env python3
"""WBM13, check of the reader: WBM11's part C (old pairs, its skies `main`), known numbers: fit 0.44 / 0.37, all strong 0.55 / 0.48?, matched 0.92 / 0.79, gap 0.48 +- 0.16 / 0.41 +- 0.14.   python3 -B wbm13_redo.py FOOT"""
import sys
from wbm13_lib import *
f = sys.argv[1]; P = props(); R, N, B = {}, {}, {}
for z in ZO:
    s = sets(P[z], z, f); R[z] = {k: v[0] for k, v in values(P[z], s, real(z)[None], f).items()}; Y = [np.load(os.path.join(ROOT, "_external_data/wbm11/dress_main_%s_%s.npy" % (z, h))).astype(float) for h in ("N", "B_" + f)]; N[z], B[z] = (values(P[z], s, y, f) for y in Y)
S = {k: share(f, {z: R[z][k] for z in ZO}, {z: N[z][k] for z in ZO}, {z: B[z][k] for z in ZO}, k, ZO) for k in STEPS}; print(f, {k: (round(v["A"], 3), round(v["err"], 3), round(v["zN"], 2), round(v["zB"], 2)) for k, v in S.items()}, "gap %.3f +- %.3f" % gap(S))
