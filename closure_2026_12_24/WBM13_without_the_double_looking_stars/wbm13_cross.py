#!/usr/bin/env python3
"""WBM13, afterwards, no vote: this program's reader and cut on the SECOND program's skies. Tells whether the lower level of both readings there comes from the skies (where hidden stars are put) or from the reader and the pairs left out.
python3 -B wbm13_cross.py FOOT CUT"""
import sys
from wbm13_known import *
_, f, cu = sys.argv; P = props(); K = keep(cu); val, R = {}, {}; S2 = os.path.join(O13, "second")
for z in ZA:
    p = cut(P[z], K[z]); s = sets(p, z, f); R[z] = {k: q[0] for k, q in values(p, s, real(z)[K[z]][None], f).items()}
    for h in ("N", "B_" + f):
        V = np.load(os.path.join(S2, "sky_main_%s_%s.npy" % (z, h)))[:, K[z]].astype(float)
        for st, v in values(p, s, V, f).items(): val["%s|%s|%s" % (z, h[0], st)] = v
S = {k: share(f, {z: R[z][k] for z in ZA}, {z: val["%s|N|%s" % (z, k)] for z in ZA}, {z: val["%s|B|%s" % (z, k)] for z in ZA}, k, ZA) for k in STEPS}; g = gap(S)
print("%-9s %-4s all lists, second program's skies `main`: fit %+.2f +- %.2f | all strong %+.2f | matched %+.2f +- %.2f | gap %+.2f +- %.2f" % (f, cu, S["fit"]["A"], S["fit"]["err"], S["all strong"]["A"], S["matched"]["A"], S["matched"]["err"], *g))
