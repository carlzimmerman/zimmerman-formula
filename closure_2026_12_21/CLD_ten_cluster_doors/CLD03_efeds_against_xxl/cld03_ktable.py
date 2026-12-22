#!/usr/bin/env python3
"""CLD03: form B's total mass inside R500 per baryon inside R500, K = M_B(< R500) / [M_gas (1 + f*)], on a grid (the predictor is slow; the samples need it often).
    python3 -I -B cld03_ktable.py -> ktable.json (grid, test on 24 random points, footings)      kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cld03_lib import *
F = FormB(); LR, Z, LB, LF = [-.62, -.44, -.26, -.08, .10, .2], [.03, .2, .45, .75, 1.05], [round(-2. + .1 * i, 2) for i in range(15)], [-1., -.4, .2]      # lg R500 [Mpc], z, lg baryon fraction inside R500, lg star-to-gas ratio
def K(lr, z, lb, lf, h, foot="canonical"): R = 10 ** lr; mb = 10 ** lb * float(m500_of(R, z)); f = 10 ** lf; return math.log10(F.mass(mb / (1 + f), R, z, f, h, foot=foot) / mb)
G = {str(h): [[[[K(a, b, c, d, h) for d in LF] for c in LB] for b in Z] for a in LR] for h in HS}
from scipy.interpolate import RegularGridInterpolator as RI
rng = np.random.default_rng(3); T = np.c_[rng.uniform(-.55, .1, 12), rng.uniform(.05, .95, 12), rng.uniform(-1.6, -.8, 12), rng.uniform(-.9, .1, 12)]; er = [abs(float(RI((LR, Z, LB, LF), np.array(G[str(h)]))(t)[0]) - K(*t, h)) for h in HS for t in T]; ft = max(abs(K(*t, .672, "alt") - K(*t, .672)) for t in T[:4])
json.dump(dict(LR=LR, Z=Z, LB=LB, LF=LF, K=G, max_error=max(er), footings=ft), open(os.path.join(HERE, "ktable.json"), "w")); k = np.array(G["0.672"]); print("grid %d points; lg K from %.3f to %.3f; largest interpolation error on random points %.5f dex; canonical against alt %.1e" % (k.size * 2, k.min(), k.max(), max(er), ft))
