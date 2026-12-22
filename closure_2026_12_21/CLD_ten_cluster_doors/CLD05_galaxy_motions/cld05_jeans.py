#!/usr/bin/env python3
"""CLD05 step 4: does the shape of form B's mass profile change the dispersion at fixed M200c? Isotropic (and beta 0.3) Jeans equation in Newtonian gravity, galaxies on an NFW number profile
of concentration 3.5 (2 and 5 as brackets), seen in the ring 0.1 to 1 R200c: ratio of form B's profile to an NFW halo of the same M200c (c200c from Diemer and Joyce 2019).
    python3 -I cld05_jeans.py  -> cld05_jeans.npz (lg ratio per target), cld05_jeans.out"""
import math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); p = np.load(os.path.join(HERE, "cld05_pred.npz")); RR = p["RR"]; LOG = []
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
from colossus.cosmology import cosmology; from colossus.halo import concentration
cosmology.setCosmology("j", dict(flat=True, H0=67.2, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96)); mu = lambda y: np.log(1 + y) - y / (1 + y)
X = np.logspace(-2.3, 0.9, 260); xm = np.sqrt(X[1:] * X[:-1]); dx = np.diff(X)
def slos(m, cg, beta, a=0.1, b=1.0):
    """m(x): mass inside x R200c over M200c; returns the ring's rms line-of-sight velocity in units of sqrt(G M200 / R200)"""
    nu = 1 / (X * cg * (1 + X * cg) ** 2); f = nu * m(X) / X ** 2 * X ** (2 * beta); I = np.r_[np.cumsum((0.5 * (f[1:] + f[:-1]) * dx)[::-1])[::-1], 0.0]; ns = I * X ** (-2 * beta)          # nu sigma_r^2, truncated at 8 R200c
    R = np.linspace(a, b, 60); n = d = 0
    for r in R:
        k = xm > r; w = 2 * xm[k] / np.sqrt(xm[k] ** 2 - r ** 2) * dx[k]; n += r * float((w * (1 - beta * r ** 2 / xm[k] ** 2) * np.interp(xm[k], X, ns)).sum()); d += r * float((w * np.interp(xm[k], X, nu)).sum())
    return math.sqrt(n / d)
B = p["canonical|0.672"]; o = np.zeros((len(B), 3)); C2 = concentration.concentration(B[:, 1] * .672, "200c", 0.15, model="diemer19")
use = np.where((p["dec"] > -20) & (B[:, 1] > 10 ** 12.8))[0]; f35 = np.zeros(len(B))
for i in use:
    mb = lambda x, i=i: np.exp(np.interp(np.log(x * B[i, 2]), np.log(RR), np.log(p["prof"][i]))) / B[i, 1]; mn = lambda x, c=C2[i]: mu(c * x) / mu(c)
    f35[i] = math.log10(slos(mb, 3.5, 0) / slos(mn, 3.5, 0))
lm = np.log10(B[:, 1]); E = p["set"] == "eRASS1"
for a, b in ((13, 13.5), (13.5, 14), (14, 14.3), (14.3, 14.6), (14.6, 15.4)):
    q = np.where(E & (lm > a) & (lm < b) & (f35 != 0))[0]; k = q[:: max(1, len(q) // 12)]; t = []
    for cg, be in ((2, 0), (5, 0), (3.5, 0.3)): t.append(np.median([math.log10(slos(lambda x: np.exp(np.interp(np.log(x * B[i, 2]), np.log(RR), np.log(p["prof"][i]))) / B[i, 1], cg, be) / slos(lambda x: mu(C2[i] * x) / mu(C2[i]), cg, be)) for i in k]))
    h5 = np.median([np.exp(np.interp(np.log(.5 * B[i, 2]), np.log(RR), np.log(p["prof"][i]))) / B[i, 1] for i in k]); P(f"lg M200c {a} to {b} (n {len(q)}): lg sigma ratio form B / NFW, median {np.median(f35[q]):+.4f} (16-84 {np.percentile(f35[q], 16):+.4f} {np.percentile(f35[q], 84):+.4f}); galaxies c 2 / 5 / beta 0.3: {t[0]:+.4f} {t[1]:+.4f} {t[2]:+.4f}; M(<0.5 R200)/M200 form B {h5:.3f}, NFW {np.median(mu(C2[k] * .5) / mu(C2[k])):.3f}")
P("in dex of mass: divide by 0.3361"); np.savez(os.path.join(HERE, "cld05_jeans.npz"), f=f35); open(os.path.join(HERE, "cld05_jeans.out"), "w").write("\n".join(LOG) + "\n")
