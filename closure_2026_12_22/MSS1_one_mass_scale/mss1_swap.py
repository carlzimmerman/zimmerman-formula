#!/usr/bin/env python3
"""MSS1, after the words, post hoc, sets none: is the extra need of the corrected SDSS-redshift hosts a matter of which catalogue weighed them? Galaxies that have both numbers and a DESI redshift are given Wisconsin's number plus this lane's shift, exactly as if DESI had missed them, and RBS1's own measure() runs on them. python3 -W ignore -B mss1_swap.py -> mss1_swap.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys; sys.dont_write_bytecode = True; import numpy as np
from mss1_build import REPO, SR, X, C22, LANES, HERE, DG, FN, U
sys.argv = ["x", "none"]; sys.path.insert(0, os.path.join(SR, C22, LANES[2])); import knd1_real as k; assert k.REPO_ == SR
import rbs1_lib as rl; from rbs1_core import measure, grade, sample; from astropy.io import fits; from scipy.spatial import cKDTree; O = []
def P(s): print(s, flush=True); O.append(s)
D = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; ra, de, z, lm = (np.array(D[n], float) for n in ("RA", "DEC", "Z", "LOGMSTAR")); q = np.array(D["QUIESCENT"]).astype(bool); fl = np.array(D["Z_ASSIGNED_FLAG"]); w = fits.open(os.path.join(REPO, "..", "_external_data", "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz"))[1].data; wm, wz = np.array(w["MSTELLAR_MEDIAN"], float), np.array(w["Z"], float); g = (wm > 10) & (wz > .005) & (wz < .27); wm, wz = wm[g], wz[g]
s = np.flatnonzero((fl == 0) & (z > .02) & (z < .25) & (lm > 9.5)); e, i = cKDTree(U(np.array(w["RA"], float)[g], np.array(w["DEC"], float)[g])).query(U(ra[s], de[s])); m = (e * 206265 < 1.5) & (np.abs(wz[i] - z[s]) < .002); s, i = s[m], i[m]; sw = lm.copy(); both = np.zeros(len(lm), bool); both[s] = True
for c in (True, False):          # the shift of mss1_build.py, same fit
    t = q[s] == c; A = lambda M, Z: np.c_[np.ones(len(M)), M - 11, Z - .1, (M - 11) ** 2]; a, y = A(wm[i[t]], z[s[t]]), lm[s[t]] - wm[i[t]]; u = np.ones(len(y), bool)
    for _ in range(10): B = np.linalg.lstsq(a[u], y[u], rcond=None)[0]; r = y - a @ B; sd = 1.4826 * np.median(np.abs(r[u] - np.median(r[u]))); u = np.abs(r) < 4 * sd
    M = wm[i[t]]; sw[s[t]] = M + a[:, [0, 1, 2]] @ B[:3] + B[3] * (np.clip(M, 10, 12) - 11) ** 2
P("MSS1 swap. Post hoc, sets no word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); c1, p1 = k.load(), k.table(); c2 = dict(rl.catalogue()); new = c2["lm"]; assert np.array_equal(new[fl == 0], lm[fl == 0]); c2["lm"] = np.where(both, sw, new); p2 = rl.pairs(c2); Sv = np.full(len(lm), np.nan); Sv[p1["h"]] = k.PR["S"]; R = {}
for nm, c, p, kp in (("DESI redshift, both numbers known, DESI's mass", c1, p1, both), ("the same kind of galaxies, Wisconsin's mass plus the shift", c2, p2, both), ("SDSS redshift, Wisconsin's mass plus the shift", c1, p1, fl == -1)):
    S = sample(c, p, keep=kp[p["h"]]); m = measure(S, 200, np.random.default_rng(1)); r = []; R[nm] = (S, p["h"])
    for ft in ("canonical", "alt"): a, b, x, _ = grade(m, ft); f = lambda v: f"{v[0]:.2f} [{np.percentile(v[1:], 2.5):.2f}, {np.percentile(v[1:], 97.5):.2f}]"; r.append(f"[{ft}] N red {f(a)}, blue {f(b)}, X {f(x)}")
    rr = S["red"][S["i"]]; P(f"{nm}: hosts {(S['ok'] & S['red']).sum():,} / {(S['ok'] & ~S['red']).sum():,}, pairs {rr.sum():,} / {(~rr).sum():,}; " + "; ".join(r))
K = list(R); base = R[K[0]]
for nm in K[1:]:
    for col, cc in (("red", True), ("blue", False)):
        v = []
        for S, h in (base, R[nm]): o = S["ok"] & (S["red"] == cc) & np.isfinite(Sv[h]); ce = np.clip(((S["lm"] - 10.6) / .1 + 1e-9).astype(int), 0, 9) * 20 + (S["z"] / .02).astype(int); v.append((ce[o], Sv[h][o]))
        d, wt = [], []
        for x in np.unique(v[1][0]):
            a, b = v[0][1][v[0][0] == x], v[1][1][v[1][0] == x]
            if len(a) > 4 and len(b) > 0: d.append(b.mean() - a.mean()); wt.append(1 / (a.var() * (1 / len(a) + 1 / len(b))))
        P(f"central speed at equal mass and redshift, {col}: '{nm}' less '{K[0]}' {np.average(d, weights=wt):+.3f} +- {np.sum(wt) ** -.5:.3f} dex")
open(os.path.join(HERE, "mss1_swap.out"), "w").write("\n".join(O) + "\n")
