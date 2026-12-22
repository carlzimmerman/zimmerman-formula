#!/usr/bin/env python3
"""MSS1, after the words, post hoc, sets none: does DESI miss lone hosts more often where targets crowd its fibres (a fibre reaches about 1.4 arcmin), and does crowding alone raise the need? python3 -W ignore -B mss1_crowd.py -> mss1_crowd.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys; sys.dont_write_bytecode = True; import numpy as np
from mss1_build import SR, X, C22, LANES, HERE, DG, FN, U
sys.argv = ["x", "none"]; sys.path.insert(0, os.path.join(SR, C22, LANES[2])); import knd1_real as k; assert k.REPO_ == SR
from rbs1_core import measure, grade, sample; from astropy.io import fits; from scipy.spatial import cKDTree; O = []
def P(s): print(s, flush=True); O.append(s)
D = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; u = U(np.array(D["RA"], float), np.array(D["DEC"], float)); fl = np.array(D["Z_ASSIGNED_FLAG"]); c, p = k.load(), k.table(); h = p["h"]; S = sample(c, p); lone = np.flatnonzero(S["ok"]); am = np.pi / 180 / 60; T = cKDTree(u); n = np.zeros(len(h)); n[lone] = T.query_ball_point(u[h[lone]], 3 * am, return_length=True) - 1; f = fl[h]
P("MSS1 crowd, corrected masses. Post hoc, sets no word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); ce = np.clip(((c["lm"][h] - 10.6) / .1 + 1e-9).astype(int), 0, 9) * 20 + (c["z"][h] / .02).astype(int)
for nm, cc in (("red", True), ("blue", False)):
    o = S["ok"] & (S["red"] == cc); q = np.quantile(n[o], [0, .25, .5, .75, 1]); q = np.unique(q); r = []
    for a, b in zip(q[:-1], q[1:]): t = o & (n >= a) & ((n < b) if b < q[-1] else (n <= b)); x = f[t] == -1; r.append(f"{a:.0f} to {b:.0f}: {x.mean():.3f} +- {(x.mean() * (1 - x.mean()) / len(x)) ** .5:.3f}")
    d = [n[o & (f == -1) & (ce == x)].mean() - n[o & (f == 0) & (ce == x)].mean() for x in np.unique(ce[o & (f == -1)]) if (o & (f == 0) & (ce == x)).sum() > 9]; w = [(o & (f == -1) & (ce == x)).sum() for x in np.unique(ce[o & (f == -1)]) if (o & (f == 0) & (ce == x)).sum() > 9]
    P(f"{nm}: share of lone hosts without a DESI redshift, by number of targets within 3 arcmin: " + "; ".join(r) + f". Targets at equal mass and redshift, SDSS less DESI redshift: {np.average(d, weights=w):+.2f} on {n[o & (f == 0)].mean():.2f}")
np0 = np.bincount(S["i"], minlength=len(h)); md = np.median(n[S["ok"]])
for nm, keep in (("DESI redshift, fewer targets than the median", (f == 0) & (n < md)), ("DESI redshift, median or more", (f == 0) & (n >= md)), ("SDSS redshift, fewer", (f == -1) & (n < md)), ("SDSS redshift, median or more", (f == -1) & (n >= md))):
    Q = sample(c, p, keep=keep); m = measure(Q, 200, np.random.default_rng(1)); r = []
    for ft in ("canonical", "alt"): a, b, x, _ = grade(m, ft); g = lambda v: f"{v[0]:.2f} [{np.percentile(v[1:], 2.5):.2f}, {np.percentile(v[1:], 97.5):.2f}]"; r.append(f"[{ft}] N red {g(a)}, blue {g(b)}")
    o = Q["ok"] & Q["red"]; P(f"{nm}: red hosts {o.sum():,}, pairs per red host {np0[o].mean():.2f}; " + "; ".join(r))
open(os.path.join(HERE, "mss1_crowd.out"), "w").write("\n".join(O) + "\n")
