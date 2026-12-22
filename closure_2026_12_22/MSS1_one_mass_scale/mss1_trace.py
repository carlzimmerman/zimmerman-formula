#!/usr/bin/env python3
"""MSS1, after the words, post hoc, sets none: why do hosts with an SDSS redshift (flag -1) need more than those with a DESI one? python3 -W ignore -B mss1_trace.py <old|new> -> mss1_trace_<tree>.out. RBS1's own measure() on each kind of host, all of them and those with no unmeasured bright target within 1 Mpc (RBS1 asks for 0.3). kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys; sys.dont_write_bytecode = True; import numpy as np; t = sys.argv[1]
from mss1_build import REPO, SR, X, C22, LANES, HERE, DG, FN
ROOT = dict(old=REPO, new=SR)[t]; sys.argv = ["x", "none"]; sys.path.insert(0, os.path.join(ROOT, C22, LANES[2])); import knd1_real as k; assert k.REPO_ == ROOT
from rbs1_core import measure, grade, sample; from astropy.io import fits; from scipy.spatial import cKDTree; O = []
def P(s): print(s, flush=True); O.append(s)
c, p = k.load(), k.table(); D = fits.open(os.path.join(X, DG, FN), memmap=True)[1].data; fl = np.array(D["Z_ASSIGNED_FLAG"]); ap = np.array(D["APP_MAG_R"], float); ra, de = (np.radians(np.array(D[n], float)) for n in ("RA", "DEC")); u = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]; h = p["h"]; f = fl[h]; sv = k.PR["S"]
S0 = sample(c, p); lone = np.flatnonzero(S0["ok"]); z = c["z"][h]; zz = np.linspace(0, .3, 3001); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); DA = np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * 299792.458 / 70 / (1 + z); un = np.flatnonzero((fl != 0) & (fl != -1)); T = cKDTree(u[un]); me = np.flatnonzero((fl == 0) | (fl == -1)); TM = cKDTree(u[me]); dirty = np.zeros(len(h), bool); part = np.full(len(h), np.nan)
for a in range(0, len(lone), 2000):
    s = lone[a:a + 2000]; r = 1. / DA[s]
    for i, x, y in zip(s, T.query_ball_point(u[h[s]], r, workers=2), TM.query_ball_point(u[h[s]], r, workers=2)): x = un[x]; dirty[i] = bool(np.any(ap[x] < ap[h[i]] + 1)); part[i] = len(x) / max(len(x) + len(y), 1)
P(f"MSS1 trace, masses {'as published' if t == 'old' else 'corrected'}. Post hoc, sets no word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
for nm, cc in (("red", True), ("blue", False)):
    a, b = (S0["ok"] & (S0["red"] == cc) & (f == v) for v in (0, -1)); ce = np.clip(((c["lm"][h] - 10.6) / .1 + 1e-9).astype(int), 0, 9) * 20 + (z / .02).astype(int); d = []; w = []
    for x in np.unique(ce[b]):
        i, j = a & (ce == x) & np.isfinite(sv), b & (ce == x) & np.isfinite(sv)
        if i.sum() > 4 and j.sum() > 0: d.append(sv[j].mean() - sv[i].mean()); w.append(1 / (sv[i].var() * (1 / i.sum() + 1 / j.sum())))
    P(f"{nm}: DESI redshift {a.sum():,}, SDSS redshift {b.sum():,}; median z {np.median(z[a]):.3f} / {np.median(z[b]):.3f}; a bright target without redshift within 1 Mpc {dirty[a].mean():.3f} / {dirty[b].mean():.3f}; share of targets within 1 Mpc without redshift {np.nanmean(part[a]):.3f} / {np.nanmean(part[b]):.3f}; central speed at equal mass and redshift, SDSS less DESI, {np.average(d, weights=w):+.3f} +- {np.sum(w) ** -.5:.3f} dex")
rs = (S0["red"][S0["ok"] & (f == 0)].mean(), S0["red"][S0["ok"] & (f == -1)].mean()); P(f"red share of the lone hosts {rs[0]:.3f} / {rs[1]:.3f}")
for nm, keep in (("all, DESI redshift", f == 0), ("all, SDSS redshift", f == -1), ("clean to 1 Mpc, both", ~dirty), ("clean to 1 Mpc, DESI redshift", (f == 0) & ~dirty), ("clean to 1 Mpc, SDSS redshift", (f == -1) & ~dirty), ("not clean, both", dirty)):
    S = sample(c, p, keep=keep); m = measure(S, 200, np.random.default_rng(1)); r = []
    for ft in ("canonical", "alt"): a, b, x, _ = grade(m, ft); q = lambda v: f"{v[0]:.2f} [{np.percentile(v[1:], 2.5):.2f}, {np.percentile(v[1:], 97.5):.2f}]"; r.append(f"[{ft}] N red {q(a)}, blue {q(b)}, X {q(x)}")
    rr = S["red"][S["i"]]; P(f"{nm}: pairs {rr.sum():,} / {(~rr).sum():,}; " + "; ".join(r))
open(os.path.join(HERE, f"mss1_trace_{t}.out"), "w").write("\n".join(O) + "\n")
