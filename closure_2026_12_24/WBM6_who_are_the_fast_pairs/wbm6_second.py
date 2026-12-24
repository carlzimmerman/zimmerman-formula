#!/usr/bin/env python3
"""WBM6, a recount of part A's main signs by the checker: own matching, plain limits, none of the lane's code (only the paths of the star tables are shared). After the word was read; no vote.
  python3 -B wbm6_second.py     -> wbm6_second.out (by redirect).  Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import os
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact
R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, os.path.join(R, "closure_2026_12_23", "WBJ4_hidden_share_from_motion_changes"))
import wbj4 as C4  # noqa: E402
z = np.load(os.path.join(R, "_external_data/wbm_shared/pairs.npz")); T = fits.getdata(os.path.join(R, "_external_data/dr4zx1_inputs/asx1_t2b_asa.fits")); tid = np.asarray(T["source_id"], np.int64); to = np.argsort(tid)
for s, nm in (("U", "near"), ("R", "far")):
    g = lambda k: z[f"{s}_main|{k}"]; S = np.load(os.path.join(C4.W.EXT[s], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); ids = np.stack([g("source_id1"), g("source_id2")], 1)
    f = lambda c: S[c][o[np.searchsorted(sid[o], ids)]].astype(float); j = to[np.searchsorted(tid[to], ids)]; assert np.all(tid[j] == ids); h = np.asarray(T["ipd_gof_harmonic_amplitude"], float)[j]
    M = g("M1_msun") + g("M2_msun"); u = g("v_perp_kms") / (29.7847 * np.sqrt(M / (g("sep_kAU") * 1e3))); r, G, C = f("ruwe"), f("phot_g_mean_mag"), f("bp_rp"); fast = u > 1.2; slow = np.flatnonzero(u < .8)
    X = np.c_[G.min(1) / .5, G.max(1) / .5, np.log(g("sep_kAU")) / .2, g("d_pc") / (25 if s == "U" else 50), np.log(M) / .15]; w = slow[cKDTree(X[slow]).query(X[fast], k=4)[1].ravel()]; print(f"== {nm}: {len(u)} pairs, {fast.sum()} fast, 4 slow twins each")
    for lim in (1.05, 1.1, 1.2):
        b = r > lim; a = b.any(1); both = int((b.all(1) & fast).sum()); print(f"RUWE > {lim}: fast {a[fast].mean():.3f}, twins {a[w].mean():.3f}; one star of the pair {int((a & fast).sum()) - both}, both {both} (by chance {b[fast, 0].mean() * b[fast, 1].mean() * fast.sum():.1f}); p against all slow pairs {fisher_exact([[a[fast].sum(), (~a[fast]).sum()], [a[slow].sum(), (~a[slow]).sum()]])[1]:.0e}")
    k = np.digitize(u, [.2, .4, .6, .8, 1, 1.2, 1.4, 1.8]); a = (r > 1.1).any(1); print("share with RUWE > 1.1 by speed (0-.2, .2-.4, .4-.6, .6-.8, .8-1, 1-1.2, 1.2-1.4, 1.4-1.8, above):", " ".join(f"{a[k == i].mean():.3f}" for i in range(9)))
    top = np.quantile(h[slow], .98); one = fast & ((r > 1.1).sum(1) == 1); q = np.argmax(r[one], 1); i = np.flatnonzero(one); print(f"image shape (ipd harmonic amplitude above {top:.3f}, the top 2 per cent of stars in slow pairs): disturbed star {(h[i, q] > top).mean():.3f}, its partner {(h[i, 1 - q] > top).mean():.3f}, of {len(i)}")
    a2 = (h > top).any(1); print(f"   any fast pair {a2[fast].mean():.3f}, twins {a2[w].mean():.3f}; fast without a RUWE sign {a2[fast & ~a].mean():.3f}, such twins {a2[w][~a[w]].mean():.3f}")
    MG = G - 5 * np.log10(g("d_pc") / 10)[:, None]; c = C.ravel(); m = MG.ravel(); ok = np.isfinite(c); t = cKDTree(c[ok][:, None]); L = np.full(len(c), np.nan); L[ok] = m[ok] - np.median(m[ok][t.query(c[ok][:, None], k=301)[1]], 1); L = L.reshape(MG.shape)
    e = L[i, q] - L[i, 1 - q]; e = e[np.isfinite(e)]; print(f"   disturbed star minus partner, magnitudes off the middle at its colour: {np.median(e):+.3f} +- {1.25 * e.std() / np.sqrt(len(e)):.3f} (negative = too bright)")
