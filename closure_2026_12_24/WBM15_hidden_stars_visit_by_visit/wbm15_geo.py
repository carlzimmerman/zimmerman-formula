#!/usr/bin/env python3
"""WBM15 step 2: for every star, what its own visits can measure (times, scan angles, parallax factors and stated errors only; no position is opened).
Paths: 5 numbers (place, straight motion, parallax); 7 (with a steady bend); 9 (with a changing bend). Errors per visit: sqrt(stated^2 + x^2), one x per star so that the motion's error is the catalogue's own.
python3 -B wbm15_geo.py NPROC   -> _external_data/wbm15/plan.npz: per star x, error matrices of bend and change of bend; per visit the weights that turn positions into them"""
import os, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); OUT = os.path.join(ROOT, "_external_data/wbm15"); YRS = 5.5


def design(t, th, fw):
    s, c = np.sin(th), np.cos(th); return np.stack([s, c, t * s, t * c, fw, t * t / 2 * s, t * t / 2 * c, t ** 3 / 6 * s, t ** 3 / 6 * c], 1)


def solve(A, sig):
    """rows that turn positions into parameters, and their error matrix"""
    with np.errstate(all="ignore"): q, r = np.linalg.qr(A / sig[:, None]); ri = np.linalg.inv(r); return ri @ q.T / sig, ri @ ri.T


def one(a):
    t, th, fw, s, want = a; A = design(t, th, fw); n = len(t)
    if n < 20 or not np.isfinite(A).all(): return None
    er = lambda x: np.sqrt(np.trace(solve(A[:, :5], np.hypot(s, x))[1][2:4, 2:4]) / 2); lo, hi = 0., 3 * want * YRS * np.sqrt(n)
    if not np.isfinite(want) or er(0) >= want: x = 0.
    else:
        for _ in range(22): m = (lo + hi) / 2; lo, hi = (m, hi) if er(m) < want else (lo, m)
        x = (lo + hi) / 2
    sig = np.hypot(s, x); P = {k: solve(A[:, :k], sig) for k in (5, 7, 9)}; return x, er(0), P[5][0], P[7][0][5:7], P[7][1][5:7, 5:7], P[9][0][7:9], P[9][1][7:9, 7:9]


if __name__ == "__main__":
    G = dict(np.load(os.path.join(OUT, "geometry.npz"))); S = np.load(os.path.join(ROOT, "_external_data/wbm11/stars.npz")); Z = np.load(os.path.join(ROOT, "_external_data/wbm_shared/pairs.npz")); ids = np.stack([Z["U_main|source_id" + n] for n in "12"], 1); pe = np.stack([np.sqrt((S["U|pmra_error" + n] ** 2 + S["U|pmdec_error" + n] ** 2) / 2) for n in "12"], 1)
    sid, off = G["sid"], G["off"]; at = np.searchsorted(sid, ids); at = np.where(sid[np.minimum(at, len(sid) - 1)] == ids, at, -1); want = np.full(len(sid), np.nan); want[at[at >= 0]] = pe[at >= 0]
    with mp.get_context("fork").Pool(int(sys.argv[1])) as p: R = p.map(one, [(*(G[k][off[i]:off[i + 1]].copy() for k in ("t", "th", "fw", "s")), want[i]) for i in range(len(sid))], chunksize=100)
    ok = np.array([r is not None for r in R]); nv = np.diff(off); x, e0 = (np.array([r[k] if r else np.nan for r in R]) for k in (0, 1)); fl = lambda k, m: np.concatenate([r[k] if r else np.zeros((m, n)) for r, n in zip(R, nv)], 1); co = lambda k: np.array([r[k] if r else np.full((2, 2), np.nan) for r in R])
    np.savez(os.path.join(OUT, "plan.npz"), sid=sid, off=off, at=at, ok=ok, x=x, e0=e0, want=want, W5=fl(2, 5), Wg=fl(3, 2), Wj=fl(5, 2), Cg=co(4), Cj=co(6)); g = G["g"]; mag = np.array([np.nanmedian(g[a:b]) for a, b in zip(off[:-1], off[1:])]); er = np.sqrt(np.trace(co(4), axis1=1, axis2=2) / 2); u = np.isfinite(want) & ok
    print("stars in our pairs %d, too few visits %d; pairs with both stars %d of %d" % (np.isfinite(want).sum(), (np.isfinite(want) & ~ok).sum(), ((at >= 0) & ok[at]).all(1).sum(), len(at))); print("   G        stars  stated error a visit  added x   motion error   bend error (mas/yr^2)   change-of-bend error (mas/yr^3)")
    ej = np.sqrt(np.trace(co(6), axis1=1, axis2=2) / 2); sv = np.array([np.median(G["s"][a:b]) for a, b in zip(off[:-1], off[1:])])
    for a, b in zip((4, 9, 11, 12, 13, 14, 15, 16, 17), (9, 11, 12, 13, 14, 15, 16, 17, 19)): m = u & (mag >= a) & (mag < b); print("  %2d to %2d  %5d  %.3f  %.3f  %.4f  %.4f  %.4f" % (a, b, m.sum(), *(np.median(v[m]) for v in (sv, x, want, er, ej))))
