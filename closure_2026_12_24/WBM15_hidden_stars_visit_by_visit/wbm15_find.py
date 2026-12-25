#!/usr/bin/env python3
"""WBM15, the finder: which stars run on a bent path?
Per star: fit 5, 7 and 9 numbers (straight; steady bend; changing bend). Error per visit sqrt(stated^2 + x^2), x from the star's own scatter around the 9-number path (chi square = visits - 9; x = 0 if it is below that).
D1 = fall of chi square from 5 to 7, D2 = from 7 to 9, both turned into the chi square of 2 freedoms with the same chance (the scatter was measured from visits - 9 numbers).
Chance: the left-over of the 9-number path, signs turned at random block by block (a block: visits less than 4 days apart), 400 times: what noise like this star's own gives.   Drop-one: smallest D1 with any one block left out.
python3 -B wbm15_find.py fake gauss|rough|plant NPROC      positions made up on the real visits; the real ones stay shut
python3 -B wbm15_find.py real NPROC                         -> _external_data/wbm15/found.npz (no summary printed but the gate)"""
import os, sys
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k_] = "1"
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from wbm15_geo import design, solve, OUT, ROOT
NF, GAP, LINE = 400, 4 / 365.25, 13.816; QG = np.geomspace(.2, 400, 60)


def fit(A, y, sig):
    with np.errstate(all="ignore"): q, r = np.linalg.qr(A / sig[:, None]); z = y / sig; c = q.T @ z; b = np.linalg.solve(r, c); return b, max(float(z @ z - c @ c), 0.), q, r


def star(a):
    """x, chi square of 9 (stated errors), D1, D2 (equivalents), bend, its errors, change of bend, straight motion, smallest D1 without one block, freedoms, blocks, parallax, and how many sign turns pass each of 60 steps (QG)"""
    t, th, fw, s, y, seed = a; n = len(t); nu = n - 9
    if n < 20 or not np.isfinite(y).all(): return None
    A = design(t, th, fw); c0 = fit(A, y, s)[1]; x = 0.
    if c0 > nu:
        lo, hi = 0., np.sqrt(c0 / nu) * np.max(s) * 1.5
        for _ in range(24): m = (lo + hi) / 2; lo, hi = (m, hi) if fit(A, y, np.hypot(s, m))[1] > nu else (lo, m)
        x = (lo + hi) / 2
    sig = np.hypot(s, x); eq = lambda D: nu * np.log1p(max(D, 0) / nu); b5, c5, _, _ = fit(A[:, :5], y, sig); b7, c7, q7, r7 = fit(A[:, :7], y, sig); b9, c9, q9, r9 = fit(A, y, sig); C7 = np.linalg.inv(r7); C7 = C7 @ C7.T; W, _ = solve(A[:, :7], sig); Wg = W[5:7]; I = np.linalg.inv(C7[5:7, 5:7]); C9 = np.linalg.inv(r9); C9 = C9 @ C9.T
    blk = np.r_[0, np.cumsum(np.diff(t) > GAP)]; h = np.clip((q9 ** 2).sum(1), 0, .95); left = (y - A @ b9) / np.sqrt(1 - h); part = np.stack([np.bincount(blk, w * left) for w in Wg], 1); g = np.random.default_rng([15, seed]); Q = (g.integers(0, 2, (NF, len(part))) * 2 - 1) @ part; Q = np.einsum("ki,ij,kj->k", Q, I, Q); low = eq(c5 - c7)
    if low > 9:                                                      # only stars that may matter
        for k in range(blk[-1] + 1):
            m = blk != k
            if m.sum() >= 20: low = min(low, eq(fit(A[m, :5], y[m], sig[m])[1] - fit(A[m, :7], y[m], sig[m])[1]))
    return [x, c0, eq(c5 - c7), eq(c7 - c9), *b7[5:7], C7[5, 5], C7[5, 6], C7[6, 6], *b9[7:9], *b5[2:4], low, nu, blk[-1] + 1, b5[4], *(Q[:, None] > QG).sum(0)]


NAMES = "x chi9 D1 D2 ga gd Caa Cad Cdd ja jd mua mud low nu blocks plx".split() + ["q%d" % i for i in range(60)]


def run(G, y, np_, sel=None):
    off = G["off"]; idx = np.arange(len(off) - 1) if sel is None else sel
    with mp.get_context("fork").Pool(np_) as p: R = p.map(star, [(*(G[k][off[i]:off[i + 1]].copy() for k in ("t", "th", "fw", "s")), y[off[i]:off[i + 1]].copy(), int(i)) for i in idx], chunksize=100)
    M = np.full((len(off) - 1, len(NAMES)), np.nan); [M.__setitem__(i, r) for i, r in zip(idx, R) if r is not None]; return dict(zip(NAMES, M.T))


def bins(G, sid, pair_at):
    mag = np.array([np.nanmedian(G["g"][a:b]) for a, b in zip(G["off"][:-1], G["off"][1:])]); u = np.isin(np.arange(len(sid)), pair_at); return np.digitize(mag, np.quantile(mag[u], np.linspace(0, 1, 11)[1:-1])), u, mag


def level(F, b, u):
    """noise factor of ten brightness bins: middle D over the middle chance value"""
    out = {}
    for n in ("D1", "D2"): k = np.array([np.nanmedian(F[n][u & (b == i)]) / (2 * np.log(2)) for i in range(10)]); out[n] = F[n] / k[b]; out["k" + n] = k
    return out


def chance(F, b, u, lines=(13.816, 20, 30, 50, 100)):
    """share of noise-only stars over each line, from the sign turns: per brightness bin, scaled so that their middle is that of noise (as the real D1 are)"""
    T = np.stack([F["q%d" % i] for i in range(60)], 1); S = np.full((10, len(lines)), np.nan)
    for i in range(10):
        c = np.nansum(T[u & (b == i)], 0); tot = NF * (u & (b == i) & np.isfinite(F["D1"])).sum(); c = c / tot; mid = np.exp(np.interp(-.5, -c, np.log(QG))); S[i] = np.interp(np.log(np.array(lines) * mid / (2 * np.log(2))), np.log(QG), c)
    return S


if __name__ == "__main__":
    G = dict(np.load(os.path.join(OUT, "geometry.npz"))); P = dict(np.load(os.path.join(OUT, "plan.npz"))); at = P["at"]; have = (at >= 0).all(1); b, u, mag = bins(G, P["sid"], at[at >= 0]); n = np.diff(G["off"]); who = np.repeat(np.arange(len(n)), n); x = np.nan_to_num(P["x"])[who]
    if sys.argv[1] == "fake":
        g = np.random.default_rng(77); N = len(who); e = g.normal(size=N); kind = sys.argv[2]; sig = np.hypot(G["s"], x)
        if kind != "gauss":                                      # a third of the noise power shared by visits less than 4 days apart, the rest with fat tails (Student, 4 freedoms)
            new = np.r_[True, (np.diff(who) != 0) | (np.diff(G["t"]) > GAP)]; bl = np.cumsum(new) - 1; e = np.sqrt(2 / 3) * g.standard_t(4, N) / np.sqrt(2) + np.sqrt(1 / 3) * (g.standard_t(4, bl[-1] + 1) / np.sqrt(2))[bl]
        y = e * sig * 1.1; pl = np.zeros(len(n), bool)
        if kind == "plant":
            pl[g.choice(np.flatnonzero(u), 1000, replace=False)] = True; ph = g.random(len(n)) * 2 * np.pi; size = 5 * np.sqrt(np.trace(P["Cg"], axis1=1, axis2=2) / 2) * 1.1; y = y + np.where(pl[who], size[who] * G["t"] ** 2 / 2 * (np.cos(ph)[who] * np.sin(G["th"]) + np.sin(ph)[who] * np.cos(G["th"])), 0)
        F = run(G, y, int(sys.argv[3])); K = level(F, b, u); D = K["D1"]; m = u & ~pl; k = K["kD1"][b]; fl = chance(F, b, u & ~pl)[:, :3].mean(0); pr = D[at][have]; bl2 = pl[at][have]
        print("%s: noise factors by brightness %.2f to %.2f; stars over 13.8: %.5f (chance 0.00100), over 20: %.5f, over 30: %.5f; sign turns say %s; pairs over 13.8 %.4f; change of bend over 13.8 %.5f" % (kind, K["kD1"].min(), K["kD1"].max(), (D[m] > LINE).mean(), (D[m] > 20).mean(), (D[m] > 30).mean(), np.round(fl, 5), (pr[~bl2.any(1)].max(1) > LINE).mean(), (K["D2"][m] > LINE).mean()))
        a, c = F["ga"], F["gd"]; q = [at[have][:, j] for j in (0, 1)]; w = [np.stack([a[i], c[i]], 1) / np.sqrt((F["Caa"][i] + F["Cdd"][i]) / 2 * K["kD1"][b[i]])[:, None] for i in q]; ok = (np.hypot(*w[0].T) < 4) & (np.hypot(*w[1].T) < 4); z = (w[0] * w[1]).sum(1)[ok] / 2; print("   bends of the two stars of a pair alike: %.4f +- %.4f (0 if nothing is shared)" % (z.mean(), z.std() / np.sqrt(ok.sum())))
        if pl.any(): s = np.hypot(F["ga"], F["gd"])[pl] / size[pl]; print("   planted bends of 5 errors: over the line %.3f, size back at %.3f; still over 9.2 with any one block left out %.3f" % ((D[pl] > LINE).mean(), np.median(s), (F["low"][pl] / k[pl] > 9.21).mean()))
    else:
        y = np.load(os.path.join(OUT, "positions.npz"))["w"]; F = run(G, y, int(sys.argv[2])); np.savez(os.path.join(OUT, "found.npz"), sid=P["sid"], bin=b, used=u, mag=mag, **F); print("stars fitted %d of %d" % (np.isfinite(F["D1"][u]).sum(), u.sum()))
