#!/usr/bin/env python3
"""WBM15, added after the count (no vote, see DEPARTURES): is a bend found in one half of a star's visits there in the other half too?   python3 -B wbm15_half.py -> wbm15_half.out
Blocks (visits less than 4 days apart) go in turn to half A and half B. Bend of each half from its own 7-number fit, extra error as found from all visits.
Chosen on A alone (D_A over a line), read on B alone: mean of (bend B along bend A) over (bend A)^2, weighted; 0 = chance, near 1 = real. Then the same with A and B swapped.
Second half of the test: the same with the partner's half B (what the two stars of a pair share)."""
import sys
from wbm15_count import *
from wbm15_find import design, GAP
import multiprocessing as mp
K = W.level(F, F["bin"], F["used"]); kf = K["kD1"][F["bin"]]


def one(i):
    a, b = G["off"][i], G["off"][i + 1]; t, th, fw, s, y = G["t"][a:b], G["th"][a:b], G["fw"][a:b], G["s"][a:b], Y[a:b]; h = np.r_[0, np.cumsum(np.diff(t) > GAP)] % 2; s = np.hypot(s, F["x"][i]) * np.sqrt(kf[i]); o = []
    for k in (0, 1):
        m = h == k
        if m.sum() < 15: return [np.nan] * 12
        A = design(t[m], th[m], fw[m])[:, :7] / s[m][:, None]; C = np.linalg.inv(A.T @ A); g = (C @ A.T @ (y[m] / s[m]))[5:7]; c = C[5:7, 5:7]; o += [*g, c[0, 0], c[0, 1], c[1, 1], g @ np.linalg.solve(c, g)]
    return o


def read(H, sel, other=None):
    """bend in the other half over bend in the choosing half"""
    n = d = 0; N = []
    for a, b in ((0, 6), (6, 0)):
        q = H if other is None else H[other]; m = sel(H[:, a + 5]) & np.isfinite(H[:, 0]) & np.isfinite(q[:, 0]); g, u = H[m][:, a:a + 2], q[m][:, b:b + 2]; w = 2 / (q[m][:, b + 2] + q[m][:, b + 4]); N.append(np.stack([w * (g * u).sum(1), w * (g * g).sum(1)], 1))
    N = np.concatenate(N); g = np.random.default_rng(2).integers(0, len(N), (2000, len(N))); r = N[:, 0].sum() / N[:, 1].sum(); return r, (N[g][:, :, 0].sum(1) / N[g][:, :, 1].sum(1)).std(), len(N)


if __name__ == "__main__":
    Y = np.load(os.path.join(O, "positions.npz"))["w"]
    with mp.get_context("fork").Pool(3) as p: H = np.array(p.map(one, range(len(G["off"]) - 1), chunksize=200))
    np.save(os.path.join(O, "half.npy"), H); v = np.full(len(H), np.nan); v[A2[:, 0]] = VREAL; v[A2[:, 1]] = VREAL; mate = np.full(len(H), -1); mate[A2[:, 0]], mate[A2[:, 1]] = A2[:, 1], A2[:, 0]; used = np.isfinite(v); H[~used] = np.nan
    for lab, lo, hi in (("D of one half over 13.8", 13.8, 1e9), ("9.2 to 13.8", 9.2, 13.8), ("6 to 9.2", 6, 9.2), ("under 2", 0, 2)):
        for who, m in (("all stars", used), ("stars of fast pairs", v > 1.2), ("stars of slow pairs", v < .8)): r = read(H, lambda D: (D > lo) & (D <= hi) & m); print("%-26s %-20s cases %5d: the other half shows %.2f +- %.2f of the bend" % (lab, who, r[2], r[0], r[1]))
    r = read(H, lambda D: (D > 9.2) & used, mate); print("the partner's other half, D over 9.2: %.3f +- %.3f (shared by the two stars), cases %d" % r)
    # mean square bend shared by the two halves, in units of the bend's own error squared: hidden bends too small to be seen one by one
    e = lambda m: (lambda x: "%.4f +- %.4f (%d stars)" % (x.mean() * 1e4, x.std() / len(x) ** .5 * 1e4, len(x)))(np.clip((H[m][:, 0] * H[m][:, 6] + H[m][:, 1] * H[m][:, 7]) / 2, -.02, .02)); below = (H[:, 5] < 9.2) & (H[:, 11] < 9.2)
    for who, m in (("fast pairs", (v > 1.2) & below), ("speed 0.8 to 1.2", (v > .8) & (v < 1.2) & below), ("slow pairs", (v < .8) & below)): print("bends too small to be seen one by one, mean product of the two halves (1e-4 (mas/yr2)^2), %-18s %s" % (who, e(m)))
