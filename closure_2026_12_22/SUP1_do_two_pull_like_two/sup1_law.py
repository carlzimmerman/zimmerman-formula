"""SUP1 forecast 1 (FROZEN_CRITERIA.md section 5): lensing of two point masses under the law over the sum of each alone, by the flux of the extra pull through cylinders round the midpoint. -> law.npz, sup1_law.out"""
import os, sys, time, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_21", "GAP1_flip_in_the_speed_gap")); from gap1_lib import A0, Gk, KMS2, dsig_law
W = os.path.join(HERE, "..", "..", "_external_data", "sup1"); ED = np.array([100, 160, 250, 400, 630, 1000.]); RC = np.sqrt(ED[1:] * ED[:-1]); XS = np.concatenate([np.geomspace(a, b, 7)[1::2] for a, b in zip(ED[:-1], ED[1:])]); ring = lambda v: (v * XS ** 2).reshape(5, 3).sum(1) / (XS ** 2).reshape(5, 3).sum(1); DP = np.array([20, 60, 100, 150, 200, 250, 300.]); DL = np.array([0, 50, 100, 200, 400, 800, 1600.]); T0 = time.time(); L_ = []
def P(s): print(s, flush=True); L_.append(s)
def extra(x, y, z, pos, M, a0):
    g = np.zeros((3,) + np.broadcast(x, y, z).shape)
    for p, m in zip(pos, M): dx, dy, dz = x - p[0], y - p[1], z - p[2]; r3 = (dx * dx + dy * dy + dz * dz + 1.) ** 1.5; g -= Gk * m / r3 * np.stack(np.broadcast_arrays(dx, dy, dz))
    n = np.sqrt((g ** 2).sum(0)); return g * (np.sqrt(.25 + a0 / KMS2 / n) - .5)
def dsig(R, pos, M, a0, L, nphi=32, nz=121):
    """Msun/pc^2 round the axis; extra mass within |z| < L by Gauss, sides and caps, plus the point masses"""
    h = .03; X = np.concatenate([R * np.exp(-h), R, R * np.exp(h)]); ph = (np.arange(nphi) + .5) * 2 * np.pi / nphi; t = np.linspace(-1, 1, nz); z = L * np.sinh(5 * t) / np.sinh(5); wz = np.gradient(z)
    F = extra(X[:, None, None] * np.cos(ph)[None, :, None], X[:, None, None] * np.sin(ph)[None, :, None], z[None, None], pos, M, a0); side = ((F[0] * np.cos(ph)[None, :, None] + F[1] * np.sin(ph)[None, :, None]).mean(1) * wz).sum(1) * 2 * np.pi * X
    xg, wg = np.polynomial.legendre.leggauss(16); rr = X[:, None] * (xg + 1) / 2; cap = 0
    for sg in (1, -1): Fz = extra(rr[:, :, None] * np.cos(ph), rr[:, :, None] * np.sin(ph), sg * L, pos, M, a0)[2] * sg; cap = cap + (Fz.mean(2) * rr * wg).sum(1) * X / 2 * 2 * np.pi
    Mx = -(side + cap) / (4 * np.pi * Gk); n = len(R); lo, mid, hi = Mx[:n], Mx[n:2 * n], Mx[2 * n:]; b = sum(m * (R > np.hypot(p[0], p[1])) for p, m in zip(pos, M)); return ((mid + b) / (np.pi * R ** 2) - (hi - lo) / (np.pi * R ** 2 * (np.exp(2 * h) - np.exp(-2 * h)))) / 1e6
if __name__ == "__main__":
    out = {}; m0 = 1.3 * 10 ** 10.85
    for ft in A0:
        a = dsig(RC, [(0, 0, 0)], [m0], A0[ft], 1000.); b = dsig_law(m0, RC, A0[ft], 1000.); P(f"{ft}: one mass, flux over GAP1's table {np.round(a / b, 3)}"); a3 = dsig(RC, [(0, 0, 0)], [m0], A0[ft], 3000.); P(f"  the same with the cut at 3 Mpc in both {np.round(a3 / dsig_law(m0, RC, A0[ft], 3000.), 3)}"); q = dsig(RC, [(0, 0, 0)], [2 * m0], A0[ft], 1000.) / (2 * a); P(f"{ft}: two on one spot over twice one {np.round(q, 3)}")
        for Lc in (500., 1000., 3000.):
            Q = np.zeros((2, len(DP), len(DL), len(RC)))
            for i, dp in enumerate(DP):
                for j, dl in enumerate(DL): p1, p2 = (dp / 2, 0, dl / 2), (-dp / 2, 0, -dl / 2); L = Lc + dl / 2; Q[0, i, j] = ring(dsig(XS, [p1, p2], [m0, m0], A0[ft], L)); Q[1, i, j] = ring(dsig(XS, [p1], [m0], A0[ft], L) + dsig(XS, [p2], [m0], A0[ft], L))
            out[f"{ft}_{Lc:.0f}"] = Q
        P(f"{ft}: pair over sum, +- 1 Mpc, by distance across (rows) and ring, no depth:\n{np.round((out[ft + '_1000'][0] / out[ft + '_1000'][1])[:, 0], 3)}\n  150 kpc across, by depth {DL.astype(int).tolist()}:\n{np.round((out[ft + '_1000'][0] / out[ft + '_1000'][1])[3], 3)}")
    np.savez(os.path.join(W, "law.npz"), DP=DP, DL=DL, RC=RC, **out); P(f"{time.time() - T0:.0f} s"); open("sup1_law.out", "w").write("\n".join(L_) + "\n")
