#!/usr/bin/env python3
"""KLP1 second path (FROZEN_CRITERIA section 6): written independently of klp1_core.py / klp1_lp.py.
- Responses from the lane's own derivation: rho_ph = -div[(nu - 1) g_N] / (4 pi G); the l = 2 interior expansion
  Phi_2 = -G r^2 P2(mu) int rho_ph P2(mu') / r'^3 d^3r' and Phi = (Q2 / 3) r^2 P2(mu) give, after one integration by parts,
  Q2 = (9/4) int int (nu - 1)(|g_N|) / r [ g (1 - 3 mu^2) - yNe (3 mu - 5 mu^3) ] du dmu   (units a0 / r_M, u = ln r),
  with g = r^-2, |g_N|^2 = g^2 + yNe^2 - 2 g yNe mu (mu measured from the external field direction).
  Monopole at x: 0.5 int (nu - 1) g_N,r dmu with g_N,r = -x^-2 + yNe mu. Binary force ratio: gamma_avg - 1 = -x^2 x monopole.
- Quadrature: Gauss-Legendre panels in ln r on [1e-8, 1e6] (160 panels x 8 nodes), 256 Gauss-Legendre nodes in mu (Sun);
  128 nodes in mu (monopole, binaries).
- Discretisation: nodes shifted by half a step (log10 y = -4 + (j + 1/2) / 16), the same tails as the frozen criteria.
- Programme in increments d_j = v_j - v_{j+1} >= 0 (v_last = d_last), solved with HiGHS interior point.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B klp1_second.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import linprog, brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

GMS = 6.67430e-11 * 1.98892e30
AU = 1.495978707e11
A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}
GE = 1.778e-10
LINE = 5.2e-27
BM, BS = 1.4e-15, 7.0e-15
RM, RS = 1.5237 * AU, 9.5826 * AU


class Nodes:
    def __init__(self, per_dex=16, shift=0.5):
        self.l = np.log(10.0) * (-4 + (np.arange(int(13 * per_dex)) + shift) / per_dex)
        self.y = np.exp(self.l); self.n = self.y.size; self.h = self.l[1] - self.l[0]

    def basis_sum(self, y, wt):
        """vector over nodes: sum over points of wt * phi_j(y)"""
        ly = np.log(np.maximum(y, 1e-300)).ravel(); wt = np.broadcast_to(wt, y.shape).ravel()
        pos = (ly - self.l[0]) / self.h
        out = np.zeros(self.n)
        below = pos < 0
        out[0] += np.sum(wt[below] * np.exp(-0.5 * (ly[below] - self.l[0])))
        above = pos >= self.n - 1
        out[-1] += np.sum(wt[above] * np.clip(1 - (ly[above] - self.l[-1]) / self.h, 0, None))
        mid = ~(below | above)
        i = pos[mid].astype(int); f = pos[mid] - i
        np.add.at(out, i, wt[mid] * (1 - f)); np.add.at(out, i + 1, wt[mid] * f)
        return out

    def at(self, y):
        r = np.zeros(self.n); pos = (math.log(y) - self.l[0]) / self.h; i = int(math.floor(pos)); f = pos - i
        r[i] = 1 - f; r[i + 1] = f
        return r


def gl_panels(a, b, npan, k):
    x, w = np.polynomial.legendre.leggauss(k); e = np.linspace(a, b, npan + 1)
    X = ((e[:-1, None] + e[1:, None]) / 2 + (e[1:, None] - e[:-1, None]) / 2 * x[None, :]).ravel()
    W = ((e[1:, None] - e[:-1, None]) / 2 * w[None, :]).ravel()
    return X, W


U_, WU_ = gl_panels(math.log(1e-8), math.log(1e6), 160, 8)
M_, WM_ = np.polynomial.legendre.leggauss(256)
M2, WM2 = np.polynomial.legendre.leggauss(128)


def _inner(s, yNe):
    """Kq(s) = (9/4) (s / (2 yNe)) int g^-3/2 B(M) dg, the inner integral at fixed s = |g_N| (own derivation:
    du = dg / (2 g), 1/r = g^1/2, dmu = s ds / (yNe g)); B = g (1 - 3 mu^2) - yNe (3 mu - 5 mu^3),
    mu = (g^2 + yNe^2 - s^2) / (2 g yNe). For s > 1.5 yNe: variable mu (48 GL nodes), g = yNe mu + sqrt(s^2 - yNe^2 (1 - mu^2)),
    |dg/dmu| = yNe g / sqrt(...). Otherwise: variable ln g, trapezoid on 4000 points, g in [max(|s - yNe|, 1e-10), s + yNe]."""
    s = np.atleast_1d(s).astype(float); out = np.zeros_like(s)
    hi = s > 1.5 * yNe
    if hi.any():
        x, w = np.polynomial.legendre.leggauss(48)
        S = s[hi][:, None]; m = x[None, :]
        Q = np.sqrt(S * S - yNe * yNe * (1 - m * m)); g = yNe * m + Q
        B = g * (1 - 3 * m * m) - yNe * (3 * m - 5 * m ** 3)
        out[hi] = 2.25 * S[:, 0] / 2 * np.sum(w * g ** -0.5 * B / Q, 1)
    for i in np.nonzero(~hi)[0]:
        lo = math.log(max(abs(s[i] - yNe), 1e-10)); up = math.log(s[i] + yNe)
        t = np.linspace(lo, up, 4000); g = np.exp(t)
        m = np.clip((g * g + yNe * yNe - s[i] ** 2) / (2 * g * yNe), -1, 1)
        B = g * (1 - 3 * m * m) - yNe * (3 * m - 5 * m ** 3)
        out[i] = 2.25 * s[i] / (2 * yNe) * np.trapz(g ** -0.5 * B, t)
    return out


def sun_q2(N, yNe):
    """per-hat Q2 response: int phi_j(s) Kq(s) ds on an own grid: uniform in tau near s = yNe (t = ln yNe +- tau^2,
    |t - ln yNe| < 2, 600 points a side), 200 points per e-fold elsewhere on [ln 1e-7, ln 1e5]; above 1e5, Kq continued
    as s^-3/2 (own check between 1e3 and 1e5)."""
    ly = math.log(yNe)
    tau = np.linspace(0, math.sqrt(2.0), 601)[1:]
    t = np.concatenate([np.arange(math.log(1e-7), ly - 2, 1 / 200), ly - tau[::-1] ** 2, [ly], ly + tau ** 2,
                        np.arange(ly + 2 + 1 / 200, math.log(1e5), 1 / 200)])
    t = np.unique(t)
    s = np.exp(t)
    f = _inner(s, yNe) * s                  # per unit t
    f[np.argmin(np.abs(t - ly))] = 0.0      # integrable point of the |s - yNe|^-1/2 singularity, measure zero
    wt = np.zeros_like(t); dt = np.diff(t); wt[:-1] += dt / 2; wt[1:] += dt / 2
    out = N.basis_sum(s, f * wt)
    # above 1e5: Kq = c s^-3/2 with c from 1e5; integrate phi_j analytically-free by a fine grid
    c = float(_inner(np.array([1e5]), yNe)[0]) * 1e5 ** 1.5
    t2 = np.arange(math.log(1e5), math.log(1e10), 1 / 200); s2 = np.exp(t2)
    w2 = np.full(t2.size, 1 / 200); w2[0] /= 2; w2[-1] /= 2
    out += N.basis_sum(s2, c * s2 ** -1.5 * s2 * w2)
    return out


def mono(N, yNe, x):
    m = M2[None, :]; X = np.atleast_1d(x)[:, None]
    gr = -X ** -2 + yNe * m; gt = yNe * np.sqrt(1 - m * m); gN = np.sqrt(gr * gr + gt * gt)
    return N.basis_sum(gN, 0.5 * WM2[None, :] * gr)


def ratio_mean(N, yNe, x):
    out = np.zeros(N.n)
    for i in range(0, x.size, 15000):
        X = x[i:i + 15000][:, None]; m = M2[None, :]
        gr = -X ** -2 + yNe * m; gt = yNe * np.sqrt(1 - m * m); gN = np.sqrt(gr * gr + gt * gt)
        out += N.basis_sum(gN, -(X ** 2) * 0.5 * WM2[None, :] * gr)
    return out / x.size


def nurar(y):
    return 1 / (1 - np.exp(-np.sqrt(y)))


def lp(N, foot, ye, cls, q, t, PX):
    a0 = A0[foot]; et = GE / a0; n = N.n
    if ye > et:
        return None
    K = a0 ** 1.5 / math.sqrt(GMS) / LINE
    qr = K * sun_q2(N, ye)
    U = np.triu(np.ones((n, n)))                              # v = U d
    lo_v = np.zeros(n); hi_v = np.where(N.y <= ye, et / N.y - 1, et / ye - 1)
    if cls == "B2":
        m = N.y <= 0.01; lo_v[m] = hi_v[m] = N.y[m] ** -0.5 - 1
    if t is not None:
        m = (N.y >= 0.1) & (N.y <= 30)
        lo_v[m] = np.maximum(lo_v[m], nurar(N.y[m]) * 10 ** -t - 1); hi_v[m] = np.minimum(hi_v[m], nurar(N.y[m]) * 10 ** t - 1)
    if np.any(hi_v < lo_v - 1e-12):
        return None
    rows, rhs = [U, -U], [hi_v, -lo_v]
    Y = np.zeros((n - 1, n))                                  # 1 + v_{j+1} - d_j / h >= 0
    for j in range(n - 1):
        Y[j] = -U[j + 1]; Y[j, j] += 1 / N.h
    rows.append(Y); rhs.append(np.ones(n - 1))
    Aeq = (N.at(ye) @ U)[None, :]; beq = [et / ye - 1]
    extra = 0
    if q in ("B", "C"):
        mm = mono(N, ye, RM / math.sqrt(GMS / a0)) * a0 / BM; ms = mono(N, ye, RS / math.sqrt(GMS / a0)) * a0 / BS
        tm = (2 / 3) * RM * LINE / BM; ts = (2 / 3) * RS * LINE / BS
        D = np.array([qr, -qr, mm, -mm, ms, -ms, tm * qr, -tm * qr, ts * qr, -ts * qr]) @ U
        rows.append(D); rhs.append(np.ones(10))
        x, deep, anc = PX
        pr = ratio_mean(N, ye, x[deep]) - ratio_mean(N, ye, x[anc])
        c = -(pr @ U)
        A = np.vstack(rows); b = np.concatenate(rhs)
    else:
        extra = 1
        A = np.vstack([np.hstack([R_, np.zeros((R_.shape[0], 1))]) for R_ in rows])
        A = np.vstack([A, np.append(qr @ U, -1), np.append(-qr @ U, -1)]); b = np.concatenate(rhs + [np.zeros(2)])
        Aeq = np.hstack([Aeq, [[0]]]); c = np.zeros(n + 1); c[-1] = 1
    # column scaling and tight tolerances, then an exact check with clipped increments (DEPARTURES D2)
    nd = A.shape[0] - (10 if q in ("B", "C") else 2)
    sig = 1.0 / np.maximum(1.0, np.abs(A[nd:]).max(axis=0))
    bnds = [(0, None)] * (n + extra)
    r = linprog(c * sig, A_ub=A * sig[None, :], b_ub=b, A_eq=Aeq * sig[None, :], b_eq=beq, bounds=bnds, method="highs-ipm",
                options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10})
    if r.status != 0:
        return None
    x = np.maximum(r.x * sig, 0.0)
    if q == "A":
        x[-1] = abs(float((qr @ U) @ x[:n]))
    worst = max(float(np.max(A @ x - b)), float(abs(Aeq @ x - beq[0]).max()) / max(1.0, abs(beq[0])))
    if worst > 1e-6:
        return None
    return float(c @ x) if q == "A" else -float(c @ x)


def band_ye(et, t):
    return (brentq(lambda y: y * nurar(y) * 10 ** t - et, 1e-6, et), brentq(lambda y: y * nurar(y) * 10 ** -t - et, 1e-6, 1e3))


def best(N, foot, cls, q, t, PX):
    et = GE / A0[foot]
    if q == "B":
        g = list(np.geomspace(et * 1e-3, et, 49))
    else:
        g = list(np.geomspace(*band_ye(et, t), 41))
    vals = [(ye, lp(N, foot, ye, cls, q, t, PX)) for ye in g]
    ok = [(ye, v) for ye, v in vals if v is not None]
    if not ok:
        return None, None
    pick = min if q == "A" else max
    yb, vb = pick(ok, key=lambda z: z[1])
    if q == "B":
        i = g.index(yb)
        for ye in np.geomspace(g[max(i - 1, 0)], g[min(i + 1, len(g) - 1)], 17):
            v = lp(N, foot, ye, cls, q, t, PX)
            if v is not None and v > vb:
                yb, vb = ye, v
    return vb, yb


def main():
    import klp1_pipe as PP          # population only (x, bins), the same realisations as the main path
    out = {}
    first = json.load(open(os.path.join(HERE, "klp1_lp.json")))
    for foot in ("canonical", "alt"):
        PX = PP.pairs(foot); N = Nodes()
        for cls in ("B1", "B2"):
            for q, t, key in (("A", 0.05, f"{foot}_{cls}_0.05"), ("B", None, f"{foot}_{cls}"), ("C", 0.05, f"{foot}_{cls}_0.05")):
                v, ye = best(N, foot, cls, q, t, PX)
                f = first[q].get(key, {})
                v1 = f.get("minQ2_overPark") if q == "A" else f.get("maxP")
                if v is None or v1 is None:
                    agree = (v is None and v1 is None)
                    rel = None
                elif q == "A" and max(v, v1) < 1e-3:
                    rel = abs(v - v1); agree = rel < 0.02
                elif q == "A" and min(v, v1) < 1e-3:
                    rel = abs(v - v1); agree = rel < 0.02        # absolute against 2 % of the line when one optimum is ~0
                else:
                    rel = abs(v - v1) / abs(v1); agree = rel < 0.02
                out[f"{q}_{key}"] = dict(second=v, ye_second=ye, first=v1, diff=rel, agree=agree)
                print(f"{q} {key}: second {v} (y_e {ye}) first {v1} -> diff {rel} {'AGREE' if agree else 'DISAGREE'}", flush=True)
    json.dump(out, open(os.path.join(HERE, "klp1_second.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
